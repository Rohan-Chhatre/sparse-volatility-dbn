# CSE 5830 | 04: empirical estimation and validation (M0-M6)
# Run from project root. No test outcomes are used in this script.
# Fits remain training-only. Refit/rolling test evaluation is a later stage.
library(arrow)
library(data.table)
library(grpnet)
source("R/gamma_dbn_functions.R")

assets <- c("AAPL","AMZN","GLD","JPM","MSFT","NVDA","SPY","TLT","WMT","XOM")
orders <- c(1L,3L,5L,10L)
NLAMBDA <- 30L
outdir <- "results/empirical/validation"
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
panel <- as.data.table(read_parquet("data/processed/rv_model_panel_C.parquet"))
panel[,date:=as.Date(date)]
setorder(panel,date)
stopifnot(all(c("date","split",assets) %in% names(panel)),
          !anyDuplicated(panel$date), !anyNA(panel$date),
          identical(as.character(panel$split),rep(c("train","validation","test"),c(709L,236L,237L))))
# Exclude test data before constructing or scoring any predictors.
panel <- panel[split %in% c("train","validation")]
Y <- as.matrix(panel[,..assets])
stopifnot(all(is.na(Y) | (is.finite(Y) & Y>0)))
p <- ncol(Y)
is_train <- panel$split=="train"
is_val <- panel$split=="validation"
n <- nrow(Y)

# All lag-order candidates use the same complete L=10 training sample.
# All competing models are scored on the same complete 22-lag validation
# targets. History may cross the train/validation boundary, never go forward.
d10 <- lag_design(Y,max(orders))
d22 <- lag_design(Y,22L)
tr <- which(is_train & d10$ok)
va <- which(is_val & d22$ok)
stopifnot(length(tr)>p*max(orders)+1L,length(va)>0L)
sample_sizes <- data.table(train_sessions=sum(is_train),
  validation_sessions=sum(is_val), dbn_common_train=length(tr),
  common_validation=length(va))
print(sample_sizes)
fwrite(sample_sizes,file.path(outdir,"sample_sizes.csv"))

# HAR features: daily, weekly and monthly arithmetic averages of level RV.
# Construct before removing any missing rows; no imputation.
har_design <- function(y) {
  ans <- matrix(NA_real_,length(y),3L,dimnames=list(NULL,c("D","W","M")))
  for (t in seq_along(y)) if(t>22L) {
    ans[t,] <- c(y[t-1L],mean(y[(t-5L):(t-1L)]),mean(y[(t-22L):(t-1L)]))
  }
  ans
}
harX <- lapply(seq_len(p),function(i) har_design(Y[,i]))

# Common model score on identical actual values; deterministic models do
# not receive an invented predictive distribution.
score_forecast <- function(mu,y,nll=NULL,lo=NULL,hi=NULL) {
  if(!all(is.finite(mu))) stop("Nonfinite predictions")
  pos <- all(mu>0)
  data.frame(RMSE=sqrt(mean((y-mu)^2)),MAE=mean(abs(y-mu)),
    QLIKE=if(pos) mean(y/mu-log(y/mu)-1) else NA_real_,
    nonpositive=sum(mu<=0),
    NLPD=if(is.null(nll)) NA_real_ else mean(nll),
    coverage95=if(is.null(lo)) NA_real_ else mean(y>=lo & y<=hi),
    width95=if(is.null(lo)) NA_real_ else mean(hi-lo))
}
gamma_score <- function(m,d,rows) {
  mu <- one_step(m,d$X[rows,,drop=FALSE]); y <- d$Y[rows,,drop=FALSE]
  if(any(!is.finite(mu) | mu<=0) || any(!is.finite(m$k) | m$k<=0)) stop("Invalid Gamma predictions")
  shape <- rep(m$k,each=nrow(mu)); sc <- as.vector(sweep(mu,2,m$k,"/"))
  lo <- matrix(qgamma(.025,shape=shape,scale=sc),nrow(mu),p)
  hi <- matrix(qgamma(.975,shape=shape,scale=sc),nrow(mu),p)
  score_forecast(mu,y,nll_matrix(y,mu,m$k),lo,hi)
}
safe_glm <- function(X,y) {
  X <- cbind(1,X)
  fit <- stats::glm.fit(X,y,family=Gamma(link="log"),
                       control=glm.control(maxit=200,epsilon=1e-9))
  if(!isTRUE(fit$converged) || fit$rank<ncol(X) ||
     any(!is.finite(fit$coefficients))) stop("Gamma GLM failed or rank deficient")
  k <- estimate_shape(y,fit$fitted.values)
  if(!is.finite(k) || k<=0) stop("Invalid Gamma shape")
  list(coef=unname(fit$coefficients),k=k)
}
fit_unpenalized <- function(d,rows,independent=FALSE) {
  C <- matrix(0,ncol(d$X)+1L,p); k <- numeric(p)
  for(i in seq_len(p)) {
    cols <- if(independent) which(d$group==i) else seq_len(ncol(d$X))
    a <- safe_glm(d$X[rows,cols,drop=FALSE],d$Y[rows,i])
    C[c(1L,cols+1L),i] <- a$coef
    k[i] <- a$k
  }
  coef_to_model(C,k,d$L)
}
# Save failures at candidate level; do not silently substitute other models.
fail <- list()
record_failure <- function(model,L,message) {
  fail[[length(fail)+1L]] <<- data.frame(model=model,L=L,message=message)
  message <- paste(model,"L=",L,":",message)
  cat("WARNING:",message,"\n")
}
fits <- list()
scores <- list()
add_score <- function(model,L,ratio,rho,edges,s) {
  scores[[length(scores)+1L]] <<- cbind(data.frame(model=model,L=L,ratio=ratio,
      rho=rho,edges=edges),s)
}
yv <- Y[va,,drop=FALSE]

# M0: persistence (point forecast only).
fits[["M0"]] <- list(type="persistence")
add_score("M0",1L,NA_real_,NA_real_,0L,score_forecast(Y[va-1L,,drop=FALSE],yv))

# M1-M3: independent HAR; each asset uses its own valid training rows.
# M1 level HAR point forecast only; report any negative forecasts unchanged.
# M2 lognormal HAR and M3 Gamma HAR both use log(D),log(W),log(M).
har_rows <- integer(p)
for(id in c("M1","M2","M3")) {
  cat("Fitting",id,"\n")
  ans <- tryCatch({
    mu <- lo <- hi <- nll <- matrix(NA_real_,length(va),p)
    hfits <- vector("list",p)
    for(i in seq_len(p)) {
      xx <- harX[[i]]; yy <- Y[,i]
      rows <- which(is_train & complete.cases(xx,yy))
      har_rows[i] <- length(rows)
      xtr <- xx[rows,,drop=FALSE]; xv <- xx[va,,drop=FALSE]; yt <- yy[rows]
      if(id=="M1") {
        fit <- lm.fit(cbind(1,xtr),yt)
        if(fit$rank<4L || any(!is.finite(fit$coefficients))) stop("Rank-deficient HAR")
        b <- unname(fit$coefficients)
        mu[,i] <- as.vector(cbind(1,xv)%*%b)
        hfits[[i]] <- list(coef=b)
      } else if(id=="M2") {
        fit <- lm.fit(cbind(1,log(xtr)),log(yt))
        if(fit$rank<4L || any(!is.finite(fit$coefficients))) stop("Rank-deficient lognormal HAR")
        b <- unname(fit$coefficients); sdlog <- sqrt(mean(fit$residuals^2))
        if(!is.finite(sdlog) || sdlog<=0) stop("Invalid lognormal dispersion")
        eta <- as.vector(cbind(1,log(xv))%*%b)
        mu[,i] <- exp(eta+sdlog^2/2)
        nll[,i] <- -dlnorm(yv[,i],eta,sdlog,log=TRUE)
        lo[,i] <- qlnorm(.025,eta,sdlog); hi[,i] <- qlnorm(.975,eta,sdlog)
        hfits[[i]] <- list(coef=b,sdlog=sdlog)
      } else {
        a <- safe_glm(log(xtr),yt)
        eta <- as.vector(cbind(1,log(xv))%*%a$coef)
        mu[,i] <- exp(eta); sc <- mu[,i]/a$k
        nll[,i] <- -dgamma(yv[,i],shape=a$k,scale=sc,log=TRUE)
        lo[,i] <- qgamma(.025,shape=a$k,scale=sc)
        hi[,i] <- qgamma(.975,shape=a$k,scale=sc)
        hfits[[i]] <- a
      }
    }
    names(hfits) <- assets
    sc <- if(id=="M1") score_forecast(mu,yv) else score_forecast(mu,yv,nll,lo,hi)
    if(id!="M1" && !is.finite(sc$NLPD)) stop("Nonfinite validation NLPD")
    list(fits=hfits,score=sc)
  },error=function(e) {record_failure(id,22L,conditionMessage(e));NULL})
  if(!is.null(ans)) {
    fits[[id]] <- list(type=id,models=ans$fits)
    add_score(id,22L,NA_real_,NA_real_,0L,ans$score)
  }
}
fwrite(data.table(ticker=assets,train_HAR_rows=har_rows),
       file.path(outdir,"har_training_rows.csv"))

# M4, M5, M6: identical training and validation targets across all L,
# allowing controlled comparisons of cross-asset dependence and regularization.
candidate <- list(); best <- list()
store_candidate <- function(id,m,L,ratio,index,d) {
  sc <- tryCatch(gamma_score(m,d,va),error=function(e) {
    record_failure(id,L,conditionMessage(e));NULL
  })
  stable <- is.finite(m$rho) && m$rho<1
  if(is.null(sc)) sc <- data.frame(RMSE=NA_real_,MAE=NA_real_,QLIKE=NA_real_,
      nonpositive=NA_integer_,NLPD=Inf,coverage95=NA_real_,width95=NA_real_)
  edges <- sum(adjacency(m$B))
  candidate[[length(candidate)+1L]] <<- cbind(data.frame(model=id,L=L,
      ratio=ratio,index=index,rho=m$rho,stable=stable,edges=edges),sc)
  if(stable && is.finite(sc$NLPD) && (is.null(best[[id]]) || sc$NLPD<best[[id]]$score$NLPD)) {
    m$ratio <- ratio; m$index <- index
    best[[id]] <<- list(fit=m,score=sc)
  }
}
for(L in orders) {
  cat("Fitting DBN candidates, L =",L,"\n")
  d <- lag_design(Y,L)
  for(id in c("M4","M5")) {
    m <- tryCatch(fit_unpenalized(d,tr,independent=id=="M4"),
        error=function(e) {record_failure(id,L,conditionMessage(e));NULL})
    if(!is.null(m)) store_candidate(id,m,L,NA_real_,NA_integer_,d)
  }
  path <- tryCatch(fit_gamma_path(d,tr,nlambda=NLAMBDA),
      error=function(e) {record_failure("M6",L,conditionMessage(e));NULL})
  if(!is.null(path)) for(s in seq_along(path$models)) {
    store_candidate("M6",path$models[[s]],L,path$ratio[s],s,d)
  }
}
for(id in c("M4","M5","M6")) {
  b <- best[[id]]
  if(is.null(b)) {
    record_failure(id,NA_integer_,"No stable finite validation candidate")
    next
  }
  fits[[id]] <- b$fit
  add_score(id,b$fit$L,b$fit$ratio,b$fit$rho,sum(adjacency(b$fit$B)),b$score)
}
validation_results <- rbindlist(scores,fill=TRUE)
setorder(validation_results,model)
dbn_candidates <- rbindlist(candidate,fill=TRUE)
failures <- if(length(fail)) rbindlist(fail) else data.table(model=character(),L=integer(),message=character())
fwrite(validation_results,file.path(outdir,"validation_results.csv"))
fwrite(dbn_candidates,file.path(outdir,"dbn_candidates.csv"))
fwrite(failures,file.path(outdir,"failures.csv"))
fwrite(data.table(date=panel$date[va]),file.path(outdir,"validation_targets.csv"))
saveRDS(list(fits=fits,assets=assets,orders=orders,nlambda=NLAMBDA,
             training_dates=panel$date[tr],validation_dates=panel$date[va],
             validation_results=validation_results),
        file.path(outdir,"training_fits.rds"))
if(!is.null(fits$M6)) {
  A <- adjacency(fits$M6$B); N <- edge_norms(fits$M6$B)
  dimnames(A) <- dimnames(N) <- list(assets,assets)
  fwrite(as.data.table(A,keep.rownames="target"),file.path(outdir,"M6_adjacency.csv"))
  fwrite(as.data.table(N,keep.rownames="target"),file.path(outdir,"M6_edge_norms.csv"))
}
cat("\nValidation performance (not test performance):\n")
print(validation_results)
cat("\nCandidate stability counts:\n")
print(dbn_candidates[,.(candidates=.N,stable=sum(stable),finite=sum(is.finite(NLPD))),by=.(model,L)])
cat("\nFailures:\n")
print(failures)
cat("\nDone. Test outcomes were not used. Do not retune after test evaluation.\n")
