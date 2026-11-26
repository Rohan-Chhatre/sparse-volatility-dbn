# CSE 5830 | 06: expanding-window test forecasting (M0-M6)
# Locked hyperparameters, scheduled refits, same origins as fixed experiment.
# H=5 is endpoint, not sum. Post-test-motivated robustness experiment.
library(arrow)
library(data.table)
source('R/gamma_dbn_functions.R')
S <- 5000L
REFIT_EVERY <- 20L # scheduled trading sessions; set to 1L for daily refits
stopifnot(REFIT_EVERY >= 1L)
set.seed(583050)
out <- sprintf('results/empirical/test_expanding_%dsessions',REFIT_EVERY)
fixed_dir <- 'results/empirical/test_fixed'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
saved <- readRDS('results/empirical/validation/training_fits.rds')
assets <- saved$assets; locked <- saved$fits; fits <- locked; ids <- paste0('M',0:6); p <- length(assets)
stopifnot(all(ids %in% names(fits)), locked$M6$L==1L)
panel <- as.data.table(read_parquet('data/processed/rv_model_panel_C.parquet'))
panel[, date:=as.Date(date)]; setorder(panel,date)
stopifnot(!anyDuplicated(panel$date), !anyNA(panel$date),
 identical(as.character(panel$split),rep(c('train','validation','test'),c(709L,236L,237L))))
Y <- as.matrix(panel[,..assets]); n <- nrow(Y)
stopifnot(all(is.na(Y) | (is.finite(Y)&Y>0)))
q <- apply(Y[panel$split=='train',,drop=FALSE],2,quantile,.95,na.rm=TRUE)
# All models use the same observed 22-day histories and observed target vectors.
# Intermediate future outcomes need not be observed: forecasts never consume them.
complete <- complete.cases(Y)
origins <- function(h) {
  which(vapply(seq_len(n),function(t) t>=22L && t+h<=n &&
    panel$split[t+h]=='test' && all(complete[(t-21L):t]) && complete[t+h],logical(1)))
}
# Require forecast origin at or after validation end: no forecast made before
# model selection is complete. This matters especially for H=5.
origins <- local({f <- origins; function(h) {o <- f(h); o[o>=max(which(panel$split=='validation'))]}})
O <- list(`1`=origins(1L),`5`=origins(5L))
stopifnot(all(lengths(O)>0))
fwrite(rbindlist(lapply(names(O),function(h) data.table(horizon=as.integer(h),origin=panel$date[O[[h]]],target=panel$date[O[[h]]+as.integer(h)]))),file.path(out,'forecast_origins.csv'))

# Verify the original forecast origins before fitting anything.
origin_table <- rbindlist(lapply(names(O),function(h) data.table(horizon=as.integer(h),
  origin=panel$date[O[[h]]],target=panel$date[O[[h]]+as.integer(h)])))
original_origins <- fread(file.path(fixed_dir,'forecast_origins.csv'))
for(nm in c('origin','target')) {
  original_origins[,(nm):=as.Date(get(nm))]
  origin_table[,(nm):=as.Date(get(nm))]
}
setorder(original_origins,horizon,origin,target); setorder(origin_table,horizon,origin,target)
stopifnot(isTRUE(all.equal(as.data.frame(original_origins),as.data.frame(origin_table),check.attributes=FALSE)))
# Design rows use past lags only. Each estimation call explicitly restricts
# target rows to <= cutoff. Keep the L=10 common sample rule from script 04.
har_design <- function(y) {
  ans <- matrix(NA_real_,length(y),3L,dimnames=list(NULL,c("D","W","M")))
  for (t in seq_along(y)) if(t>22L) {
    ans[t,] <- c(y[t-1L],mean(y[(t-5L):(t-1L)]),mean(y[(t-22L):(t-1L)]))
  }
  ans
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

validation_end <- max(which(panel$split=='validation'))
cutoff_for <- function(t) as.integer(validation_end + ((t-validation_end) %/% REFIT_EVERY)*REFIT_EVERY)
all_origins <- sort(unique(unlist(O,use.names=FALSE)))
cutoffs <- sort(unique(vapply(all_origins,cutoff_for,integer(1))))
stopifnot(all(cutoffs>=validation_end),all(cutoffs<=max(all_origins)))
maxL <- max(saved$orders)
dmax <- lag_design(Y,maxL)
D <- setNames(lapply(c('M4','M5','M6'),function(id) lag_design(Y,locked[[id]]$L)),c('M4','M5','M6'))
harX <- lapply(seq_len(p),function(i) har_design(Y[,i]))
ratio_locked <- locked$M6$ratio
index_locked <- locked$M6$index
stopifnot(length(ratio_locked)==1L,is.finite(ratio_locked),length(index_locked)==1L,
          index_locked>=1L,index_locked<=saved$nlambda)
refit_at <- function(cutoff) {
  available <- seq_len(cutoff)
  common_rows <- available[dmax$ok[available]]
  stopifnot(length(common_rows)>p*maxL+1L,all(common_rows<=cutoff))
  newfits <- list(M0=locked$M0)
  logs <- list(data.table(model='M0',L=1L,n_train=NA_integer_,rho=NA_real_,edges=0L,ratio=NA_real_))
  hlogs <- list()
  for(id in c('M1','M2','M3')) {
    models <- vector('list',p); counts <- integer(p)
    for(i in seq_len(p)) {
      xx <- harX[[i]]; yy <- Y[,i]
      rr <- available[complete.cases(xx[available,,drop=FALSE],yy[available])]
      counts[i] <- length(rr); stopifnot(length(rr)>4L,all(rr<=cutoff))
      x <- xx[rr,,drop=FALSE]; y <- yy[rr]
      if(id=='M1' || id=='M2') {
        f <- if(id=='M1') lm.fit(cbind(1,x),y) else lm.fit(cbind(1,log(x)),log(y))
        if(f$rank<4L || any(!is.finite(f$coefficients))) stop(id,': rank deficient HAR for ',assets[i])
        models[[i]] <- list(coef=unname(f$coefficients))
        if(id=='M2') {
          sdlog <- sqrt(mean(f$residuals^2))
          if(!is.finite(sdlog)||sdlog<=0) stop('Invalid lognormal dispersion')
          models[[i]]$sdlog <- sdlog
        }
      } else models[[i]] <- safe_glm(log(x),y)
    }
    names(models) <- assets
    newfits[[id]] <- list(type=id,models=models)
    hlogs[[id]] <- data.table(model=id,ticker=assets,n_train=counts)
    logs[[id]] <- data.table(model=id,L=22L,n_train=NA_integer_,rho=NA_real_,edges=0L,ratio=NA_real_)
  }
  for(id in c('M4','M5','M6')) {
    d <- D[[id]]
    if(id=='M6') {
      path <- fit_gamma_path(d,common_rows,nlambda=saved$nlambda)
      if(!isTRUE(all.equal(as.numeric(path$ratio[index_locked]),as.numeric(ratio_locked),tolerance=1e-7))) stop('Locked relative lambda not reproduced')
      m <- path$models[[index_locked]]
      m$ratio <- ratio_locked; m$index <- index_locked
    } else m <- fit_unpenalized(d,common_rows,independent=id=='M4')
    if(!is.finite(m$rho)||m$rho>=1) stop(id,': unstable refit; rho=',m$rho)
    if(any(!is.finite(m$k)|m$k<=0)) stop(id,': invalid Gamma shape')
    newfits[[id]] <- m
    logs[[id]] <- data.table(model=id,L=m$L,n_train=length(common_rows),rho=m$rho,
      edges=sum(adjacency(m$B)),ratio=if(id=='M6') ratio_locked else NA_real_)
  }
  list(fits=newfits,log=rbindlist(logs),har=rbindlist(hlogs))
}
# Precompute scheduled refits, but each fit consumes only history <= cutoff.
# No substitution, retuning, or silent removal if a refit fails.
refits <- list(); refit_logs <- list(); har_logs <- list(); refit_fail <- list(); edge_logs <- list()
for(cutoff in cutoffs) {
  cat('Refit through',format(panel$date[cutoff]),' (session ',cutoff,')\n',sep=' ')
  a <- tryCatch(refit_at(cutoff),error=function(e) {
    refit_fail[[length(refit_fail)+1L]] <<- data.table(refit_date=panel$date[cutoff],message=conditionMessage(e)); NULL
  })
  if(is.null(a)) next
  key <- as.character(cutoff); refits[[key]] <- a$fits
  refit_logs[[key]] <- a$log[,refit_date:=panel$date[cutoff]]
  har_logs[[key]] <- a$har[,refit_date:=panel$date[cutoff]]
  m <- a$fits$M6; A0 <- adjacency(m$B); N0 <- edge_norms(m$B)
  # Save all 90 possible edges including absent ones, not only selected edges.
  ix <- which(row(A0)!=col(A0),arr.ind=TRUE)
  edge_logs[[key]] <- data.table(refit_date=panel$date[cutoff],target=assets[ix[,1]],source=assets[ix[,2]],
    selected=A0[ix],norm=N0[ix],coefficient=m$B[cbind(ix[,1],ix[,2],1L)])
}
refit_failures <- if(length(refit_fail)) rbindlist(refit_fail) else data.table(refit_date=as.Date(character()),message=character())
fwrite(refit_failures,file.path(out,'refit_failures.csv'))
if(length(refit_logs)) fwrite(rbindlist(refit_logs),file.path(out,'refit_log.csv'))
if(length(har_logs)) fwrite(rbindlist(har_logs),file.path(out,'har_refit_rows.csv'))
if(length(edge_logs)) fwrite(rbindlist(edge_logs),file.path(out,'M6_edge_history.csv'))
if(nrow(refit_failures)) stop('Refit failures: inspect refit_failures.csv; no test comparison made.')
stopifnot(length(refits)==length(cutoffs))
saveRDS(list(refits=refits,cutoffs=cutoffs,dates=panel$date[cutoffs],assets=assets,
             ratio=ratio_locked,refit_every=REFIT_EVERY),file.path(out,'refits.rds'))
edge_history <- rbindlist(edge_logs)
edge_frequency <- edge_history[,.(frequency=mean(selected),mean_norm=mean(norm),n_refits=.N),by=.(source,target)]
setorder(edge_frequency,-frequency,-mean_norm)
fwrite(edge_frequency,file.path(out,'M6_edge_frequency.csv'))

# Independent HAR conditionals; matrix rows are Monte Carlo paths.
har_step <- function(id,history) {
  # history: S x p x 22, oldest to newest
  m <- dim(history)[1]; eta <- matrix(NA_real_,m,p)
  for(i in seq_len(p)) {
    x <- cbind(history[,i,22L],rowMeans(matrix(history[,i,18:22],m,5)),rowMeans(matrix(history[,i,],m,22)))
    if(id!='M1') x <- log(x)
    eta[,i] <- as.vector(cbind(1,x)%*%fits[[id]]$models[[i]]$coef)
  }
  eta
}
make_history <- function(hist,m) {
  a <- array(NA_real_,c(m,p,22L))
  for(j in 1:22) a[,,j] <- matrix(rep(hist[j,],each=m),m,p)
  a
}
# Exact one-step parameters for scores and analytic predictive intervals.
one_params <- function(id,hist) {
  if(id=='M0') return(list(mu=hist[22,]))
  if(id %in% c('M1','M2','M3')) {
    eta <- as.numeric(har_step(id,make_history(hist,1L)))
    if(id=='M1') return(list(mu=eta))
    if(id=='M2') {
      sd <- vapply(fits[[id]]$models,`[[`,numeric(1),'sdlog')
      return(list(mu=exp(eta+sd^2/2),eta=eta,sd=sd))
    }
    k <- vapply(fits[[id]]$models,`[[`,numeric(1),'k')
    return(list(mu=exp(eta),k=k))
  }
  m <- fits[[id]]
  # source-major ordering: all lags of asset 1, then asset 2, etc.
  x <- matrix(as.vector(log(hist[22L-seq_len(m$L)+1L,,drop=FALSE])),1)
  list(mu=as.numeric(one_step(m,x)),k=m$k)
}
forward <- function(id,hist,H,S) {
  if(id=='M0') return(matrix(rep(hist[22,],each=S),S,p))
  if(id %in% c('M4','M5','M6')) return(matrix(forward_gamma(fits[[id]],hist,H,S)[,,H],S,p))
  a <- make_history(hist,S)
  for(h in seq_len(H)) {
    eta <- har_step(id,a)
    if(id=='M1') z <- eta else if(id=='M2') {
      sd <- vapply(fits[[id]]$models,`[[`,numeric(1),'sdlog')
      z <- matrix(rlnorm(S*p,as.vector(eta),rep(sd,each=S)),S,p)
    } else {
      k <- vapply(fits[[id]]$models,`[[`,numeric(1),'k')
      z <- matrix(rgamma(S*p,shape=rep(k,each=S),scale=as.vector(sweep(exp(eta),2,k,'/'))),S,p)
    }
    a <- array(c(a[,,2:22,drop=FALSE],z),dim=c(S,p,22L))
  }
  z
}
# Empirical CRPS, efficient sorted-sample formula. Energy uses independent
# disjoint pairs for the second expectation, rather than O(S^2) distances.
crps_sample <- function(x,y) {x <- sort(x); m <- length(x); mean(abs(x-y))-sum((2*seq_len(m)-m-1)*x)/m^2}
energy_sample <- function(x,y) {
  m <- nrow(x); a <- seq_len(floor(m/2)); b <- a+length(a)
  mean(sqrt(rowSums(sweep(x,2,y,'-')^2)))-.5*mean(sqrt(rowSums((x[a,,drop=FALSE]-x[b,,drop=FALSE])^2)))
}
rows <- list(); joint <- list(); failures <- list()
for(h in c(1L,5L)) for(t in O[[as.character(h)]]) {
  cutoff <- cutoff_for(t); stopifnot(cutoff<=t)
  fits <- refits[[as.character(cutoff)]]
  hist <- Y[(t-21L):t,,drop=FALSE]; y <- Y[t+h,]; actual_high <- y>q
  for(id in ids) {
    ans <- tryCatch({
      prob <- !id %in% c('M0','M1')
      lo <- hi <- nll <- pit <- tailprob <- crps <- residual <- rep(NA_real_,p)
      energy <- jointprob <- NA_real_; finite_mean <- rep(TRUE,p)
      if(h==1L) {
        par <- one_params(id,hist); mu <- par$mu
        if(prob) {
          if(id=='M2') {
            nll <- -dlnorm(y,par$eta,par$sd,log=TRUE); pit <- plnorm(y,par$eta,par$sd)
            lo <- qlnorm(.025,par$eta,par$sd); hi <- qlnorm(.975,par$eta,par$sd)
            tailprob <- plnorm(q,par$eta,par$sd,lower.tail=FALSE)
          } else {
            sc <- mu/par$k; nll <- -dgamma(y,shape=par$k,scale=sc,log=TRUE)
            pit <- pgamma(y,shape=par$k,scale=sc); lo <- qgamma(.025,par$k,scale=sc)
            hi <- qgamma(.975,par$k,scale=sc); tailprob <- pgamma(q,par$k,scale=sc,lower.tail=FALSE)
            residual <- (y-mu)/(mu/sqrt(par$k))
          }
        }
      } else if(!prob) {
        mu <- as.numeric(forward(id,hist,h,1L))
      }
      if(prob) {
        # Reset seed per origin/model for reproducibility (not exact common uniforms).
        set.seed(583050L+100L*t+h)
        draws <- forward(id,hist,h,S)
        if(any(!is.finite(draws)|draws<=0)) stop('Nonfinite/nonpositive simulated draw')
        if(h>1L) {
          mu <- colMeans(draws)
          if(id %in% c('M4','M5','M6')) finite_mean <- as.logical(mean_exists(fits[[id]],h)[,h])
          mu[!finite_mean] <- NA_real_
          lo <- apply(draws,2,quantile,.025); hi <- apply(draws,2,quantile,.975)
          tailprob <- colMeans(sweep(draws,2,q,'>'))
        }
        crps <- vapply(seq_len(p),function(i) crps_sample(draws[,i],y[i]),numeric(1))
        energy <- energy_sample(draws,y)
        jointprob <- mean(rowSums(sweep(draws,2,q,'>'))>=2L)
        # Exact one-step probability of >=2 exceedances under independence.
        if(h==1L) {
          count <- 1
          for(pr in tailprob) count <- c(count*(1-pr),0)+c(0,count*pr)
          jointprob <- sum(count[-c(1,2)])
        }
      }
      if(any(!is.finite(mu[finite_mean]))) stop('Nonfinite point prediction')
      rr <- rep(NA_real_,p); good <- is.finite(mu)&mu>0; rr[good] <- y[good]/mu[good]
      list(marginal=data.table(model=id,horizon=h,origin=panel$date[t],target=panel$date[t+h],ticker=assets,refit_date=panel$date[cutoff],
        actual=as.numeric(y),forecast=mu,finite_mean=finite_mean,mean_check=if(h==5L && id %in% c('M2','M3')) 'not_checked' else if(h==5L && id %in% c('M4','M5','M6')) 'analytic' else 'not_needed',lo=lo,hi=hi,nlpd=nll,pit=pit,
        pearson=residual,crps=crps,qlike=rr-log(rr)-1,tailprob=tailprob,high=as.logical(actual_high)),
        joint=data.table(model=id,horizon=h,origin=panel$date[t],target=panel$date[t+h],refit_date=panel$date[cutoff],energy=energy,
          jointprob=jointprob,jointactual=sum(actual_high)>=2L))
    },error=function(e) {failures[[length(failures)+1L]] <<- data.table(model=id,horizon=h,origin=panel$date[t],message=conditionMessage(e));NULL})
    if(!is.null(ans)) {rows[[length(rows)+1L]] <- ans$marginal; joint[[length(joint)+1L]] <- ans$joint}
  }
}
pred <- rbindlist(rows); jp <- rbindlist(joint)
fail <- if(length(failures)) rbindlist(failures) else data.table(model=character(),horizon=integer(),origin=as.Date(character()),message=character())
fwrite(fail,file.path(out,'failures.csv')); fwrite(pred,file.path(out,'predictions.csv')); fwrite(jp,file.path(out,'joint_predictions.csv'))
# Never silently compare different forecast origins after a numerical failure.
if(nrow(fail)) stop('Forecast failures: inspect failures.csv before comparing models')
stopifnot(nrow(pred)==sum(lengths(O))*length(ids)*p)
strict_mean <- function(x) if(all(is.finite(x))) mean(x) else NA_real_
score <- function(z) z[,.(n_origins=uniqueN(origin),n_targets=.N,
  RMSE=sqrt(strict_mean((actual-forecast)^2)),MAE=strict_mean(abs(actual-forecast)),
  QLIKE=strict_mean(qlike),NLPD=strict_mean(nlpd),CRPS=strict_mean(crps),
  coverage95=strict_mean(actual>=lo & actual<=hi),width95=strict_mean(hi-lo),
  Brier=strict_mean((tailprob-high)^2),nonpositive=sum(forecast<=0,na.rm=TRUE),
  undefined_mean=sum(!finite_mean),unchecked_mean=sum(mean_check=='not_checked')),by=.(model,horizon)]
test_results <- merge(score(pred),jp[,.(energy=strict_mean(energy),joint_Brier=strict_mean((jointprob-jointactual)^2),joint_events=sum(jointactual)),by=.(model,horizon)],by=c('model','horizon'))
setorder(test_results,horizon,model); fwrite(test_results,file.path(out,'test_results.csv'))
asset_results <- pred[,.(RMSE=sqrt(strict_mean((actual-forecast)^2)),MAE=strict_mean(abs(actual-forecast)),QLIKE=strict_mean(qlike),NLPD=strict_mean(nlpd),CRPS=strict_mean(crps),coverage95=strict_mean(actual>=lo & actual<=hi)),by=.(model,horizon,ticker)]
fwrite(asset_results,file.path(out,'asset_results.csv'))
# Check the same evaluated observations and compare with fixed forecasts.
fixed <- fread(file.path(fixed_dir,'predictions.csv'))
keys <- c('model','horizon','origin','target','ticker')
for(nm in c('origin','target')) {fixed[,(nm):=as.Date(get(nm))]; pred[,(nm):=as.Date(get(nm))]}
stopifnot(!anyDuplicated(fixed[,..keys]),!anyDuplicated(pred[,..keys]),nrow(fixed)==nrow(pred))
matched <- merge(fixed[,c(keys,'actual','forecast'),with=FALSE],pred[,c(keys,'actual','forecast'),with=FALSE],by=keys,suffixes=c('_fixed','_expanding'))
stopifnot(nrow(matched)==nrow(pred),isTRUE(all.equal(matched$actual_fixed,matched$actual_expanding,tolerance=1e-10)))
stopifnot(isTRUE(all.equal(matched[model=='M0',forecast_fixed],matched[model=='M0',forecast_expanding],tolerance=1e-10)))
fixed_scores <- fread(file.path(fixed_dir,'test_results.csv'))
compare_cols <- c('model','horizon','RMSE','MAE','QLIKE','NLPD','CRPS','coverage95','width95','Brier','energy','joint_Brier')
comparison <- merge(fixed_scores[,..compare_cols],test_results[,..compare_cols],by=c('model','horizon'),suffixes=c('_fixed','_expanding'))
for(metric in setdiff(compare_cols,c('model','horizon'))) comparison[,(paste0(metric,'_delta')):=get(paste0(metric,'_expanding'))-get(paste0(metric,'_fixed'))]
fwrite(comparison,file.path(out,'fixed_vs_expanding.csv'))
# Scale normalization uses the original training-period mean RV, never test outcomes.
scale_train <- colMeans(Y[panel$split=='train',,drop=FALSE],na.rm=TRUE)
matched[,scale:=unname(scale_train[ticker])]
normalized <- matched[,.(normalized_RMSE_fixed=sqrt(strict_mean(((actual_fixed-forecast_fixed)/scale)^2)),
 normalized_RMSE_expanding=sqrt(strict_mean(((actual_expanding-forecast_expanding)/scale)^2)),
 normalized_MAE_fixed=strict_mean(abs(actual_fixed-forecast_fixed)/scale),
 normalized_MAE_expanding=strict_mean(abs(actual_expanding-forecast_expanding)/scale)),by=.(model,horizon)]
fwrite(normalized,file.path(out,'normalized_comparison.csv'))
nvda_comparison <- matched[ticker=='NVDA',.(actual_mean=mean(actual_fixed),fixed_mean=strict_mean(forecast_fixed),expanding_mean=strict_mean(forecast_expanding),
 fixed_RMSE=sqrt(strict_mean((actual_fixed-forecast_fixed)^2)),expanding_RMSE=sqrt(strict_mean((actual_expanding-forecast_expanding)^2))),by=.(model,horizon)]
fwrite(nvda_comparison,file.path(out,'NVDA_comparison.csv'))
# M6 one-step conditional diagnostics on test; descriptive, not tuning.
r <- dcast(pred[model=='M6'&horizon==1],target~ticker,value.var='pearson')
R <- cor(as.matrix(r[,..assets])); fwrite(as.data.table(R,keep.rownames='ticker'),file.path(out,'M6_residual_cor.csv'))
# Graph shown is the last scheduled refit, not a single graph for all origins.
fits <- refits[[as.character(max(cutoffs))]]
A <- adjacency(fits$M6$B); N <- edge_norms(fits$M6$B); dimnames(A)<-dimnames(N)<-list(assets,assets)
edge_list <- as.data.table(which(A,arr.ind=TRUE)); setnames(edge_list,c('row','col'),c('i','j'))
edge_list[,`:=`(source=assets[j],target=assets[i],norm=N[cbind(i,j)])]
if(fits$M6$L==1L) edge_list[,coefficient:=fits$M6$B[cbind(i,j,1L)]]
setorder(edge_list,-norm); fwrite(edge_list,file.path(out,'M6_edges.csv'))
png(file.path(out,'M6_test_diagnostics.png'),width=1400,height=1000,res=140)
par(mfrow=c(2,2),mar=c(4,4,3,1))
hist(pred[model=='M6'&horizon==1,pit],breaks=seq(0,1,.1),main='M6 pooled one-step PIT',xlab='PIT',col='grey80')
image(1:p,1:p,t(R[p:1,]),zlim=c(-1,1),col=hcl.colors(51,'Blue-Red 3'),axes=FALSE,xlab='Asset',ylab='Asset',main='M6 Pearson residual correlations'); axis(1,1:p,assets,las=2,cex.axis=.7); axis(2,1:p,rev(assets),las=2,cex.axis=.7)
image(1:p,1:p,t(A[p:1,]*1),col=c('white','darkcyan'),axes=FALSE,xlab='Source',ylab='Target',main='M6 edges: last refit'); axis(1,1:p,assets,las=2,cex.axis=.7);axis(2,1:p,rev(assets),las=2,cex.axis=.7)
# Bands are marginal equal-tailed 95% prediction intervals. Preserve missing
# scheduled-session targets using an explicit grid and contiguous polygons.
plot_band <- function(z,ticker_name,h,main_text=NULL,legend_on=FALSE) {
  grid <- data.table(target=panel$date[panel$split=='test'])
  z <- merge(grid,z[,.(target,actual,forecast,lo,hi)],by='target',all.x=TRUE,sort=TRUE)
  xx <- as.numeric(z$target)
  yy <- c(z$actual,z$forecast,z$lo,z$hi)
  plot(xx,z$actual,type='n',xaxt='n',ylim=range(c(0,yy[is.finite(yy)])),
       main=if(is.null(main_text)) ticker_name else main_text,xlab='Target date',ylab='Scaled RV')
  axis.Date(1,as.Date(xx,origin='1970-01-01'),format='%b %y',cex.axis=.75)
  good <- which(is.finite(z$lo)&is.finite(z$hi))
  if(length(good)) for(block in split(good,cumsum(c(TRUE,diff(good)!=1L)))) {
    if(length(block)>1L) polygon(c(xx[block],rev(xx[block])),c(z$lo[block],rev(z$hi[block])),
                                col=adjustcolor('steelblue',alpha.f=.22),border=NA)
    else segments(xx[block],z$lo[block],xx[block],z$hi[block],col='steelblue')
  }
  lines(xx,z$actual,col='black'); lines(xx,z$forecast,col='blue')
  if(legend_on) legend('topright',c('Actual','Forecast mean','95% PI'),col=c('black','blue','steelblue'),lty=c(1,1,NA),pch=c(NA,NA,15),pt.cex=1.5,bty='n',cex=.8)
}
plot_band(pred[model=='M6'&horizon==1&ticker=='SPY'],'SPY',1L,'SPY: M6 one-step forecast',TRUE)
dev.off()
# Produce 10-asset PI plots for both the existing fixed experiment and new
# expanding experiment, without rerunning the fixed forecasts.
for(regime in c('fixed','expanding')) for(h in c(1L,5L)) {
  z0 <- if(regime=='fixed') fixed else pred
  png(file.path(out,sprintf('M6_PI_%s_H%d.png',regime,h)),width=1800,height=2200,res=160)
  par(mfrow=c(5,2),mar=c(3.5,4,2.2,1),oma=c(0,0,3,0))
  for(i in seq_along(assets)) plot_band(z0[model=='M6'&horizon==h&ticker==assets[i]],assets[i],h,legend_on=i==1L)
  mtext(sprintf('M6: %s parameters | H=%d | 95%% marginal prediction intervals',regime,h),outer=TRUE,cex=1.25,line=1)
  dev.off()
}
print(data.table(horizon=c(1L,5L),n_origins=lengths(O)))
print(test_results); print(head(edge_list,15)); print(round(R,2)); print(fail)
print(comparison[,.(model,horizon,RMSE_fixed,RMSE_expanding,RMSE_delta,QLIKE_fixed,QLIKE_expanding,NLPD_fixed,NLPD_expanding,coverage95_fixed,coverage95_expanding)])
print(nvda_comparison)
print(rbindlist(refit_logs)[model=='M6'])
cat('Done. Expanding estimation, locked hyperparameters; no test retuning.\n')
