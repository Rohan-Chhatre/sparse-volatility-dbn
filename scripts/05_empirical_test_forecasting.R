# CSE 5830 | 05: locked-model rolling-origin test forecasting
# Uses saved training fits; no refitting or retuning. H=5 is endpoint, not sum.
library(arrow)
library(data.table)
source('R/gamma_dbn_functions.R')
S <- 5000L
set.seed(583050)
out <- 'results/empirical/test_fixed'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
saved <- readRDS('results/empirical/validation/training_fits.rds')
assets <- saved$assets; fits <- saved$fits; ids <- paste0('M',0:6); p <- length(assets)
stopifnot(all(ids %in% names(fits)))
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
      list(marginal=data.table(model=id,horizon=h,origin=panel$date[t],target=panel$date[t+h],ticker=assets,
        actual=as.numeric(y),forecast=mu,finite_mean=finite_mean,mean_check=if(h==5L && id %in% c('M2','M3')) 'not_checked' else if(h==5L && id %in% c('M4','M5','M6')) 'analytic' else 'not_needed',lo=lo,hi=hi,nlpd=nll,pit=pit,
        pearson=residual,crps=crps,qlike=rr-log(rr)-1,tailprob=tailprob,high=as.logical(actual_high)),
        joint=data.table(model=id,horizon=h,origin=panel$date[t],target=panel$date[t+h],energy=energy,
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
# M6 one-step conditional diagnostics on test; descriptive, not tuning.
r <- dcast(pred[model=='M6'&horizon==1],target~ticker,value.var='pearson')
R <- cor(as.matrix(r[,..assets])); fwrite(as.data.table(R,keep.rownames='ticker'),file.path(out,'M6_residual_cor.csv'))
A <- adjacency(fits$M6$B); N <- edge_norms(fits$M6$B); dimnames(A)<-dimnames(N)<-list(assets,assets)
edge_list <- as.data.table(which(A,arr.ind=TRUE)); setnames(edge_list,c('row','col'),c('i','j'))
edge_list[,`:=`(source=assets[j],target=assets[i],norm=N[cbind(i,j)])]
if(fits$M6$L==1L) edge_list[,coefficient:=fits$M6$B[cbind(i,j,1L)]]
setorder(edge_list,-norm); fwrite(edge_list,file.path(out,'M6_edges.csv'))
png(file.path(out,'M6_test_diagnostics.png'),width=1400,height=1000,res=140)
par(mfrow=c(2,2),mar=c(4,4,3,1))
hist(pred[model=='M6'&horizon==1,pit],breaks=seq(0,1,.1),main='M6 pooled one-step PIT',xlab='PIT',col='grey80')
image(1:p,1:p,t(R[p:1,]),zlim=c(-1,1),col=hcl.colors(51,'Blue-Red 3'),axes=FALSE,xlab='Asset',ylab='Asset',main='M6 Pearson residual correlations'); axis(1,1:p,assets,las=2,cex.axis=.7); axis(2,1:p,rev(assets),las=2,cex.axis=.7)
image(1:p,1:p,t(A[p:1,]*1),col=c('white','darkcyan'),axes=FALSE,xlab='Source',ylab='Target',main='M6 selected cross-asset edges'); axis(1,1:p,assets,las=2,cex.axis=.7);axis(2,1:p,rev(assets),las=2,cex.axis=.7)
z <- pred[model=='M6'&horizon==1&ticker=='SPY']; plot(z$target,z$actual,type='l',main='SPY: M6 one-step forecast',xlab='Date',ylab='Scaled RV'); lines(z$target,z$forecast,col='blue'); legend('topright',c('Actual','Forecast mean'),col=c('black','blue'),lty=1,bty='n')
dev.off()
print(data.table(horizon=c(1L,5L),n_origins=lengths(O)))
print(test_results); print(head(edge_list,15)); print(round(R,2)); print(fail)
cat('Done. Fixed training fits; no test tuning or parameter refitting.\n')
