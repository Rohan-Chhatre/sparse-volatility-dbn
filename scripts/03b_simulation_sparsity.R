# CSE 5830 | 03b: pilot sensitivity to prediction-vs-sparsity selection
# Run from project root after the original pilot. No new packages required.
# This is exploratory: tolerance chosen after seeing pilot validation paths.
# Truth and test data are never used inside candidate selection.
source('R/gamma_dbn_functions.R')
indir <- file.path('results','simulation','pilot')
outdir <- file.path('results','simulation','pilot_sparsity')
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
files <- list.files(indir,pattern='^run_[0-9]+\\.rds$',full.names=TRUE)
if (!length(files)) stop('Run the original pilot first.')
orders <- c(1L,3L,5L,10L)
TOL <- c(0,0.0025,0.005)
S <- 1000L

score_one <- function(m,Y,targets,q) {
  d <- lag_design(Y,m$L); stopifnot(all(d$ok[targets]))
  y <- Y[targets,,drop=FALSE]; mu <- one_step(m,d$X[targets,,drop=FALSE]); n <- nrow(y); p <- ncol(y)
  k <- rep(m$k,each=n); sc <- as.vector(sweep(mu,2,m$k,'/'))
  lo <- matrix(qgamma(.025,shape=k,scale=sc),n,p)
  hi <- matrix(qgamma(.975,shape=k,scale=sc),n,p)
  prob <- matrix(pgamma(rep(q,each=n),shape=k,scale=sc,lower.tail=FALSE),n,p)
  event <- sweep(y,2,q,'>')
  c(n_targets=n, NLPD=mean(nll_matrix(y,mu,m$k)),RMSE=sqrt(mean((y-mu)^2)),
    MAE=mean(abs(y-mu)),QLIKE=mean(y/mu-log(y/mu)-1),
    coverage95=mean(y>=lo & y<=hi),width95=mean(hi-lo),Brier=mean((prob-event)^2))
}

# Five-day forecasts evaluated on nonoverlapping origins. Energy score uses
# independent path pairs rather than the expensive all-pairs estimator.
score_five <- function(m,Y,origins,q,S) {
  p <- m$p; H <- 5L; exists <- mean_exists(m,H)[,H]
  rows <- lapply(origins,function(t) {
    z <- forward_gamma(m,Y[seq_len(t),,drop=FALSE],H,S)
    D <- matrix(z[,,H],S,p); y <- Y[t+H,]
    if(any(!is.finite(D) | D<=0)) return(data.frame(origin=t,RMSE2=NA_real_,MAE_median=NA_real_,coverage95=NA_real_,width95=NA_real_,Brier=NA_real_,energy=NA_real_,joint_brier=NA_real_,nonfinite=TRUE))
    lo <- apply(D,2,quantile,.025); hi <- apply(D,2,quantile,.975)
    pr <- colMeans(sweep(D,2,q,'>')); ev <- y>q
    # First two assets joint exceedance; fixed before running experiments.
    jp <- mean(D[,1]>q[1] & D[,2]>q[2]); je <- ev[1]&ev[2]
    n2 <- floor(S/2); i <- seq_len(n2); j <- n2+i
    energy <- mean(sqrt(rowSums(sweep(D,2,y,'-')^2))) - .5*mean(sqrt(rowSums((D[i,,drop=FALSE]-D[j,,drop=FALSE])^2)))
    data.frame(origin=t,RMSE2=if(all(exists)) mean((colMeans(D)-y)^2) else NA_real_,
      MAE_median=mean(abs(apply(D,2,median)-y)),coverage95=mean(y>=lo&y<=hi),width95=mean(hi-lo),
      Brier=mean((pr-ev)^2),energy=if(all(exists)) energy else NA_real_,joint_brier=(jp-je)^2,nonfinite=FALSE)
  })
  tab <- do.call(rbind,rows)
  # Do not silently discard nonfinite paths/origins or non-existent mean.
  avg <- function(x) if(all(is.finite(x))) mean(x) else NA_real_
  list(summary=c(n_origins=nrow(tab),RMSE=sqrt(avg(tab$RMSE2)),MAE_median=avg(tab$MAE_median),
     coverage95=avg(tab$coverage95),width95=avg(tab$width95),Brier=avg(tab$Brier),
     energy=avg(tab$energy),joint_brier=avg(tab$joint_brier),
     finite_mean_assets=sum(exists),failed_origins=sum(tab$nonfinite)),detail=tab)
}


# Choose fewest cross-asset edges among stable finite candidates within
# an absolute tolerance in mean validation NLPD (nats per asset-day).
choose_candidate <- function(tab,delta) {
  ok <- tab[tab$stable & is.finite(tab$val_nlpd),,drop=FALSE]
  stopifnot(nrow(ok)>0L)
  best <- min(ok$val_nlpd)
  if (delta==0) return(ok[which.min(ok$val_nlpd),,drop=FALSE])
  a <- ok[ok$val_nlpd <= best+delta+1e-12,,drop=FALSE]
  a[order(a$edges,a$L,a$val_nlpd,-a$ratio)[1L],,drop=FALSE]
}
rows <- list(); forecasts <- list(); recovery <- list()
for (f in files) {
  old <- readRDS(f); Y <- old$Y; truth <- old$truth
  run <- as.integer(old$metrics$run[1]); cat('Run',run,'\n')
  tr <- floor(.6*nrow(Y)); va <- floor(.8*nrow(Y))
  selected <- select_gamma_dbn(Y,tr,va,orders,nlambda=30L)
  tab <- selected$candidates
  best <- min(tab$val_nlpd[tab$stable & is.finite(tab$val_nlpd)])
  test <- seq.int(va+1L,nrow(Y)); q <- apply(Y[seq_len(tr),,drop=FALSE],2,quantile,.95)
  origins <- head(seq.int(va,nrow(Y)-5L,by=5L),20L)
  for (delta in TOL) {
    a <- choose_candidate(tab,delta)
    m <- selected$paths[[as.character(a$L)]]$models[[a$index]]
    gm <- graph_metrics(m,truth)
    rule <- if(delta==0) 'min_NLPD' else paste0('sparse_delta_',format(delta,scientific=FALSE,trim=TRUE))
    rows[[length(rows)+1L]] <- data.frame(run=run,rule=rule,tolerance=delta,L=a$L,ratio=a$ratio,
      edges=a$edges,rho=a$rho,val_nlpd=a$val_nlpd,delta_nlpd=a$val_nlpd-best,as.list(gm))
    one <- score_one(m,Y,test,q)
    # Same seed for each rule within a run, to reduce Monte Carlo noise.
    set.seed(684000L+run)
    five <- score_five(m,Y,origins,q,S)$summary
    forecasts[[length(forecasts)+1L]] <- data.frame(run=run,rule=rule,horizon=1,as.list(one))
    forecasts[[length(forecasts)+1L]] <- data.frame(run=run,rule=rule,horizon=5,as.list(five))
    recovery[[length(recovery)+1L]] <- list(run=run,rule=rule,fit=m,truth=truth)
  }
}
sparsity_results <- do.call(rbind,rows)
cols <- unique(unlist(lapply(forecasts,names)))
sparsity_forecasts <- do.call(rbind,lapply(forecasts,function(x) {
  for (nm in setdiff(cols,names(x))) x[[nm]] <- NA_real_
  x[,cols,drop=FALSE]
}))
write.csv(sparsity_results,file.path(outdir,'graph_comparison.csv'),row.names=FALSE)
write.csv(sparsity_forecasts,file.path(outdir,'forecast_comparison.csv'),row.names=FALSE)
saveRDS(recovery,file.path(outdir,'fits.rds'))
print(sparsity_results,row.names=FALSE)
print(sparsity_forecasts,row.names=FALSE)
cat('Saved results in',outdir,'\n')
