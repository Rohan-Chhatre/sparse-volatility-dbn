# CSE 5830: simulation pilot / full factorial experiment
# Run from project root: source('scripts/03_simulation_study.R')
# Install grpnet beforehand. No empirical data used in this experiment.
if (!requireNamespace('grpnet',quietly=TRUE)) stop('Install grpnet first')
source('R/gamma_dbn_functions.R')

# Change to FALSE only after examining pilot results.
PILOT <- TRUE
config <- if(PILOT) expand.grid(n=1000L,true_L=5L,density=.20,replication=1:3) else
  expand.grid(n=c(250L,500L,1000L),true_L=c(5L,10L),density=c(.10,.20),replication=1:50)
orders <- c(1L,3L,5L,10L); nlambda <- 30L; S <- if(PILOT) 1000L else 5000L
outdir <- file.path('results','simulation',if(PILOT) 'pilot' else 'full')
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
write.csv(config,file.path(outdir,'design.csv'),row.names=FALSE)
for (f in c('graph_metrics.csv','forecast_metrics.csv','failures.csv')) {
  path <- file.path(outdir,f); if(file.exists(path)) unlink(path)
}

# Exact one-step scores; model fitted only on train, then frozen for val/test.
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

all_metrics <- list(); all_forecasts <- list(); all_failures <- list()
for (r in seq_len(nrow(config))) {
  cfg <- config[r,]; seed <- 583000L+r; set.seed(seed)
  cat('\nRun',r,'of',nrow(config),'n=',cfg$n,'true L=',cfg$true_L,'density=',cfg$density,'\n')
  result <- tryCatch({
    truth <- make_true_dbn(p=10L,L=cfg$true_L,density=cfg$density)
    Y <- simulate_gamma_dbn(truth,n=cfg$n,burn=500L)
    tr <- floor(.6*nrow(Y)); va <- floor(.8*nrow(Y))
    selected <- select_gamma_dbn(Y,tr,va,orders,nlambda)
    m <- selected$model
    gm <- graph_metrics(m,truth)
    # Common test dates for fitted DBN and true oracle, no future information.
    test <- (va+1L):nrow(Y); q <- apply(Y[seq_len(tr),,drop=FALSE],2,quantile,.95)
    origins <- seq.int(va,nrow(Y)-5L,by=5L)
    if(PILOT) origins <- head(origins,20L)
    met <- data.frame(run=r,seed=seed,cfg,chosen_L=m$L,ratio=m$ratio,true_rho=truth$rho,
      fitted_rho=m$rho,edges=sum(adjacency(m$B)),train_rows=length(selected$train_rows),
      val_rows=length(selected$val_rows),val_nlpd=min(selected$candidates$val_nlpd[selected$candidates$stable]),
      as.list(gm),check.names=FALSE)
    fc <- list(); detail <- list()
    for (name in c('estimated','oracle')) {
      model <- if(name=='estimated') m else truth
      one <- score_one(model,Y,test,q)
      five <- score_five(model,Y,origins,q,S)
      fc[[length(fc)+1L]] <- data.frame(run=r,model=name,horizon=1,as.list(one))
      fc[[length(fc)+1L]] <- data.frame(run=r,model=name,horizon=5,as.list(five$summary))
      detail[[name]] <- five$detail
    }
    # Combine different one-/five-step metric columns, filling absent metrics.
    cols <- unique(unlist(lapply(fc,names)))
    fc <- do.call(rbind,lapply(fc,function(x) {for(nm in setdiff(cols,names(x))) x[[nm]] <- NA; x[,cols,drop=FALSE]}))
    write.csv(selected$candidates,file.path(outdir,sprintf('path_%03d.csv',r)),row.names=FALSE)
    if(PILOT || r==1L) saveRDS(list(truth=truth,fit=m,Y=Y,metrics=met,forecasts=fc,detail=detail),
       file.path(outdir,sprintf('run_%03d.rds',r)))
    if(r==1L) {
      write.csv(1L*adjacency(truth$B),file.path(outdir,'true_adjacency.csv'),row.names=FALSE)
      write.csv(1L*adjacency(m$B),file.path(outdir,'estimated_adjacency.csv'),row.names=FALSE)
      png(file.path(outdir,'graph_recovery.png'),width=1400,height=700,res=130)
      par(mfrow=c(1,3),mar=c(4,4,3,1))
      draw <- function(A,main,colors,zlim) {
        image(seq_len(nrow(A)),seq_len(ncol(A)),t(A[nrow(A):1,,drop=FALSE]),col=colors,zlim=zlim,
          axes=FALSE,xlab='Source j',ylab='Target i',main=main,asp=1)
        axis(1,at=seq_len(ncol(A))); axis(2,at=seq_len(nrow(A)),labels=rev(seq_len(nrow(A))),las=1); box()
      }
      a <- adjacency(truth$B); b <- adjacency(m$B)
      draw(a*1,'True edges',c('white','#287a70'),c(0,1))
      draw(b*1,'Estimated edges',c('white','#287a70'),c(0,1))
      draw(1L*a+2L*b,'Errors: gold=miss, red=extra',c('white','#dbb84f','#b84b4b','#287a70'),c(0,3))
      dev.off()
    }
    cat('Selected L:',m$L,'ratio:',signif(m$ratio,4),'rho:',signif(m$rho,4),'F1:',signif(gm['F1'],4),'\n')
    list(metrics=met,forecasts=fc)
  },error=function(e) {message('Run failed: ',conditionMessage(e)); list(error=conditionMessage(e))})
  if(!is.null(result$error)) all_failures[[length(all_failures)+1L]] <- data.frame(run=r,seed=seed,cfg,error=result$error) else {
    all_metrics[[length(all_metrics)+1L]] <- result$metrics
    all_forecasts[[length(all_forecasts)+1L]] <- result$forecasts
  }
  if(length(all_metrics)) write.csv(do.call(rbind,all_metrics),file.path(outdir,'graph_metrics.csv'),row.names=FALSE)
  if(length(all_forecasts)) write.csv(do.call(rbind,all_forecasts),file.path(outdir,'forecast_metrics.csv'),row.names=FALSE)
  if(length(all_failures)) write.csv(do.call(rbind,all_failures),file.path(outdir,'failures.csv'),row.names=FALSE)
}
if(!length(all_metrics)) stop('All runs failed; see failures.csv')
graph_results <- do.call(rbind,all_metrics); forecast_results <- do.call(rbind,all_forecasts)
cat('\nGraph recovery results:\n'); print(graph_results,row.names=FALSE)
cat('\nForecast results:\n'); print(forecast_results,row.names=FALSE)
cat('\nFailed runs:',length(all_failures),'of',nrow(config),'\n')
cat('Results saved in',outdir,'\n')
