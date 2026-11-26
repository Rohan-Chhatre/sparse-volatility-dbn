# CSE 5830 | 03c: independent expanded simulation, paired selection rules
# Run from project root. Requires existing R/gamma_dbn_functions.R and grpnet.
# Pilot tolerances are now fixed: do not tune on these test results.
# Checkpoint each run; rerun to resume. Delete checkpoint folder only to restart.
# Sample size n includes training, validation and testing (60/20/20).
if (!requireNamespace("grpnet", quietly=TRUE)) stop("Install grpnet first")
source("R/gamma_dbn_functions.R")
N_REP <- 10L  # change to 2L for a smaller independent smoke run
S <- 2000L
ORDERS <- c(1L,3L,5L,10L)
NLAMBDA <- 30L
TOL <- c(0,0.0025,0.005)
BURN <- 500L
config <- expand.grid(n=c(250L,500L,1000L),true_L=c(5L,10L),density=c(.10,.20),replication=seq_len(N_REP))
config$run <- seq_len(nrow(config))
# Disjoint from original pilot and fixed by scenario/replication, even if N_REP changes.
# Simpler stable mapping: scenario ID (1..12), then replicate ID.
scenario <- match(config$n,c(250L,500L,1000L))+3L*(match(config$true_L,c(5L,10L))-1L)+6L*(match(config$density,c(.10,.20))-1L)
config$seed <- 900000L+1000L*scenario+config$replication
outdir <- file.path("results","simulation",paste0("expanded_v1_r",N_REP,"_s",S))
checkdir <- file.path(outdir,"checkpoints")
dir.create(checkdir,recursive=TRUE,showWarnings=FALSE)
write.csv(config,file.path(outdir,"design.csv"),row.names=FALSE)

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
    if(any(!is.finite(D) | D<=0)) return(data.frame(origin=t,RMSE2=NA_real_,MAE_median=NA_real_,coverage95=NA_real_,width95=NA_real_,Brier=NA_real_,energy=NA_real_,joint_brier=NA_real_,count_brier=NA_real_,joint_event=NA_real_,count_event=NA_real_,nonfinite=TRUE))
    lo <- apply(D,2,quantile,.025); hi <- apply(D,2,quantile,.975)
    pr <- colMeans(sweep(D,2,q,'>')); ev <- y>q
    # First two assets joint exceedance; fixed before running experiments.
    jp <- mean(D[,1]>q[1] & D[,2]>q[2]); je <- ev[1]&ev[2]
    cp <- mean(rowSums(sweep(D,2,q,'>'))>=2L); ce <- sum(ev)>=2L
    n2 <- floor(S/2); i <- seq_len(n2); j <- n2+i
    energy <- mean(sqrt(rowSums(sweep(D,2,y,'-')^2))) - .5*mean(sqrt(rowSums((D[i,,drop=FALSE]-D[j,,drop=FALSE])^2)))
    data.frame(origin=t,RMSE2=if(all(exists)) mean((colMeans(D)-y)^2) else NA_real_,
      MAE_median=mean(abs(apply(D,2,median)-y)),coverage95=mean(y>=lo&y<=hi),width95=mean(hi-lo),
      Brier=mean((pr-ev)^2),energy=if(all(exists)) energy else NA_real_,joint_brier=(jp-je)^2,count_brier=(cp-ce)^2,joint_event=as.numeric(je),count_event=as.numeric(ce),nonfinite=FALSE)
  })
  tab <- do.call(rbind,rows)
  # Do not silently discard nonfinite paths/origins or non-existent mean.
  avg <- function(x) if(all(is.finite(x))) mean(x) else NA_real_
  list(summary=c(n_origins=nrow(tab),RMSE=sqrt(avg(tab$RMSE2)),MAE_median=avg(tab$MAE_median),
     coverage95=avg(tab$coverage95),width95=avg(tab$width95),Brier=avg(tab$Brier),
     energy=avg(tab$energy),joint_brier=avg(tab$joint_brier),count_brier=avg(tab$count_brier),
     joint_event_rate=avg(tab$joint_event),count_event_rate=avg(tab$count_event),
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


# Compare all selection rules on identical simulations, training rows and dates.
# Oracle forecasts use the same held-out data and random-number seed.
rule_name <- function(delta) if(delta==0) "min_NLPD" else paste0("sparse_delta_",format(delta,scientific=FALSE,trim=TRUE))
combine_rows <- function(xs) {
  if (!length(xs)) return(data.frame())
  cols <- unique(unlist(lapply(xs,names)))
  do.call(rbind,lapply(xs,function(x) {
    for(nm in setdiff(cols,names(x))) x[[nm]] <- NA_real_
    x[,cols,drop=FALSE]
  }))
}
run_one <- function(cfg) {
  set.seed(cfg$seed)
  truth <- make_true_dbn(p=10L,L=cfg$true_L,density=cfg$density)
  Y <- simulate_gamma_dbn(truth,n=cfg$n,burn=BURN)
  tr <- floor(.6*nrow(Y)); va <- floor(.8*nrow(Y))
  selected <- select_gamma_dbn(Y,tr,va,ORDERS,NLAMBDA)
  tab <- selected$candidates
  best <- min(tab$val_nlpd[tab$stable & is.finite(tab$val_nlpd)])
  test <- seq.int(va+1L,nrow(Y)); q <- apply(Y[seq_len(tr),,drop=FALSE],2,quantile,.95)
  origins <- seq.int(va,nrow(Y)-5L,by=5L) # all nonoverlapping five-day origins
  g <- list(); f <- list(); fits <- list()
  add_scores <- function(m,rule) {
    one <- score_one(m,Y,test,q)
    set.seed(cfg$seed+1000000L)
    five <- score_five(m,Y,origins,q,S)$summary
    list(data.frame(cfg,rule=rule,horizon=1L,as.list(one)),
         data.frame(cfg,rule=rule,horizon=5L,as.list(five)))
  }
  for(delta in TOL) {
    a <- choose_candidate(tab,delta)
    m <- selected$paths[[as.character(a$L)]]$models[[a$index]]
    rule <- rule_name(delta); gm <- graph_metrics(m,truth)
    g[[length(g)+1L]] <- data.frame(cfg,rule=rule,tolerance=delta,chosen_L=a$L,ratio=a$ratio,
      edges=a$edges,rho=a$rho,true_rho=truth$rho,train_rows=length(selected$train_rows),
      val_rows=length(selected$val_rows),val_nlpd=a$val_nlpd,delta_nlpd=a$val_nlpd-best,
      as.list(gm))
    f <- c(f,add_scores(m,rule))
    fits[[rule]] <- m
  }
  f <- c(f,add_scores(truth,"oracle"))
  list(graph=combine_rows(g),forecast=combine_rows(f),path=tab,truth=truth,fits=fits,
       settings=list(S=S,orders=ORDERS,nlambda=NLAMBDA,tol=TOL,burn=BURN,version=as.character(packageVersion("grpnet"))))
}
settings <- list(S=S,orders=ORDERS,nlambda=NLAMBDA,tol=TOL,burn=BURN,version=as.character(packageVersion("grpnet")))
for (i in seq_len(nrow(config))) {
  cfg <- config[i,,drop=FALSE]; dest <- file.path(checkdir,sprintf("run_%03d.rds",cfg$run))
  if(file.exists(dest)) {
    old <- readRDS(dest)
    if(!identical(old$cfg,cfg) || !identical(old$settings,settings)) stop("Checkpoint configuration mismatch: ",dest)
    if(is.null(old$error)) {cat("Skipping completed run",i,"\n"); next}
  }
  cat("Run",i,"/",nrow(config),"n=",cfg$n,"L=",cfg$true_L,"density=",cfg$density,"\n")
  ans <- tryCatch(run_one(cfg),error=function(e) list(error=conditionMessage(e)))
  ans$cfg <- cfg; ans$settings <- settings
  tmp <- paste0(dest,".tmp"); saveRDS(ans,tmp)
  if (!file.rename(tmp,dest)) stop("Unable to write checkpoint: ",dest)
  if(!is.null(ans$error)) cat("FAILED:",ans$error,"\n")
}
all <- lapply(list.files(checkdir,pattern="^run_[0-9]+\\.rds$",full.names=TRUE),readRDS)
ok <- Filter(function(a) is.null(a$error),all)
bad <- Filter(function(a) !is.null(a$error),all)
failures <- if(length(bad)) do.call(rbind,lapply(bad,function(a) data.frame(a$cfg,error=a$error))) else data.frame(run=integer(),error=character())
write.csv(failures,file.path(outdir,"failures.csv"),row.names=FALSE)
if(!length(ok)) stop("No successful runs; inspect failures.csv")
expanded_graph <- combine_rows(lapply(ok,`[[`,"graph"))
expanded_forecasts <- combine_rows(lapply(ok,`[[`,"forecast"))
write.csv(expanded_graph,file.path(outdir,"graph_metrics.csv"),row.names=FALSE)
write.csv(expanded_forecasts,file.path(outdir,"forecast_metrics.csv"),row.names=FALSE)
# Paired comparison; one row per independent replicate. Report counts, means, SDs,
# and MC standard errors rather than treating observations/origins as independent.
base <- expanded_graph[expanded_graph$rule=="min_NLPD",c("run","edges","F1","SHD","fp","recall","precision")]
other <- expanded_graph[expanded_graph$rule!="min_NLPD",]
paired <- merge(other,base,by="run",suffixes=c("","_base"))
for(nm in c("edges","F1","SHD","fp","recall","precision")) paired[[paste0("diff_",nm)]] <- paired[[nm]]-paired[[paste0(nm,"_base")]]
write.csv(paired,file.path(outdir,"paired_graph_differences.csv"),row.names=FALSE)
basef <- expanded_forecasts[expanded_forecasts$rule=="min_NLPD",c("run","horizon","NLPD","RMSE","coverage95","Brier","energy")]
otherf <- expanded_forecasts[expanded_forecasts$rule!="min_NLPD",]
pairedf <- merge(otherf,basef,by=c("run","horizon"),suffixes=c("","_base"))
for(nm in c("NLPD","RMSE","coverage95","Brier","energy")) pairedf[[paste0("diff_",nm)]] <- pairedf[[nm]]-pairedf[[paste0(nm,"_base")]]
write.csv(pairedf,file.path(outdir,"paired_forecast_differences.csv"),row.names=FALSE)
summarize <- function(d,keys,metrics) {
  ix <- split(seq_len(nrow(d)),interaction(d[keys],drop=TRUE))
  do.call(rbind,lapply(ix,function(i) {
    a <- d[i,,drop=FALSE]; out <- a[1,keys,drop=FALSE]; out$n_runs <- nrow(a)
    for(nm in metrics) {
      v <- a[[nm]]; v <- v[is.finite(v)]; n <- length(v)
      out[[paste0(nm,"_n")]] <- n
      out[[paste0(nm,"_mean")]] <- if(n) mean(v) else NA_real_
      out[[paste0(nm,"_sd")]] <- if(n>1L) sd(v) else NA_real_
      out[[paste0(nm,"_mcse")]] <- if(n>1L) sd(v)/sqrt(n) else NA_real_
    }
    out
  }))
}
expanded_summary <- summarize(expanded_graph,c("n","true_L","density","rule"),c("edges","precision","recall","F1","SHD","coefficient_RMSE","phi_RMSE"))
expanded_forecast_summary <- summarize(expanded_forecasts,c("n","true_L","density","rule","horizon"),c("NLPD","RMSE","coverage95","Brier","energy","count_brier","count_event_rate","failed_origins"))
paired_summary <- summarize(paired,c("n","true_L","density","rule"),c("diff_edges","diff_F1","diff_SHD","diff_fp","diff_recall"))
paired_forecast_summary <- summarize(pairedf,c("n","true_L","density","rule","horizon"),c("diff_NLPD","diff_RMSE","diff_coverage95","diff_Brier","diff_energy"))
write.csv(expanded_summary,file.path(outdir,"graph_summary.csv"),row.names=FALSE)
write.csv(expanded_forecast_summary,file.path(outdir,"forecast_summary.csv"),row.names=FALSE)
write.csv(paired_summary,file.path(outdir,"paired_graph_summary.csv"),row.names=FALSE)
write.csv(paired_forecast_summary,file.path(outdir,"paired_forecast_summary.csv"),row.names=FALSE)
print(expanded_summary[,c("n","true_L","density","rule","n_runs","edges_mean","precision_mean","recall_mean","F1_mean","SHD_mean")],row.names=FALSE)
cat("Successful runs:",length(ok),"/",nrow(config),"; failures:",length(bad),"\n")
cat("Results:",outdir,"\n")
