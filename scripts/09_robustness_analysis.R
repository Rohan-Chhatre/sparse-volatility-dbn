# CSE 5830 | 09: final exploratory robustness checks; run from project root.
# Requires scripts 01v2, 02, 04–08 outputs. Does not overwrite them.
# All model choices made using training/validation only. Post-test motivated.
library(arrow); library(data.table); library(grpnet)
source('R/gamma_dbn_functions.R')
main <- function() {
  root <- 'results/empirical'; ext <- file.path(root,'M0_M7_extension')
  out <- file.path(root,'robustness_v1'); dir.create(out,recursive=TRUE,showWarnings=FALSE)
  saved <- readRDS(file.path(ext,'validation','training_fits.rds'))
  assets10 <- saved$assets
  panel <- as.data.table(read_parquet('data/processed/rv_model_panel_C.parquet'))
  panel[,date:=as.Date(date)]; setorder(panel,date)
  stopifnot(!anyDuplicated(panel$date),nrow(panel)==1182L,
    identical(as.character(panel$split),rep(c('train','validation','test'),c(709L,236L,237L))))
  O <- fread(file.path(root,'test_fixed','forecast_origins.csv'))
  O[,`:=`(origin=as.Date(origin),target=as.Date(target))]; setorder(O,horizon,origin)
  O[,`:=`(t=match(origin,panel$date),u=match(target,panel$date))]
  train_end <- max(which(panel$split=='train')); val_end <- max(which(panel$split=='validation'))
  stopifnot(!anyNA(O$t),!anyNA(O$u),all(O$u-O$t==O$horizon),all(O$t>=val_end),all(O$u>val_end))
  cuts <- sort(match(as.Date(fread(file.path(root,'test_expanding_20sessions','refit_log.csv'))[model=='M6',refit_date]),panel$date))
  stopifnot(!anyNA(cuts),min(cuts)==val_end)
  S <- 5000L; nlambda <- saved$nlambda
  writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
  # 1. Audit GLD: exact replication of the original bar-end convention.
  # A clean-looking price path is not independent confirmation of the feed.
  audit_dates <- as.Date(c('2026-01-29','2026-01-30'))
  raw <- as.data.table(read_parquet('data/raw/GLD_clean_1min.parquet'))
  raw[,date:=as.Date(datetime,tz='UTC')]
  cl <- as.POSIXlt(raw$datetime,tz='UTC'); raw[,offset:=60L*cl$hour+cl$min-570L]
  raw <- raw[date %in% audit_dates & offset>=0 & offset<390]; setorder(raw,date,offset)
  stopifnot(all(audit_dates %in% raw$date),!anyDuplicated(raw[,.(date,offset)]),all(is.finite(raw$Close)&raw$Close>0))
  audit <- list(); bars <- list(); grids <- list()
  png(file.path(out,'GLD_intraday_audit.png'),width=2200,height=1500,res=200)
  par(mfrow=c(2,2),mar=c(4,4,3,1))
  for(ii in seq_along(audit_dates)) {
    day <- audit_dates[ii]; z <- copy(raw[date==day]); z[,`:=`(bar_end=offset+1L,return_pct=100*c(NA,diff(log(Close))),gap_minutes=c(NA,diff(offset))) ]
    z[,squared_return:=return_pct^2]; bars[[ii]] <- z
    for(freq in c(5L,10L,15L)) {
      g <- seq.int(freq,390L,by=freq); ix <- findInterval(g,z$bar_end); keep <- ix>0L
      price <- age <- rep(NA_real_,length(g)); price[keep]<-z$Close[ix[keep]]; age[keep]<-g[keep]-z$bar_end[ix[keep]]
      rr <- 100*c(NA,diff(log(price))); sq <- rr^2; rv <- sum(sq,na.rm=TRUE)
      expected <- panel[date==day,GLD]; if(freq==5L && !isTRUE(all.equal(rv,expected,tolerance=1e-8))) warning('GLD 5-minute RV mismatch on ',day,'; investigate before interpreting')
      audit[[length(audit)+1L]] <- data.table(date=day,grid_minutes=freq,n_bars=nrow(z),first_grid=min(g[keep]),last_age=tail(age,1),max_age=max(age,na.rm=TRUE),fresh10=sum(age<=10,na.rm=TRUE)/length(g),n_returns=sum(is.finite(rr)),RV=rv,original_RV=expected,reproduction_error=if(freq==5L)rv-expected else NA_real_,largest_return_pct=max(abs(rr),na.rm=TRUE),largest_interval_share=max(sq,na.rm=TRUE)/rv,top3_share=sum(head(sort(sq,decreasing=TRUE,na.last=NA),3))/rv,max_bar_gap=max(z$gap_minutes,na.rm=TRUE),missing_OHLC=sum(!complete.cases(z[,.(Open,High,Low,Close)])),OHLC_violations=sum(z$Low>pmin(z$Open,z$Close)|z$High<pmax(z$Open,z$Close)|z$Low>z$High,na.rm=TRUE))
      grids[[length(grids)+1L]] <- data.table(date=day,grid_minutes=freq,endpoint=g,price=price,age=age,return_pct=rr,squared_return=sq)
      if(freq==5L) {plot(z$bar_end,z$Close,type='l',xlab='Minutes from open',ylab='Close',main=paste('GLD',day)); points(g,price,pch=16,cex=.45,col='#3979a8'); plot(g,rr,type='h',xlab='Minutes from open',ylab='5-minute log return (%)',main=paste('Return contributions',day),col='#a64b47'); abline(h=0,col='grey60')}
    }
  }
  dev.off(); audit <- rbindlist(audit); fwrite(audit,file.path(out,'GLD_audit.csv')); fwrite(rbindlist(grids),file.path(out,'GLD_grid_returns.csv')); fwrite(rbindlist(bars),file.path(out,'GLD_intraday_bars.csv')); print(audit)
  # 2. Paired loss comparisons on original M0–M7 outputs. HAC uses actual
  # trading-session distances, not row indices compressed by missing dates.
  # Loss difference = A minus B. Negative favors A. Normal approximation.
  hac <- function(d,idx,band) {
    stopifnot(length(d)==length(idx),!anyDuplicated(idx),all(is.finite(d)))
    n <- length(d); if(n<max(20L,band+2L)) return(list(n=n,delta=mean(d),se=NA_real_,lower=NA_real_,upper=NA_real_,p_value=NA_real_))
    v <- numeric(max(idx)-min(idx)+1L); v[idx-min(idx)+1L] <- d-mean(d)
    b <- min(band,length(v)-1L); ss <- sum(v^2)
    if(b>0) for(k in seq_len(b)) ss<-ss+2*(1-k/(b+1))*sum(v[(k+1L):length(v)]*v[seq_len(length(v)-k)])
    se <- sqrt(max(0,ss))/n; est <- mean(d)
    list(n=n,delta=est,se=se,lower=est-qnorm(.975)*se,upper=est+qnorm(.975)*se,p_value=if(se>0)2*pnorm(-abs(est/se)) else NA_real_)
  }
  P <- list(fixed=fread(file.path(ext,'test_fixed','predictions.csv')),expanding=fread(file.path(ext,'test_expanding_20sessions','predictions.csv')))
  J <- list(fixed=fread(file.path(ext,'test_fixed','joint_predictions.csv')),expanding=fread(file.path(ext,'test_expanding_20sessions','joint_predictions.csv')))
  for(reg in names(P)) {P[[reg]][,`:=`(origin=as.Date(origin),target=as.Date(target))]; J[[reg]][,`:=`(origin=as.Date(origin),target=as.Date(target))]}
  loss_table <- function(pr,jp) {
    z<-pr[,.(MSE=mean((actual-forecast)^2),MAE=mean(abs(actual-forecast)),QLIKE=mean(qlike),NLPD=mean(nlpd),CRPS=mean(crps)),by=.(model,horizon,origin,target)]
    merge(z,jp[,.(model,horizon,origin,target,energy,joint_Brier=(jointprob-jointactual)^2)],by=c('model','horizon','origin','target'),all.x=TRUE)
  }
  lt <- Map(loss_table,P,J); comps <- list()
  pair <- function(a,b,ida,idb,reglabel) {
    for(h in c(1L,5L)) for(metric in c('MSE','MAE','QLIKE','NLPD','CRPS','energy','joint_Brier')) {
      x<-a[model==ida&horizon==h,.(origin,target,la=get(metric))]; y<-b[model==idb&horizon==h,.(origin,target,lb=get(metric))]
      z<-merge(x,y,by=c('origin','target')); stopifnot(nrow(z)==sum(O$horizon==h)); z<-z[is.finite(la)&is.finite(lb)]; if(!nrow(z)) next
      for(band in c(5L,10L,20L)) comps[[length(comps)+1L]] <<- cbind(data.table(comparison=reglabel,A=ida,B=idb,horizon=h,metric=metric,bandwidth=band),as.data.table(hac(z$la-z$lb,match(z$origin,panel$date),band)))
    }
  }
  for(reg in names(lt)) for(ids in list(c('M6','M5'),c('M6','M4'),c('M6','M2'),c('M7','M6'),c('M7','M2'))) pair(lt[[reg]],lt[[reg]],ids[1],ids[2],reg)
  for(id in c('M6','M7')) pair(lt$expanding,lt$fixed,id,id,'expanding_minus_fixed')
  tests<-rbindlist(comps); tests[,p_BH:=p.adjust(p_value,method='BH'),by=.(comparison,horizon,metric,bandwidth)]
  fwrite(tests,file.path(out,'paired_HAC.csv'))
  # 3. Existing M7 signed lag coefficients + exact common persistent graph.
  e6<-fread(file.path(root,'test_expanding_20sessions','M6_edge_history.csv'))
  e7<-fread(file.path(ext,'test_expanding_20sessions','M7_edge_history.csv'))
  l7<-fread(file.path(ext,'test_expanding_20sessions','M7_lag_coefficients.csv'))
  f6<-e6[,.(freq6=mean(selected),coef6=mean(coefficient)),by=.(source,target)]
  f7<-e7[,.(freq7=mean(selected),norm7=mean(norm)),by=.(source,target)]
  core<-merge(f6,f7,by=c('source','target'))[freq6==1&freq7==1]; setorder(core,-norm7)
  fwrite(core,file.path(out,'shared_persistent_edges.csv'))
  lmean<-l7[,.(coefficient=mean(coefficient)),by=.(source,target,lag)]; fwrite(lmean,file.path(out,'M7_mean_lag_coefficients.csv'))
  fwrite(merge(core,lmean,by=c('source','target')),file.path(out,'shared_edges_by_lag.csv'))
  # Use a common symmetric color scale across lag panels; rows=targets.
  b<-max(abs(lmean$coefficient),1e-10); Ls<-sort(unique(lmean$lag)); p10<-length(assets10)
  png(file.path(out,'M7_signed_lag_heatmaps.png'),width=950*length(Ls),height=1100,res=180)
  par(mfrow=c(1,length(Ls)),mar=c(6,5,4,1),oma=c(2,0,2,0))
  for(l in Ls) {m<-matrix(NA_real_,p10,p10); a<-lmean[lag==l]; m[cbind(match(a$target,assets10),match(a$source,assets10))]<-a$coefficient; image(seq_len(p10),seq_len(p10),t(m[p10:1,]),zlim=c(-b,b),col=hcl.colors(101,'Blue-Red 3'),axes=FALSE,xlab='Source',ylab='Target',main=paste('Lag',l)); axis(1,seq_len(p10),assets10,las=2,cex.axis=.75);axis(2,seq_len(p10),rev(assets10),las=2,cex.axis=.75); for(i in seq_len(p10))for(j in seq_len(p10))if(is.finite(m[i,j]))text(j,p10+1-i,sprintf('%.3f',m[i,j]),cex=.48)}
  mtext(sprintf('M7 mean signed lag coefficients across refits | common scale +/- %.3f',b),outer=TRUE,side=3,line=.3);dev.off()
  png(file.path(out,'shared_persistent_network.png'),width=1800,height=1700,res=220)
  par(mar=c(2,1,4,1)); plot.new();plot.window(c(-1.3,1.3),c(-1.3,1.3),asp=1)
  order<-c('SPY','AAPL','JPM','WMT','GLD','TLT','XOM','MSFT','AMZN','NVDA'); th<-pi/2-(seq_along(order)-1)*2*pi/length(order); pos<-cbind(cos(th),sin(th));rownames(pos)<-order
  for(k in seq_len(nrow(core))) {a<-pos[core$source[k],];b0<-pos[core$target[k],];v<-b0-a;normal<-c(-v[2],v[1])/sqrt(sum(v^2));ctrl<-(a+b0)/2+normal*if(any(core$source==core$target[k]&core$target==core$source[k])) .22 else .06; u<-seq(0,1,length.out=100);xy<-outer((1-u)^2,a)+outer(2*u*(1-u),ctrl)+outer(u^2,b0); xy<-xy[sqrt(rowSums(sweep(xy,2,a,'-')^2))>.15&sqrt(rowSums(sweep(xy,2,b0,'-')^2))>.15,,drop=FALSE]; if(nrow(xy)>3){lw<-1+4*core$norm7[k]/max(core$norm7);lines(xy,col='#187a77',lwd=lw);q0<-nrow(xy);arrows(xy[q0-3,1],xy[q0-3,2],xy[q0,1],xy[q0,2],length=.12,col='#187a77',lwd=lw)}}
  symbols(pos[,1],pos[,2],circles=rep(.12,p10),inches=FALSE,add=TRUE,bg='#edf3f8',fg='#476b94');text(pos,labels=rownames(pos),font=2,cex=.9);title(main=sprintf('Shared persistent M6/M7 network | %d edges',nrow(core)),sub='Width: M7 mean group norm; sign not encoded');dev.off()
  # 4. Refit experiments. Reuse the successful estimator/forecast helpers,
  # scoped to each universe. No source() of scripts with side effects.
  run_experiment <- function(assets,experiment) {
    p<-length(assets); Y<-as.matrix(panel[,..assets]); fits<-NULL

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
fit_ln_path <- function(d,rows) {
  stopifnot(all(d$ok[rows])); X <- d$X[rows,,drop=FALSE]; Z <- log(d$Y[rows,,drop=FALSE]); L <- d$L
  center <- colMeans(X); scale <- apply(X,2,sd); stopifnot(all(is.finite(scale)&scale>0))
  Xs <- sweep(sweep(X,2,center,'-'),2,scale,'/')
  paths <- lapply(seq_len(p),function(i) {
    w <- rep(1,p); w[i]<-0
    f <- grpnet(x=Xs,y=Z[,i],group=d$group,family='gaussian',alpha=1,penalty='LASSO',penalty.factor=w,
                nlambda=nlambda,lambda.min.ratio=1e-3,standardized=FALSE,orthogonalized=FALSE,
                intercept=TRUE,thresh=1e-7,maxit=10000L)
    C <- as.matrix(coef(f)); stopifnot(nrow(C)==ncol(X)+1L,ncol(C)==nlambda,length(f$lambda)==nlambda)
    eta <- sweep(Xs%*%C[-1,,drop=FALSE],2,C[1,],'+'); raw<-unscale_path(C,center,scale)
    eta_raw<-sweep(X%*%raw[-1,,drop=FALSE],2,raw[1,],'+'); stopifnot(isTRUE(all.equal(unname(eta),unname(eta_raw),tolerance=1e-8)))
    list(C=raw,sigma=sqrt(colMeans((Z[,i]-eta)^2)),ratio=f$lambda/f$lambda[1])
  })
  ratios<-paths[[1]]$ratio
  stopifnot(all(vapply(paths,function(a)isTRUE(all.equal(a$ratio,ratios,tolerance=1e-7)),logical(1))))
  lapply(seq_len(nlambda),function(s) {
    C<-vapply(paths,function(a)a$C[,s],numeric(1+p*L)); sig<-vapply(paths,function(a)a$sigma[s],numeric(1))
    B<-array(0,c(p,p,L)); for(j in seq_len(p)) for(l in seq_len(L)) B[,j,l]<-C[1L+(j-1L)*L+l,]
    list(alpha=as.numeric(C[1,]),B=B,sigma=sig,L=L,p=p,rho=companion_radius(B),ratio=ratios[s],index=s)
  })
}
ln_eta <- function(m,X) {C<-model_coef(m); sweep(X%*%C[-1,,drop=FALSE],2,C[1,],'+')}
# Exact H-step conditional distribution of log RV from companion recursion.
# Current state is (Z_t, Z_{t-1}, ..., Z_{t-L+1}); innovations independent by node.
ln_forecast <- function(m,hist,H) {
  L<-m$L; k<-p*L; F<-matrix(0,k,k)
  F[seq_len(p),]<-do.call(cbind,lapply(seq_len(L),function(l)m$B[,,l]))
  if(L>1L) F[(p+1L):k,seq_len(p*(L-1L))]<-diag(p*(L-1L))
  a<-c(m$alpha,rep(0,k-p)); V<-matrix(0,k,k); V[seq_len(p),seq_len(p)]<-diag(m$sigma^2,p)
  z<-as.vector(t(log(hist[nrow(hist)-seq_len(L)+1L,,drop=FALSE]))); P<-matrix(0,k,k)
  for(h in seq_len(H)) {z<-as.vector(a+F%*%z); P<-F%*%P%*%t(F)+V}
  cov<-P[seq_len(p),seq_len(p),drop=FALSE]; cov<-(cov+t(cov))/2
  sd<-sqrt(diag(cov)); mu<-exp(z[seq_len(p)]+sd^2/2)
  stopifnot(all(is.finite(mu)&mu>0),all(is.finite(sd)&sd>0))
  list(eta=z[seq_len(p)],sd=sd,cov=cov,mu=mu)
}


    orders<-if(experiment=='matched_lags')c(1L,3L) else saved$orders
    # For both experiments retain the original max-L=10 training rule.
    dmax<-lag_design(Y,max(saved$orders)); d22<-lag_design(Y,22L)
    tr<-which(seq_len(nrow(Y))<=train_end & dmax$ok)
    va<-which(seq_len(nrow(Y))>train_end & seq_len(nrow(Y))<=val_end & d22$ok)
    stopifnot(length(tr)>p*max(saved$orders)+1L,length(va)>0L)
    # Match 10-asset original dates for all reported test comparisons.
    q<-apply(Y[seq_len(train_end),,drop=FALSE],2,quantile,.95,na.rm=TRUE)
    train_models<-list(); candidates<-list(); configs<-list(); allpred<-list(); logs<-list(); failures<-list()
    harX<-lapply(seq_len(p),function(i)har_design(Y[,i]))
    fit_har<-function(id,cut) {
      models<-lapply(seq_len(p),function(i){xx<-harX[[i]];yy<-Y[,i];rr<-which(seq_len(nrow(Y))<=cut&complete.cases(xx,yy));x<-xx[rr,,drop=FALSE];y<-yy[rr];if(id=='M3')return(safe_glm(log(x),y));f<-if(id=='M1')lm.fit(cbind(1,x),y)else lm.fit(cbind(1,log(x)),log(y));stopifnot(f$rank==4L,all(is.finite(f$coefficients)));list(coef=unname(f$coefficients),sdlog=sqrt(mean(f$residuals^2)))})
      list(type=id,models=models)
    }
    get_path<-function(id,L,rr) {
      d<-lag_design(Y,L)
      if(id=='M7')return(fit_ln_path(d,rr))
      if(id=='M6'){a<-fit_gamma_path(d,rr,nlambda);return(lapply(seq_along(a$models),function(i){m<-a$models[[i]];m$ratio<-a$ratio[i];m$index<-i;m}))}
      m<-fit_unpenalized(d,rr,independent=id=='M4');m$index<-1L;m$ratio<-NA_real_;list(m)
    }
    val_score<-function(id,m,L) {
      d<-lag_design(Y,L); y<-Y[va,,drop=FALSE];x<-d$X[va,,drop=FALSE]
      if(id=='M7'){eta<-ln_eta(m,x);return(mean(-dlnorm(as.vector(y),as.vector(eta),rep(m$sigma,each=nrow(y)),log=TRUE)))}
      mean(nll_matrix(y,one_step(m,x),m$k))
    }
    # Matched-lag comparison: separate validation tuning at each fixed L.
    # No-GLD: reselect L/ratio on the nine-asset development data only.
    specs<-if(experiment=='matched_lags')data.table(label=c('M6_L1','M7_L1','M6_L3','M7_L3'),id=c('M6','M7','M6','M7'),forceL=c(1L,1L,3L,3L))else data.table(label=paste0('M',0:7),id=paste0('M',0:7),forceL=NA_integer_)
    # Fit candidate paths on training only, common rows across orders.
    for(k in seq_len(nrow(specs))) {
      id<-specs$id[k]; label<-specs$label[k]; fixedL<-specs$forceL[k]
      if(id=='M0'){train_models[[label]]<-list(type='M0'); configs[[label]]<-data.table(label=label,id=id,L=1L,index=NA_integer_,ratio=NA_real_,validation_NLPD=NA_real_,edges=0L,rho=NA_real_);next}
      if(id %in% c('M1','M2','M3')){train_models[[label]]<-fit_har(id,train_end); configs[[label]]<-data.table(label=label,id=id,L=22L,index=NA_integer_,ratio=NA_real_,validation_NLPD=NA_real_,edges=0L,rho=NA_real_);next}
      best<-NULL; bs<-Inf
      for(L in if(is.na(fixedL))orders else fixedL) {
        path<-get_path(id,L,tr)
        for(m in path) {sc<-val_score(id,m,L);stable<-is.finite(m$rho)&&m$rho<1;valid<-if(id=='M7')all(is.finite(m$sigma)&m$sigma>0)else all(is.finite(m$k)&m$k>0); if(!valid)sc<-Inf
          candidates[[length(candidates)+1L]]<-data.table(label=label,id=id,L=L,index=m$index,ratio=m$ratio,NLPD=sc,stable=stable,edges=sum(adjacency(m$B)),rho=m$rho)
          if(stable&&is.finite(sc)&&sc<bs){best<-m;bs<-sc}
        }
      }
      if(is.null(best))stop('No stable finite candidate: ',label)
      train_models[[label]]<-best;configs[[label]]<-data.table(label=label,id=id,L=best$L,index=best$index,ratio=best$ratio,validation_NLPD=bs,edges=sum(adjacency(best$B)),rho=best$rho)
    }
    config<-rbindlist(configs); fwrite(config,file.path(out,paste0(experiment,'_selection.csv')));fwrite(rbindlist(candidates),file.path(out,paste0(experiment,'_candidates.csv')))
    fwrite(data.table(experiment=experiment,p=p,common_train=length(tr),common_validation=length(va),test_H1=sum(O$horizon==1),test_H5=sum(O$horizon==5)),file.path(out,paste0(experiment,'_samples.csv')))
    # Per-cutoff estimation and scoring; selected hyperparameters remain locked.
    # An extra frozen train+validation fit isolates later updates.
    for(label0 in config$label) {
      cfg<-config[label==label0];id<-cfg$id; m0<-train_models[[label0]]; models<-list(); models[[as.character(train_end)]]<-m0
      for(cut in cuts) {
        ans<-tryCatch({if(id=='M0')m0 else if(id %in% c('M1','M2','M3'))fit_har(id,cut) else {
          rr<-which(seq_len(nrow(Y))<=cut & dmax$ok);m<-get_path(id,cfg$L,rr)[[cfg$index]]
          if(!is.na(cfg$ratio))stopifnot(isTRUE(all.equal(m$ratio,cfg$ratio,tolerance=1e-7)))
          stopifnot(is.finite(m$rho),m$rho<1,if(id=='M7')all(is.finite(m$sigma)&m$sigma>0)else all(is.finite(m$k)&m$k>0));m
        }},error=function(e){failures[[length(failures)+1L]]<<-data.table(label=label0,cutoff=panel$date[cut],message=conditionMessage(e));NULL})
        if(!is.null(ans)){models[[as.character(cut)]]<-ans; logs[[length(logs)+1L]]<-data.table(label=label0,cutoff=panel$date[cut],n_common=sum(dmax$ok[seq_len(cut)]),rho=if(is.null(ans$rho))NA_real_ else ans$rho,edges=if(is.null(ans$B))0L else sum(adjacency(ans$B)))}
      }
      # Do not quietly substitute or delete failed fits. Other models continue.
      for(reg in c('fixed','frozen_dev','expanding')) {
        required<-if(reg=='fixed')train_end else if(reg=='frozen_dev')val_end else cuts
        if(!all(as.character(required)%in%names(models)))next
        cat(experiment,label0,reg,'\n'); prlist<-list()
        for(ii in seq_len(nrow(O))) {
          t<-O$t[ii];h<-O$horizon[ii];u<-O$u[ii];cut<-if(reg=='fixed')train_end else if(reg=='frozen_dev')val_end else max(cuts[cuts<=t]);m<-models[[as.character(cut)]];fits<-setNames(list(m),id)
          hist<-Y[(t-21L):t,,drop=FALSE]; y<-Y[u,];stopifnot(cut<=t,all(is.finite(hist)),all(is.finite(y)))
          a<-tryCatch({prob<-!id %in% c('M0','M1');lo<-hi<-crps<-nll<-tp<-rep(NA_real_,p);energy<-jp<-NA_real_;finite<-rep(TRUE,p)
            if(!prob){mu<-if(h==1L)one_params(id,hist)$mu else as.numeric(forward(id,hist,h,1L))}else{
              set.seed(583050L+100L*t+h)
              if(id=='M7'){par0<-ln_forecast(m,hist,h);mu<-par0$mu;lo<-qlnorm(.025,par0$eta,par0$sd);hi<-qlnorm(.975,par0$eta,par0$sd);tp<-plnorm(q,par0$eta,par0$sd,lower.tail=FALSE);if(h==1L)nll<- -dlnorm(y,par0$eta,par0$sd,log=TRUE);draws<-exp(sweep(matrix(rnorm(S*p),S,p)%*%chol(par0$cov),2,par0$eta,'+'))}
              else {draws<-forward(id,hist,h,S);if(h==1L){pa<-one_params(id,hist);mu<-pa$mu;if(id=='M2'){lo<-qlnorm(.025,pa$eta,pa$sd);hi<-qlnorm(.975,pa$eta,pa$sd);tp<-plnorm(q,pa$eta,pa$sd,lower.tail=FALSE);nll<- -dlnorm(y,pa$eta,pa$sd,log=TRUE)}else{sc<-mu/pa$k;lo<-qgamma(.025,pa$k,scale=sc);hi<-qgamma(.975,pa$k,scale=sc);tp<-pgamma(q,pa$k,scale=sc,lower.tail=FALSE);nll<- -dgamma(y,pa$k,scale=sc,log=TRUE)}}else{mu<-colMeans(draws);if(id %in% c('M4','M5','M6'))finite<-as.logical(mean_exists(m,h)[,h]);mu[!finite]<-NA_real_;lo<-apply(draws,2,quantile,.025);hi<-apply(draws,2,quantile,.975);tp<-colMeans(sweep(draws,2,q,'>'))}}
              stopifnot(all(is.finite(draws)&draws>0));crps<-vapply(seq_len(p),function(i)crps_sample(draws[,i],y[i]),numeric(1));energy<-energy_sample(draws,y);jp<-mean(rowSums(sweep(draws,2,q,'>'))>=2L)
              if(h==1L){cnt<-1;for(v in tp)cnt<-c(cnt*(1-v),0)+c(0,cnt*v);jp<-sum(cnt[-c(1,2)])}
            }
            stopifnot(all(is.finite(mu[finite])));rr<-y/mu;ql<-rep(NA_real_,p);ok<-is.finite(rr)&rr>0;ql[ok]<-rr[ok]-log(rr[ok])-1
            data.table(experiment=experiment,model=label0,base_model=id,regime=reg,horizon=h,origin=panel$date[t],target=panel$date[u],cutoff=panel$date[cut],ticker=assets,actual=as.numeric(y),forecast=as.numeric(mu),lo=lo,hi=hi,nlpd=nll,crps=crps,qlike=ql,tailprob=tp,high=as.logical(y>q),finite_mean=finite,mean_unchecked=h>1L&&id%in%c('M2','M3'),energy=energy,jointprob=jp,jointactual=sum(y>q)>=2L)
          },error=function(e){failures[[length(failures)+1L]]<<-data.table(label=label0,cutoff=panel$date[cut],message=paste(reg,format(panel$date[t]),h,conditionMessage(e)));NULL})
          if(!is.null(a))prlist[[length(prlist)+1L]]<-a
        }
        if(length(prlist)==nrow(O))allpred[[length(allpred)+1L]]<-rbindlist(prlist) # no partial scores
      }
    }
    fail<-if(length(failures))rbindlist(failures)else data.table(label=character(),cutoff=as.Date(character()),message=character());fwrite(fail,file.path(out,paste0(experiment,'_failures.csv')))
    fwrite(rbindlist(logs),file.path(out,paste0(experiment,'_refit_log.csv')))
    if(!length(allpred))stop('No complete prediction sets for ',experiment); pred<-rbindlist(allpred);fwrite(pred,file.path(out,paste0(experiment,'_predictions.csv')))
    pred
  }
  score <- function(z) {
    train_scale <- vapply(assets10,function(a)mean(panel[[a]][seq_len(train_end)],na.rm=TRUE),numeric(1)); z <- copy(z); z[,scale_train:=unname(train_scale[ticker])]
    sm<-function(x)if(all(is.finite(x)))mean(x)else NA_real_
    z[,.(n_targets=.N,n_origins=uniqueN(origin),RMSE=sqrt(sm((actual-forecast)^2)),MAE=sm(abs(actual-forecast)),NRMSE=sqrt(sm(((actual-forecast)/scale_train)^2)),NMAE=sm(abs(actual-forecast)/scale_train),QLIKE=sm(qlike),NLPD=sm(nlpd),CRPS=sm(crps),coverage95=sm(as.numeric(actual>=lo&actual<=hi)),width95=sm(hi-lo),Brier=sm((tailprob-high)^2),energy=sm(energy),joint_Brier=sm((jointprob-jointactual)^2),undefined_mean=sum(!finite_mean),unchecked_mean=sum(mean_unchecked)),by=.(experiment,model,regime,horizon)]
  }
  matched<-run_experiment(assets10,'matched_lags'); ms<-score(matched);fwrite(ms,file.path(out,'matched_lags_scores.csv'));print(ms)
  nine<-run_experiment(setdiff(assets10,'GLD'),'without_GLD');ns<-score(nine);fwrite(ns,file.path(out,'without_GLD_scores.csv'));print(ns)
  # Re-score original 10-node predictions on exactly the same nine assets and
  # origins, WITHOUT re-estimation: distinguishes evaluation composition from
  # fitting changes. Joint energy/event cannot be recovered from marginals.
  r<-rbindlist(lapply(names(P),function(reg){z<-copy(P[[reg]][ticker!='GLD']);z[,`:=`(experiment='original_10_scored_on_9',regime=reg,energy=NA_real_,jointprob=NA_real_,jointactual=NA_real_,mean_unchecked=mean_check=='not_checked')];z}),use.names=TRUE,fill=TRUE)
  stopifnot(all(r[,.N,by=.(model,regime,horizon)]$N==9L*220L));fwrite(score(r),file.path(out,'original_10_scored_on_9.csv'))
  cat('Robustness checks saved in ',out,'\n',sep='')
}
main()
