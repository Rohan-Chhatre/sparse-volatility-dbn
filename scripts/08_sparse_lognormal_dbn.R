# CSE 5830 | M7 extension. Run from project root AFTER scripts 04–06.
# Separate outputs preserve all original M0–M6 results. No test retuning.
library(arrow); library(data.table); library(grpnet)
source('R/gamma_dbn_functions.R')
S <- 5000L
root <- 'results/empirical'
validation_dir <- file.path(root,'validation')
fixed_dir <- file.path(root,'test_fixed')
exp_dir <- file.path(root,'test_expanding_20sessions')
out <- file.path(root,'M0_M7_extension')
for(d in c(out,file.path(out,'validation'),file.path(out,'test_fixed'),file.path(out,'test_expanding_20sessions'))) dir.create(d,recursive=TRUE,showWarnings=FALSE)
saved <- readRDS(file.path(validation_dir,'training_fits.rds'))
assets <- saved$assets; p <- length(assets); orders <- saved$orders; nlambda <- saved$nlambda
panel <- as.data.table(read_parquet('data/processed/rv_model_panel_C.parquet')); panel[,date:=as.Date(date)]; setorder(panel,date)
stopifnot(!anyDuplicated(panel$date),identical(as.character(panel$split),rep(c('train','validation','test'),c(709L,236L,237L))))
Y <- as.matrix(panel[,..assets]); stopifnot(all(is.na(Y)|(is.finite(Y)&Y>0)))
# Gaussian group lasso on log response; training-only standardization of X.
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
# 1. Select on exact same training/validation targets as script 04.
end_val<-max(which(panel$split=='validation')); Ydev<-Y[seq_len(end_val),,drop=FALSE]
tr<-match(as.Date(saved$training_dates),panel$date); va<-match(as.Date(saved$validation_dates),panel$date)
stopifnot(!anyNA(tr),!anyNA(va),all(panel$split[tr]=='train'),all(panel$split[va]=='validation'),
          identical(tr,which(panel$split[seq_len(end_val)]=='train' & lag_design(Ydev,max(orders))$ok)),
          identical(va,which(panel$split[seq_len(end_val)]=='validation' & lag_design(Ydev,22L)$ok)))
validation_rows<-list(); best<-NULL; best_score<-Inf
for(L in orders) {
  cat('M7 validation path, L=',L,'\n'); d<-lag_design(Ydev,L); path<-fit_ln_path(d,tr)
  for(m in path) {
    eta<-ln_eta(m,d$X[va,,drop=FALSE]); y<-Ydev[va,,drop=FALSE]; sig<-rep(m$sigma,each=nrow(y)); mu<-exp(sweep(eta,2,m$sigma^2/2,'+'))
    lo<-matrix(qlnorm(.025,as.vector(eta),sig),nrow(y),p); hi<-matrix(qlnorm(.975,as.vector(eta),sig),nrow(y),p)
    nll<-mean(-dlnorm(as.vector(y),as.vector(eta),sig,log=TRUE)); stable<-is.finite(m$rho)&&m$rho<1
    z<-data.table(model='M7',L=L,ratio=m$ratio,index=m$index,rho=m$rho,stable=stable,edges=sum(adjacency(m$B)),
      RMSE=sqrt(mean((y-mu)^2)),MAE=mean(abs(y-mu)),QLIKE=mean(y/mu-log(y/mu)-1),nonpositive=sum(mu<=0),NLPD=nll,
      coverage95=mean(y>=lo&y<=hi),width95=mean(hi-lo))
    validation_rows[[length(validation_rows)+1L]]<-z
    if(stable && is.finite(nll) && all(is.finite(mu)&mu>0) && nll<best_score) {best<-m; best_score<-nll}
  }
}
stopifnot(!is.null(best)); v<-rbindlist(validation_rows); vd<-file.path(out,'validation')
fwrite(v,file.path(vd,'M7_candidates.csv')); sel<-v[L==best$L&index==best$index]; print(sel)
combine <- function(old,new,file) {
  # fread may infer IDate, while computed dates are Date: normalize before binding.
  for(nm in intersect(c('origin','target','refit_date','date'),intersect(names(old),names(new)))) {
    if(inherits(old[[nm]],'Date') || inherits(new[[nm]],'Date')) {
      old[,(nm):=as.Date(as.character(get(nm)))]; new[,(nm):=as.Date(as.character(get(nm)))]
    }
  }
  z<-rbindlist(list(old,new),use.names=TRUE,fill=TRUE); fwrite(z,file); invisible(z)
}
validation_results<-combine(fread(file.path(validation_dir,'validation_results.csv')),sel[,setdiff(names(sel),c('index','stable')),with=FALSE],file.path(vd,'validation_results.csv'))
combine(fread(file.path(validation_dir,'dbn_candidates.csv')),v,file.path(vd,'dbn_candidates.csv'))
saved$fits$M7<-best; saved$validation_results<-validation_results; saveRDS(saved,file.path(vd,'training_fits.rds'))
# 2. Use existing origins and scheduled refits, never retune on test outcomes.
O<-fread(file.path(fixed_dir,'forecast_origins.csv')); O[,`:=`(origin=as.Date(origin),target=as.Date(target))]
Oe<-fread(file.path(exp_dir,'forecast_origins.csv')); Oe[,`:=`(origin=as.Date(origin),target=as.Date(target))]; setorder(O,horizon,origin);setorder(Oe,horizon,origin)
stopifnot(identical(as.data.frame(O),as.data.frame(Oe)))
O[,`:=`(t=match(origin,panel$date),u=match(target,panel$date))]; stopifnot(!anyNA(O$t),!anyNA(O$u),all(O$u==O$t+O$horizon),all(O$t>=end_val),all(panel$split[O$u]=='test'))
q<-apply(Y[panel$split=='train',,drop=FALSE],2,quantile,.95,na.rm=TRUE)
refit_base<-fread(file.path(exp_dir,'refit_log.csv'))[model=='M6']; refit_base[,refit_date:=as.Date(refit_date)]
cutoffs<-sort(match(refit_base$refit_date,panel$date)); stopifnot(!anyNA(cutoffs),all(cutoffs>=end_val),min(cutoffs)==end_val)
refits<-list(); logs<-list(); edges<-list(); lag_edges<-list()
edge_rows<-function(m,date) {
  ix<-which(row(m$B[,,1])!=col(m$B[,,1]),arr.ind=TRUE); A<-adjacency(m$B); N<-edge_norms(m$B)
  data.table(refit_date=date,target=assets[ix[,1]],source=assets[ix[,2]],selected=A[ix],norm=N[ix],coefficient=if(m$L==1L)m$B[cbind(ix[,1],ix[,2],1L)] else NA_real_)
}
for(cut in cutoffs) {
  cat('M7 refit through',format(panel$date[cut]),'\n'); ya<-Y[seq_len(cut),,drop=FALSE]; rows<-which(lag_design(ya,max(orders))$ok)
  stopifnot(length(rows)==refit_base[refit_date==panel$date[cut],n_train]); m<-fit_ln_path(lag_design(ya,best$L),rows)[[best$index]]
  if(!is.finite(m$rho)||m$rho>=1||any(!is.finite(m$sigma)|m$sigma<=0)) stop('Unstable or invalid M7 refit at ',panel$date[cut],'; no retuning or silent replacement')
  stopifnot(isTRUE(all.equal(m$ratio,best$ratio,tolerance=1e-7))); key<-as.character(cut);refits[[key]]<-m
  logs[[key]]<-data.table(model='M7',L=m$L,n_train=length(rows),rho=m$rho,edges=sum(adjacency(m$B)),ratio=m$ratio,refit_date=panel$date[cut]); edges[[key]]<-edge_rows(m,panel$date[cut])
  lag_edges[[key]]<-rbindlist(lapply(seq_len(m$L),function(l) {ix<-which(row(m$B[,,l])!=col(m$B[,,l]),arr.ind=TRUE);data.table(refit_date=panel$date[cut],source=assets[ix[,2]],target=assets[ix[,1]],lag=l,coefficient=m$B[cbind(ix[,1],ix[,2],l)])}))
}
ed<-file.path(out,'test_expanding_20sessions'); eh<-rbindlist(edges); fwrite(eh,file.path(ed,'M7_edge_history.csv')); fwrite(rbindlist(lag_edges),file.path(ed,'M7_lag_coefficients.csv'))
freq<-eh[,.(frequency=mean(selected),mean_norm=mean(norm),n_refits=.N),by=.(source,target)]; setorder(freq,-frequency,-mean_norm); fwrite(freq,file.path(ed,'M7_edge_frequency.csv'))
combine(fread(file.path(exp_dir,'refit_log.csv')),rbindlist(logs),file.path(ed,'refit_log.csv')); saveRDS(list(refits=refits,cutoffs=cutoffs,assets=assets,locked=best),file.path(ed,'M7_refits.rds'))
fwrite(edge_rows(best,panel$date[max(tr)]),file.path(out,'test_fixed','M7_edge_history.csv'))
# 3. Analytic marginal means/intervals, simulation for joint energy and CRPS.
crps_sample<-function(x,y) {x<-sort(x);n<-length(x);mean(abs(x-y))-sum((2*seq_len(n)-n-1)*x)/n^2}
energy_sample<-function(x,y) {n<-nrow(x); a<-seq_len(floor(n/2));b<-a+length(a);mean(sqrt(rowSums(sweep(x,2,y,'-')^2)))-.5*mean(sqrt(rowSums((x[a,,drop=FALSE]-x[b,,drop=FALSE])^2)))}
strict_mean<-function(x) if(all(is.finite(x))) mean(x) else NA_real_
for(regime in c('fixed','expanding')) {
  old<-if(regime=='fixed')fixed_dir else exp_dir; dest<-file.path(out,basename(old)); rows<-list();joint<-list(); analytic5<-list()
  for(k in seq_len(nrow(O))) {
    t<-O$t[k]; h<-O$horizon[k]; u<-O$u[k]; cut<-if(regime=='fixed')max(which(panel$split=='train')) else max(cutoffs[cutoffs<=t]); m<-if(regime=='fixed')best else refits[[as.character(cut)]]
    hist<-Y[(t-21L):t,,drop=FALSE];y<-Y[u,];stopifnot(all(is.finite(hist)),all(is.finite(y)),cut<=t)
    pr<-ln_forecast(m,hist,h);lo<-qlnorm(.025,pr$eta,pr$sd);hi<-qlnorm(.975,pr$eta,pr$sd);tailprob<-plnorm(q,pr$eta,pr$sd,lower.tail=FALSE)
    set.seed(583050L+100L*t+h); draws<-exp(sweep(matrix(rnorm(S*p),S,p)%*%chol(pr$cov),2,pr$eta,'+'));stopifnot(all(is.finite(draws)&draws>0))
    crps<-vapply(seq_len(p),function(i)crps_sample(draws[,i],y[i]),numeric(1)); jp<-mean(rowSums(sweep(draws,2,q,'>'))>=2L)
    if(h==1L) {count<-1;for(prob in tailprob)count<-c(count*(1-prob),0)+c(0,count*prob);jp<-sum(count[-c(1,2)])}
    nll<- -dlnorm(y,pr$eta,pr$sd,log=TRUE);rr<-y/pr$mu
    rows[[k]]<-data.table(model='M7',horizon=h,origin=panel$date[t],target=panel$date[u],ticker=assets,
      actual=as.numeric(y),forecast=pr$mu,finite_mean=TRUE,mean_check=if(h==5L)'analytic' else 'not_needed',lo=lo,hi=hi,
      nlpd=if(h==1L)nll else NA_real_,pit=if(h==1L)plnorm(y,pr$eta,pr$sd) else NA_real_,
      pearson=if(h==1L)(y-pr$mu)/(pr$mu*sqrt(expm1(pr$sd^2))) else NA_real_,crps=crps,qlike=rr-log(rr)-1,tailprob=tailprob,high=as.logical(y>q))
    joint[[k]]<-data.table(model='M7',horizon=h,origin=panel$date[t],target=panel$date[u],energy=energy_sample(draws,y),jointprob=jp,jointactual=sum(y>q)>=2L)
    if(regime=='expanding') {rows[[k]][,refit_date:=panel$date[cut]];joint[[k]][,refit_date:=panel$date[cut]]}
    if(h==5L) analytic5[[length(analytic5)+1L]]<-data.table(origin=panel$date[t],target=panel$date[u],ticker=assets,NLPD=nll)
  }
  pred<-rbindlist(rows); jp<-rbindlist(joint); stopifnot(nrow(pred)==nrow(O)*p)
  oldpred<-fread(file.path(old,'predictions.csv')); oldjp<-fread(file.path(old,'joint_predictions.csv'))
  # Match common targets and values to existing M6 before merging.
  check<-merge(pred[,.(horizon,origin=as.character(origin),target=as.character(target),ticker,actual)],oldpred[model=='M6',.(horizon,origin=as.character(origin),target=as.character(target),ticker,old_actual=actual)],by=c('horizon','origin','target','ticker'))
  stopifnot(nrow(check)==nrow(pred),all(abs(check$actual-check$old_actual)<1e-9))
  combine(oldpred,pred,file.path(dest,'predictions.csv')); combine(oldjp,jp,file.path(dest,'joint_predictions.csv'))
  scores<-pred[,.(n_origins=uniqueN(origin),n_targets=.N,RMSE=sqrt(mean((actual-forecast)^2)),MAE=mean(abs(actual-forecast)),QLIKE=mean(qlike),NLPD=strict_mean(nlpd),CRPS=mean(crps),coverage95=mean(actual>=lo&actual<=hi),width95=mean(hi-lo),Brier=mean((tailprob-high)^2),nonpositive=sum(forecast<=0),undefined_mean=sum(!finite_mean),unchecked_mean=sum(mean_check=='not_checked')),by=.(model,horizon)]
  scores<-merge(scores,jp[,.(energy=mean(energy),joint_Brier=mean((jointprob-jointactual)^2),joint_events=sum(jointactual)),by=.(model,horizon)],by=c('model','horizon'))
  test_results<-combine(fread(file.path(old,'test_results.csv')),scores,file.path(dest,'test_results.csv')); print(test_results[order(horizon,model)])
  asset_results<-pred[,.(RMSE=sqrt(mean((actual-forecast)^2)),MAE=mean(abs(actual-forecast)),QLIKE=mean(qlike),NLPD=strict_mean(nlpd),CRPS=mean(crps),coverage95=mean(actual>=lo&actual<=hi)),by=.(model,horizon,ticker)]
  combine(fread(file.path(old,'asset_results.csv')),asset_results,file.path(dest,'asset_results.csv'))
  fwrite(rbindlist(analytic5),file.path(dest,'M7_analytic_H5_NLPD.csv')) # not ranked against unavailable benchmark scores
  r<-dcast(pred[horizon==1],target~ticker,value.var='pearson'); fwrite(as.data.table(cor(as.matrix(r[,..assets])),keep.rownames='ticker'),file.path(dest,'M7_residual_cor.csv'))
  mlast<-if(regime=='fixed')best else refits[[as.character(max(cutoffs))]]; fwrite(edge_rows(mlast,if(regime=='fixed')panel$date[max(tr)] else panel$date[max(cutoffs)])[selected==TRUE],file.path(dest,'M7_edges.csv'))
}
# 4. Combined fixed/expanding comparison and M7 interval plots.
fs<-fread(file.path(out,'test_fixed','test_results.csv')); es<-fread(file.path(ed,'test_results.csv'))
compare_cols<-c('model','horizon','RMSE','QLIKE','NLPD','coverage95')
cmp<-merge(fs[,..compare_cols],es[,..compare_cols],by=c('model','horizon'),suffixes=c('_fixed','_expanding'))
cmp[,RMSE_delta:=RMSE_expanding-RMSE_fixed]; fwrite(cmp,file.path(out,'fixed_vs_expanding.csv'))
fp<-fread(file.path(out,'test_fixed','predictions.csv'))[model=='M7']; ep<-fread(file.path(ed,'predictions.csv'))[model=='M7']
for(h in c(1L,5L)) {
  for(regime in c('fixed','expanding')) {
    zz<-if(regime=='fixed')fp else ep; dest<-if(regime=='fixed')file.path(out,'test_fixed') else ed
    png(file.path(dest,sprintf('M7_PI_%s_H%d.png',regime,h)),width=2200,height=2700,res=220)
    par(mfrow=c(5,2),mar=c(2.7,3.7,2.1,.8),oma=c(2,0,3,0),mgp=c(2,.6,0))
    for(i in seq_along(assets)) {
      a<-assets[i]; z<-zz[ticker==a&horizon==h]; setorder(z,target)
      other<-rbindlist(list(fp[ticker==a&horizon==h],ep[ticker==a&horizon==h]),fill=TRUE)
      lim<-c(0,max(c(other$actual,other$hi,other$forecast),na.rm=TRUE)*1.03)
      dates<-as.Date(z$target); ix<-match(dates,panel$date); runs<-cumsum(c(TRUE,diff(ix)!=1L))
      plot(dates,z$actual,type='n',ylim=lim,xlab='',ylab='Scaled RV',main=sprintf('%s | %.1f%% coverage',a,100*mean(z$actual>=z$lo&z$actual<=z$hi)))
      for(j in unique(runs)) {
        k<-which(runs==j); if(length(k)>1L) {
          polygon(c(dates[k],rev(dates[k])),c(z$lo[k],rev(z$hi[k])),border=NA,col=adjustcolor('#6495c5',alpha.f=.25))
          lines(dates[k],z$actual[k],col='black');lines(dates[k],z$forecast[k],col='#275cb4')
        } else {segments(dates[k],z$lo[k],dates[k],z$hi[k],col='#6495c5');points(dates[k],z$actual[k],pch=16,cex=.5);points(dates[k],z$forecast[k],pch=16,cex=.5,col='#275cb4')}
      }
      if(i==1L)legend('topright',c('Actual','Mean','95% PI'),col=c('black','#275cb4','#6495c5'),lty=c(1,1,1),bty='n',cex=.65)
    }
    mtext(sprintf('M7 | %s parameters | H=%d | 95%% marginal prediction intervals',regime,h),outer=TRUE,side=3,line=1,font=2)
    mtext('Target date',outer=TRUE,side=1,line=.4); dev.off()
  }
}
cat('M7 complete. Combined M0–M7 outputs in ',out,'; original files unchanged.\n',sep='')
