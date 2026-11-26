# CSE 5830 | 07: M6 network analysis, no estimation
library(data.table)
network_analysis <- function(input_dir='results/empirical/test_expanding_20sessions',
                             model='M6', out_dir='figures/network/M6') {
  assets <- c('AAPL','AMZN','GLD','JPM','MSFT','NVDA','SPY','TLT','WMT','XOM')
  h <- fread(file.path(input_dir,paste0(model,'_edge_history.csv')))
  h[,refit_date:=as.Date(refit_date)]
  stopifnot(all(c('source','target','selected','norm','refit_date') %in% names(h)),
            all(h$source %in% assets),all(h$target %in% assets),all(h$source!=h$target),
            !anyDuplicated(h[,.(source,target,refit_date)]),all(h[,.N,by=refit_date]$N==90L))
  signed <- 'coefficient' %in% names(h) && all(is.finite(h$coefficient))
  if(!signed) h[,coefficient:=NA_real_]
  stopifnot(all(is.finite(h$norm)),all(h$norm>=0),!anyNA(h$selected))
  dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
  s <- h[,.(frequency=mean(selected),n_selected=sum(selected),n_refits=.N,
            mean_norm=mean(norm),mean_coefficient=mean(coefficient),
            sign_consistent=if(signed && any(selected)) uniqueN(sign(coefficient[selected]))==1L else NA),
         by=.(source,target)]
  setorder(s,-frequency,-mean_norm,source,target)
  core <- s[frequency==1]; top <- head(core,10L)
  last <- h[refit_date==max(refit_date)&selected==TRUE,
            .(source,target,mean_norm=norm,mean_coefficient=coefficient)]
  fwrite(s,file.path(out_dir,'edge_summary.csv')); fwrite(top,file.path(out_dir,'top_persistent_edges.csv'))
  order <- c('SPY','AAPL','JPM','WMT','GLD','TLT','XOM','MSFT','AMZN','NVDA')
  theta <- pi/2-(seq_along(order)-1)*2*pi/length(order)
  pos <- cbind(cos(theta),sin(theta)); rownames(pos)<-order
  positive <- '#187a77'; negative <- '#b34d4d'; ink <- '#203247'
  maxw <- max(c(last$mean_norm,core$mean_norm,1e-10))
  graph <- function(e,title,sub,dense=FALSE) {
    plot.new(); plot.window(xlim=c(-1.32,1.32),ylim=c(-1.3,1.3),asp=1)
    title(main=title,sub=sub,cex.main=1.05,cex.sub=.8)
    for(k in seq_len(nrow(e))) {
      a <- pos[e$source[k],]; b <- pos[e$target[k],]; v <- b-a
      reverse <- any(e$source==e$target[k]&e$target==e$source[k])
      normal <- c(-v[2],v[1])/sqrt(sum(v^2))
      ctrl <- (a+b)/2+normal*if(reverse) .18 else .045
      u <- seq(0,1,length.out=100)
      xy <- outer((1-u)^2,a)+outer(2*u*(1-u),ctrl)+outer(u^2,b)
      ok <- sqrt(rowSums(sweep(xy,2,a,'-')^2))>.15 & sqrt(rowSums(sweep(xy,2,b,'-')^2))>.15
      xy <- xy[ok,,drop=FALSE]; if(nrow(xy)<3) next
      col <- if(signed && e$mean_coefficient[k]<0) negative else positive
      col <- adjustcolor(col,alpha.f=if(dense) .46 else .92)
      lw <- .65+3.3*e$mean_norm[k]/maxw
      lines(xy,col=col,lwd=lw); m<-nrow(xy)
      arrows(xy[m-2,1],xy[m-2,2],xy[m,1],xy[m,2],length=.10,angle=24,col=col,lwd=lw)
    }
    symbols(pos[,1],pos[,2],circles=rep(.115,nrow(pos)),inches=FALSE,add=TRUE,bg='#edf3f8',fg='#6c879c')
    text(pos,labels=rownames(pos),cex=.8,font=2,col=ink)
    legend('bottom',legend=if(signed)c('Positive','Negative') else 'Group norm (unsigned)',col=if(signed)c(positive,negative) else positive,lwd=2,bty='n',horiz=TRUE,cex=.75,inset=-.01)
  }
  png(file.path(out_dir,'01_top10_persistent.png'),width=1800,height=1800,res=220)
  par(mar=c(4,1,4,1)); graph(top,paste(model,'| strongest persistent edges'),sprintf('Selected at every refit; %d of %d persistent edges',nrow(top),nrow(core))); dev.off()
  png(file.path(out_dir,'02_full_and_persistent.png'),width=2800,height=1500,res=220)
  par(mfrow=c(1,2),mar=c(4,1,4,1)); graph(last,paste('Last refit |',nrow(last),'edges'),as.character(max(h$refit_date)),TRUE); graph(core,paste('Persistent core |',nrow(core),'edges'),'Mean coefficient across refits',TRUE); dev.off()
  heat <- function(value,title,cols,lim,formatval) {
    m<-matrix(NA_real_,10,10,dimnames=list(assets,assets)); m[cbind(match(s$target,assets),match(s$source,assets))]<-s[[value]]
    image(1:10,1:10,t(m[10:1,]),col=cols,zlim=lim,axes=FALSE,xlab='Source',ylab='Target',main=title)
    axis(1,1:10,assets,las=2,cex.axis=.75); axis(2,1:10,rev(assets),las=2,cex.axis=.75)
    for(i in 1:10) for(j in 1:10) {v<-m[i,j]; text(j,11-i,if(is.na(v)) '-' else formatval(v),cex=.65,col=if(is.na(v)) 'grey50' else if(abs(v)> .65*max(abs(lim))) 'white' else ink)}
  }
  png(file.path(out_dir,'03_frequency_and_weight.png'),width=2800,height=1500,res=220)
  par(mfrow=c(1,2),mar=c(6,5,4,1)); heat('frequency','Selection frequency',hcl.colors(50,'YlGnBu',rev=TRUE),c(0,1),function(v)sprintf('%.2f',v))
  val<-if(signed)'mean_coefficient' else 'mean_norm'; b<-max(abs(s[[val]]),1e-10)
  heat(val,if(signed)'Mean signed coefficient' else 'Mean group norm',if(signed)hcl.colors(51,'Blue-Red 3') else hcl.colors(50,'YlGnBu',rev=TRUE),if(signed)c(-b,b) else c(0,b),function(v)sprintf('%.2f',v)); dev.off()
  dates<-sort(unique(h$refit_date)); sets<-lapply(dates,function(d) h[refit_date==d&selected==TRUE,paste(source,target,sep='->')]); jac<-rep(NA_real_,length(dates))
  if(length(dates)>1L) for(i in 2:length(dates)) {a<-sets[[i-1]]; b<-sets[[i]]; jac[i]<-if(length(union(a,b))) length(intersect(a,b))/length(union(a,b)) else 1}
  evo<-data.table(refit_date=dates,edges=lengths(sets),jaccard=jac); fwrite(evo,file.path(out_dir,'network_evolution.csv'))
  png(file.path(out_dir,'04_network_evolution.png'),width=2200,height=1500,res=220)
  par(mfrow=c(2,1),mar=c(4,5,3,1)); plot(dates,evo$edges,type='b',ylim=c(0,90),col=positive,pch=19,xlab='',ylab='Selected edges',main=paste(model,'network evolution')); plot(dates,jac,type='b',ylim=c(0,1),col='#476b94',pch=19,xlab='Refit date',ylab='Jaccard similarity'); dev.off()
  deg <- data.table(ticker=assets,incoming=as.integer(table(factor(core$target,levels=assets))),outgoing=as.integer(table(factor(core$source,levels=assets))))
  fwrite(deg,file.path(out_dir,'node_degrees.csv'))
  png(file.path(out_dir,'05_persistent_node_degrees.png'),width=2200,height=1200,res=220)
  par(mar=c(5,5,4,1)); barplot(rbind(deg$incoming,deg$outgoing),beside=TRUE,names.arg=assets,col=c('#476b94',positive),ylim=c(0,10),ylab='Persistent cross-asset edges',main=paste(model,'persistent node connectivity')); legend('topright',c('Incoming','Outgoing'),fill=c('#476b94',positive),bty='n'); dev.off()
  print(top); print(evo); print(deg); invisible(list(summary=s,evolution=evo,degrees=deg))
}
network_M6 <- network_analysis()
