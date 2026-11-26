# CSE 5830 | 02: training-only exploratory data analysis
# Run from project root after 01_data_preprocessing_v2.R.
# Profile C is provisional; Profile B is retained for sensitivity analysis.
# Dependencies: arrow, data.table. Graphics use base R.
library(arrow)
library(data.table)

assets <- c("AAPL","AMZN","GLD","JPM","MSFT","NVDA","SPY","TLT","WMT","XOM")
p <- length(assets)
primary <- "C_sensitivity"
processed <- "data/processed"
eda_dir <- "results/eda"
fig_dir <- "figures/eda"
for (d in c(eda_dir, fig_dir)) dir.create(d, recursive=TRUE, showWarnings=FALSE)
read_panel <- function(profile) {
  path <- file.path(processed, paste0("rv_v2_",profile,".parquet"))
  if (!file.exists(path)) stop("Missing input: ",path)
  z <- as.data.table(read_parquet(path))
  stopifnot(all(c("date",assets,"early_close","known_outage") %in% names(z)))
  z[, date := as.Date(date)]
  setorder(z,date)
  stopifnot(nrow(z)==1182L, !anyNA(z$date), !anyDuplicated(z$date),
            all(vapply(z[,..assets], function(x) all(is.na(x) | (is.finite(x) & x>0)), logical(1))))
  n <- nrow(z)
  z[, split := rep(c("train","validation","test"),
                  c(floor(.6*n),floor(.8*n)-floor(.6*n),n-floor(.8*n)))]
  stopifnot(all(is.na(as.matrix(z[known_outage==TRUE,..assets]))))
  z
}
panel <- read_panel(primary)
panel_b <- read_panel("B_balanced")
stopifnot(identical(panel$date,panel_b$date))
train <- panel[split=="train"]
train_b <- panel_b[split=="train"]
Y <- as.matrix(train[,..assets])
Z <- log(Y)
stopifnot(nrow(Y)==709L, ncol(Y)==p)
# Keep the full scheduled-session index; never compress gaps before lagging.
# This file is a candidate modeling input, not an imputed or rescaled panel.
write_parquet(as.data.frame(panel),file.path(processed,"rv_model_panel_C.parquet"))
split_dates <- panel[,.(start=min(date),end=max(date),sessions=.N),by=split]
fwrite(split_dates,file.path(eda_dir,"split_dates.csv"))

# Explicit numeric medians keep grouped data.table output types consistent.
# 1. Audit training-period data quality. B and C use exactly the same RV
# construction on accepted overlapping dates. C differs only in acceptance.
q <- as.data.table(read_parquet(file.path(processed,"rv_v2_diagnostics.parquet")))
q[, date := as.Date(date)]
q <- q[date %in% train$date & profile %in% c("B_balanced","C_sensitivity")]
stopifnot(!anyDuplicated(q[,.(date,ticker,profile)]))
qa <- q[profile==primary & accepted==TRUE]
quality_train <- qa[,.(accepted_days=.N,
  late_start=sum(first_grid>5L),
  close_age_gt10=sum(last_age>10L),
  max_age_gt15=sum(max_age>15L),
  max_age_gt20=sum(max_age>20L),
  fresh10_below95=sum(fresh10<.95),
  median_fresh10=as.numeric(median(fresh10)),
  median_max_age=as.numeric(median(max_age)),
  q95_max_age=as.numeric(quantile(max_age,.95)),
  median_repeated=as.numeric(median(repeated)),
  early_close_days=sum(session_minutes==210L)),by=ticker]
quality_train[, missing_days := nrow(train)-accepted_days]
setorder(quality_train,ticker)
fwrite(quality_train,file.path(eda_dir,"quality_train_C.csv"))
extra <- merge(q[profile==primary & accepted==TRUE],
               q[profile=="B_balanced",.(date,ticker,accepted_B=accepted,rv_B=rv)],
               by=c("date","ticker"),all.x=TRUE)
stopifnot(!anyNA(extra$accepted_B))
common <- extra[accepted_B==TRUE]
if(nrow(common)) stopifnot(isTRUE(all.equal(common$rv,common$rv_B,tolerance=1e-10)))
extra_train <- extra[,.(C_days=.N,B_days=sum(accepted_B),
  C_only=sum(!accepted_B),
  median_rv_common=if(any(accepted_B)) as.numeric(median(rv[accepted_B])) else NA_real_,
  median_rv_C_only=if(any(!accepted_B)) as.numeric(median(rv[!accepted_B])) else NA_real_,
  median_max_age_C_only=if(any(!accepted_B)) as.numeric(median(max_age[!accepted_B])) else NA_real_,
  late_start_C_only=sum(!accepted_B & first_grid>5L)),by=ticker]
setorder(extra_train,ticker)
fwrite(extra_train,file.path(eda_dir,"profile_comparison_train.csv"))

# 2. Descriptive statistics (RV in percentage-squared units, not volatility).
# Skewness and excess kurtosis use population central-moment conventions.
moments <- function(x) {
  x <- x[is.finite(x)]
  m <- mean(x); m2 <- mean((x-m)^2)
  c(skewness=if(m2>0) mean((x-m)^3)/m2^(3/2) else NA_real_,
    excess_kurtosis=if(m2>0) mean((x-m)^4)/m2^2-3 else NA_real_)
}
summary_train <- rbindlist(lapply(assets,function(a) {
  x <- Y[,a]; obs <- x[is.finite(x)]; mm <- moments(obs); lm <- moments(log(obs))
  data.table(ticker=a,observed=length(obs),missing=sum(is.na(x)),
    mean=mean(obs),sd=sd(obs),min=min(obs),q05=unname(quantile(obs,.05)),
    median=as.numeric(median(obs)),q95=unname(quantile(obs,.95)),max=max(obs),
    skewness=unname(mm[1L]),excess_kurtosis=unname(mm[2L]),
    log_skewness=unname(lm[1L]),log_excess_kurtosis=unname(lm[2L]))
}))
fwrite(summary_train,file.path(eda_dir,"summary_train.csv"))

# 3. Lagged associations with actual calendar-index separation. Pairwise
# complete correlations, not an ACF computed after dropping missing dates.
# Positive lag h: source[t-h] versus target[t].
lag_cor <- function(source,target,h) {
  n <- length(source)
  stopifnot(n==length(target),h>=0L,h<n)
  x <- source[seq_len(n-h)]; y <- target[seq.int(h+1L,n)]
  ok <- is.finite(x)&is.finite(y)
  r <- if(sum(ok)>=3L && sd(x[ok])>0 && sd(y[ok])>0) cor(x[ok],y[ok]) else NA_real_
  c(r=r,n_pairs=sum(ok))
}
stopifnot(isTRUE(all.equal(unname(lag_cor(c(1,2,3,4),c(NA,1,2,3),1L)),c(1,3))))
acf_train <- rbindlist(lapply(assets,function(a) {
  rbindlist(lapply(0:30,function(h) {
    x <- lag_cor(Y[,a],Y[,a],h); z <- lag_cor(Z[,a],Z[,a],h)
    data.table(ticker=a,lag=h,rv_cor=unname(x[1]),log_rv_cor=unname(z[1]),n_pairs=as.integer(x[2]))
  }))
}))
fwrite(acf_train,file.path(eda_dir,"lag_autocorrelations_train.csv"))

cor_rv <- cor(Y,use="pairwise.complete.obs")
cor_log <- cor(Z,use="pairwise.complete.obs")
pair_n <- crossprod(1L*is.finite(Y))
dimnames(pair_n) <- list(assets,assets)
write_matrix <- function(m,name) {
  fwrite(data.table(ticker=rownames(m),as.data.frame(m),check.names=FALSE),file.path(eda_dir,name))
}
write_matrix(cor_rv,"correlation_rv_train.csv")
write_matrix(cor_log,"correlation_log_rv_train.csv")
write_matrix(pair_n,"correlation_pair_counts_train.csv")
lead_lag <- rbindlist(lapply(assets,function(target) {
  rbindlist(lapply(setdiff(assets,target),function(src) {
    rbindlist(lapply(1:10,function(h) {
      z <- lag_cor(Z[,src],Z[,target],h)
      data.table(source=src,target=target,lag=h,correlation=unname(z[1]),n_pairs=as.integer(z[2]))
    }))
  }))
}))
fwrite(lead_lag,file.path(eda_dir,"cross_lag_correlations_train.csv"))
# These are marginal associations only, not conditional edges or causal tests.

# 4. PACF on the longest uninterrupted block per asset (no gap compression).
# Block lengths and start/end dates are reported because periods can differ.
longest_block <- function(x) {
  runs <- rle(is.finite(x)); ends <- cumsum(runs$lengths)
  ids <- which(runs$values)
  if(!length(ids)) return(integer())
  j <- ids[which.max(runs$lengths[ids])]
  seq.int(ends[j]-runs$lengths[j]+1L,ends[j])
}
pacf_blocks <- rbindlist(lapply(assets,function(a) {
  idx <- longest_block(Z[,a])
  data.table(ticker=a,block_n=length(idx),start=if(length(idx)) train$date[min(idx)] else as.Date(NA_character_),
             end=if(length(idx)) train$date[max(idx)] else as.Date(NA_character_))
}))
fwrite(pacf_blocks,file.path(eda_dir,"pacf_blocks_train.csv"))

# 5. Figures. All plots use training data only.
plot_png <- function(name,expr,w=1800,h=1100) {
  png(file.path(fig_dir,name),width=w,height=h,res=150)
  on.exit(dev.off(),add=TRUE)
  force(expr)
  invisible(NULL)
}
plot_png("01_realized_variance.png",{
  par(mfrow=c(5,2),mar=c(2.7,3.2,2,0.7),oma=c(1,0,2,0))
  for(a in assets) plot(train$date,Y[,a],type="l",col="#245d80",main=a,xlab="",ylab="RV",cex.axis=.8)
  mtext("Training-period daily realized variance (percentage squared)",outer=TRUE,line=.5,cex=1.1)
})
plot_png("02_log_realized_variance.png",{
  par(mfrow=c(5,2),mar=c(2.7,3.2,2,0.7),oma=c(1,0,2,0))
  for(a in assets) plot(train$date,Z[,a],type="l",col="#245d80",main=a,xlab="",ylab="log RV",cex.axis=.8)
  mtext("Training-period log realized variance",outer=TRUE,line=.5,cex=1.1)
})
plot_png("03_marginal_distributions.png",{
  par(mfrow=c(5,4),mar=c(2.6,2.5,1.8,.5),oma=c(1,0,2,0))
  for(a in assets) {
    hist(Y[,a],breaks="FD",main=paste(a,"RV"),xlab="",ylab="",col="#a9c5d4",border="white",cex.axis=.75)
    hist(Z[,a],breaks="FD",main=paste(a,"log RV"),xlab="",ylab="",col="#a8cfc1",border="white",cex.axis=.75)
  }
  mtext("Marginal distributions (not conditional model diagnostics)",outer=TRUE,line=.5,cex=1.1)
},w=2200,h=1500)
plot_png("04_autocorrelations.png",{
  par(mfrow=c(5,2),mar=c(2.5,3,2,.7),oma=c(1,0,2,0))
  for(a in assets) {
    d <- acf_train[ticker==a]
    plot(d$lag,d$log_rv_cor,type="h",ylim=c(-1,1),col="#245d80",main=a,xlab="",ylab="Correlation",cex.axis=.8)
    abline(h=0,col="grey70"); points(d$lag,d$rv_cor,pch=16,cex=.55,col="#b87a31")
    if(a==assets[1L]) legend("topright",c("log RV","RV"),col=c("#245d80","#b87a31"),lty=c(1,NA),pch=c(NA,16),bty="n",cex=.75)
  }
  mtext("Pairwise lag correlations on scheduled trading-day index",outer=TRUE,line=.5,cex=1.1)
})
plot_png("05_pacf_contiguous_blocks.png",{
  par(mfrow=c(5,2),mar=c(2.6,3,2,.7),oma=c(1,0,2,0))
  for(a in assets) {
    idx <- longest_block(Z[,a])
    if(length(idx)>=25L) pacf(Z[idx,a],lag.max=min(22L,floor(length(idx)/4)),main=paste(a,"n =",length(idx)),ci=0,cex.axis=.8)
    else {plot.new();title(main=paste(a,"block too short"))}
  }
  mtext("Log-RV PACF: longest contiguous training block per asset",outer=TRUE,line=.5,cex=1.1)
})
plot_png("06_contemporaneous_correlations.png",{
  par(mfrow=c(1,2),mar=c(5,5,3,1))
  pal <- colorRampPalette(c("#34699a","white","#b54b42"))(101)
  draw_cor <- function(m,ttl) {
    image(seq_len(p),seq_len(p),m[,p:1,drop=FALSE],zlim=c(-1,1),col=pal,axes=FALSE,xlab="",ylab="",main=ttl)
    axis(1,at=seq_len(p),labels=assets,las=2,cex.axis=.85)
    axis(2,at=seq_len(p),labels=rev(assets),las=2,cex.axis=.85)
    for(i in seq_len(p)) for(j in seq_len(p)) text(i,p+1-j,sprintf("%.2f",m[i,j]),cex=.72,col=if(abs(m[i,j])>.7) "white" else "black")
    box()
  }
  draw_cor(cor_rv,"RV correlations"); draw_cor(cor_log,"Log-RV correlations")
},w=1800,h=950)
plot_png("07_missingness.png",{
  par(mar=c(4,5,3,1))
  image(seq_len(nrow(Y)),seq_len(p),1L*is.na(Y[,p:1,drop=FALSE]),zlim=c(0,1),col=c("#e5eee9","#b54b42"),axes=FALSE,xlab="Trading-session index",ylab="",main="Missing daily RV (red): training only")
  axis(1);axis(2,at=seq_len(p),labels=rev(assets),las=2);box()
},w=1800,h=650)

# 6. Console output for the next discussion.
cat("\nChronological split dates:\n"); print(split_dates)
cat("\nTraining-period quality, Profile C:\n"); print(quality_train)
cat("\nProfile C versus B, training only:\n"); print(extra_train)
cat("\nTraining RV summary:\n"); print(summary_train)
cat("\nLog-RV correlations (training):\n"); print(round(cor_log,2))
cat("\nAutocorrelations at key trading-day lags:\n")
print(dcast(acf_train[lag %in% c(1L,3L,5L,10L,22L)],ticker~lag,value.var="log_rv_cor"))
cat("\nPACF contiguous-block lengths:\n"); print(pacf_blocks)
cat("\nDone. Tables:",eda_dir," | Figures:",fig_dir,"\n")
