# CSE 5830: reusable Gamma DBN functions (two-stage penalized estimator)
# Convention B[i,j,l] = coefficient of source j, lag l, for target i.
# X columns are source-major: source 1 lags 1:L, source 2 lags 1:L, ...

companion_radius <- function(B) {
  p <- dim(B)[1]; L <- dim(B)[3]
  C <- matrix(0, p*L, p*L)
  C[seq_len(p), ] <- do.call(cbind, lapply(seq_len(L), function(l) B[,,l]))
  if (L > 1L) C[(p+1L):(p*L), seq_len(p*(L-1L))] <- diag(p*(L-1L))
  if (!all(is.finite(C))) return(Inf)
  max(Mod(eigen(C, only.values=TRUE)$values))
}

estimate_shape <- function(y, mu) {
  if (any(!is.finite(mu) | mu <= 0) || any(!is.finite(y) | y <= 0)) return(NA_real_)
  log_r <- log(y) - log(mu)
  # expm1(x)-x is accurate near zero
  rhs <- mean(expm1(log_r) - log_r)
  if (!is.finite(rhs) || rhs <= 0) return(NA_real_)
  score <- function(logk) {k <- exp(logk); logk - digamma(k) - rhs}
  bounds <- log(c(1e-8, 1e8))
  if (score(bounds[1]) < 0 || score(bounds[2]) > 0) return(NA_real_)
  exp(uniroot(score, bounds, tol=1e-10)$root)
}

lag_design <- function(Y, L) {
  Y <- as.matrix(Y); p <- ncol(Y); n <- nrow(Y)
  if (n <= L || L < 1L) stop('Invalid lag order')
  if (any(!is.na(Y) & (!is.finite(Y) | Y <= 0))) stop('Y must be positive or NA')
  Z <- log(Y); X <- matrix(NA_real_, n, p*L)
  for (j in seq_len(p)) for (l in seq_len(L)) {
    X[(l+1L):n, (j-1L)*L+l] <- Z[seq_len(n-l), j]
  }
  list(X=X, Y=Y, group=rep(seq_len(p), each=L),
       ok=complete.cases(X,Y), p=p, L=L)
}

# Convert intercept/coefficients from column-standardized X to raw log-RV.
unscale_path <- function(C, center, scale) {
  b <- sweep(C[-1,,drop=FALSE], 1, scale, '/')
  rbind(C[1,] - as.vector(crossprod(center,b)), b)
}

coef_to_model <- function(C, k, L, lambda=NULL) {
  p <- ncol(C); stopifnot(nrow(C)==1L+p*L)
  B <- array(0, c(p,p,L))
  for (j in seq_len(p)) for (l in seq_len(L)) B[,j,l] <- C[1L+(j-1L)*L+l,]
  list(alpha=as.numeric(C[1,]), B=B, k=k, phi=1/k, L=L, p=p,
       lambda=lambda, rho=companion_radius(B))
}

edge_norms <- function(B) {
  p <- dim(B)[1]; N <- matrix(0,p,p)
  for (l in seq_len(dim(B)[3])) N <- N+B[,,l]^2
  sqrt(N)
}

adjacency <- function(B, tol=1e-8) {
  A <- edge_norms(B)>tol; diag(A) <- FALSE; A
}

# All target-specific paths use identical training rows; common relative
# lambda index, with a target-specific maximum. No random CV or test tuning.
fit_gamma_path <- function(d, train_rows, nlambda=30L, min_ratio=1e-3) {
  if (!all(d$ok[train_rows])) stop('Invalid training rows')
  X <- d$X[train_rows,,drop=FALSE]; Y <- d$Y[train_rows,,drop=FALSE]
  center <- colMeans(X); scale <- apply(X,2,sd)
  if (any(!is.finite(scale) | scale <= 0)) stop('Constant predictor')
  Xs <- sweep(sweep(X,2,center,'-'),2,scale,'/')
  p <- d$p; L <- d$L
  paths <- vector('list',p)
  for (i in seq_len(p)) {
    w <- rep(1,p); w[i] <- 0
    f <- grpnet::grpnet(x=Xs,y=Y[,i],group=d$group,family='Gamma',
      alpha=1,penalty='LASSO',penalty.factor=w,nlambda=nlambda,
      lambda.min.ratio=min_ratio,standardized=FALSE,orthogonalized=FALSE,
      intercept=TRUE,thresh=1e-7,maxit=10000L)
    C <- as.matrix(coef(f)); stopifnot(nrow(C)==ncol(X)+1L,
      ncol(C)==nlambda,length(f$lambda)==nlambda)
    # Confirm package coefficient ordering and raw-scale transformation by
    # comparing linear predictors computed on both design matrices.
    eta <- sweep(Xs %*% C[-1,,drop=FALSE],2,C[1,],'+')
    raw <- unscale_path(C,center,scale)
    eta_raw <- sweep(X %*% raw[-1,,drop=FALSE],2,raw[1,],'+')
    stopifnot(isTRUE(all.equal(unname(eta),unname(eta_raw),tolerance=1e-8)))
    k <- vapply(seq_len(nlambda),function(s) estimate_shape(Y[,i],exp(eta[,s])),numeric(1))
    paths[[i]] <- list(C=raw,k=k,lambda=f$lambda, ratio=f$lambda/f$lambda[1])
  }
  ratios <- paths[[1]]$ratio
  stopifnot(all(vapply(paths,function(a) isTRUE(all.equal(a$ratio,ratios,tolerance=1e-7)),logical(1))))
  models <- lapply(seq_len(nlambda),function(s) {
    C <- vapply(paths,function(a) a$C[,s],numeric(1+p*L))
    k <- vapply(paths,function(a) a$k[s],numeric(1))
    lambda <- vapply(paths,function(a) a$lambda[s],numeric(1))
    coef_to_model(C,k,L,lambda)
  })
  list(models=models,ratio=ratios,center=center,scale=scale)
}

model_coef <- function(model) {
  p <- model$p; L <- model$L
  C <- matrix(0,p*L,p)
  for (j in seq_len(p)) for (l in seq_len(L)) C[(j-1L)*L+l,] <- model$B[,j,l]
  rbind(model$alpha,C)
}

one_step <- function(model, X) {
  C <- model_coef(model)
  exp(sweep(X %*% C[-1,,drop=FALSE],2,C[1,],'+'))
}

nll_matrix <- function(Y, mu, k) {
  n <- nrow(Y); p <- ncol(Y)
  if (any(!is.finite(k) | k<=0) || any(!is.finite(mu) | mu<=0)) return(matrix(Inf,n,p))
  matrix(-dgamma(as.vector(Y),shape=rep(k,each=n),
                 scale=as.vector(sweep(mu,2,k,'/')),log=TRUE),n,p)
}

select_gamma_dbn <- function(Y, train_end, val_end, orders=c(1L,3L,5L,10L), nlambda=30L) {
  # Fair lag-order comparison: same training/validation targets for all L.
  dmax <- lag_design(Y,max(orders)); idx <- seq_len(nrow(Y))
  tr <- which(dmax$ok & idx<=train_end)
  va <- which(dmax$ok & idx>train_end & idx<=val_end)
  if (!length(va) || length(tr)<=ncol(Y)*max(orders)+1L) stop('Insufficient complete common training/validation rows')
  out <- list(); rows <- list(); best <- NULL; best_score <- Inf
  for (L in orders) {
    d <- lag_design(Y,L); path <- fit_gamma_path(d,tr,nlambda)
    for (s in seq_along(path$models)) {
      m <- path$models[[s]]
      score <- mean(nll_matrix(d$Y[va,,drop=FALSE],one_step(m,d$X[va,,drop=FALSE]),m$k))
      if (!is.finite(score)) score <- Inf
      stable <- is.finite(m$rho) && m$rho < 1
      rows[[length(rows)+1L]] <- data.frame(L=L,index=s,ratio=path$ratio[s],rho=m$rho,
        edges=sum(adjacency(m$B)),val_nlpd=score,stable=stable)
      if (stable && score<best_score) {
        best_score <- score; best <- m; best$ratio <- path$ratio[s]; best$index <- s
      }
    }
    out[[as.character(L)]] <- path
  }
  if (is.null(best)) stop('No stable finite validation candidate; inspect model paths')
  list(model=best, candidates=do.call(rbind,rows), paths=out, train_rows=tr,val_rows=va)
}

make_true_dbn <- function(p=10L,L=5L,density=.2) {
  stopifnot(p>=2,L>=1,density>0,density<=1)
  B <- array(0,c(p,p,L)); A <- matrix(FALSE,p,p)
  possible <- which(row(A)!=col(A)); chosen <- sample(possible,round(density*length(possible)))
  A[chosen] <- TRUE
  # Positive decaying own/cross-lag effects: sufficient contraction bound,
  # also avoids infinite original-scale positive moments in the true DGP.
  w <- exp(-.45*(seq_len(L)-1)); w <- w/sum(w)
  for (i in seq_len(p)) {
    B[i,i,] <- runif(1,.45,.65)*w
    for (j in which(A[i,])) {
      v <- w*runif(L,.75,1.25); v <- v/sum(v)
      B[i,j,] <- runif(1,.07,.16)*v
    }
  }
  for (i in seq_len(p)) {
    total <- sum(B[i,,]); if(total>.88) B[i,,] <- B[i,,]*(.88/total)
  }
  k <- runif(p,3,8); zmean <- seq(log(.4),log(4),length.out=p)
  S <- apply(B,c(1,2),sum)
  alpha <- as.numeric((diag(p)-S)%*%zmean)-(digamma(k)-log(k))
  m <- list(alpha=alpha,B=B,k=k,phi=1/k,L=L,p=p,rho=companion_radius(B),zmean=zmean)
  stopifnot(m$rho<1,identical(adjacency(B),A)); m
}

simulate_gamma_dbn <- function(model,n=1000L,burn=500L) {
  p <- model$p; L <- model$L; stopifnot(model$rho<1)
  Z <- matrix(NA_real_,n+burn+L,p)
  Z[seq_len(L),] <- matrix(rep(model$zmean,each=L),L,p)
  for (t in (L+1L):nrow(Z)) {
    eta <- model$alpha
    for (l in seq_len(L)) eta <- eta+as.numeric(model$B[,,l]%*%Z[t-l,])
    Z[t,] <- eta+log(rgamma(p,shape=model$k,rate=model$k))
  }
  Y <- exp(Z[(L+burn+1L):nrow(Z),,drop=FALSE]); stopifnot(all(is.finite(Y)&Y>0)); Y
}

# History matrix is ordered oldest to newest; paths are S x p x H.
forward_gamma <- function(model, history, H=5L, S=1000L) {
  p <- model$p; L <- model$L
  history <- as.matrix(history); stopifnot(ncol(history)==p,nrow(history)>=L,
     all(is.finite(tail(history,L)) & tail(history,L)>0))
  Z <- array(NA_real_,c(S,p,L+H))
  for (l in seq_len(L)) Z[,,l] <- matrix(rep(log(history[nrow(history)-L+l,]),each=S),S,p)
  for (h in seq_len(H)) {
    eta <- matrix(rep(model$alpha,each=S),S,p)
    for (l in seq_len(L)) eta <- eta+matrix(Z[,,L+h-l],S,p)%*%t(model$B[,,l])
    u <- matrix(log(rgamma(S*p,shape=rep(model$k,each=S),rate=rep(model$k,each=S))),S,p)
    Z[,,L+h] <- eta+u
  }
  exp(Z[,,L+seq_len(H),drop=FALSE])
}

# Exact horizon-h conditional original-scale mean existence: log-Gamma
# innovation weights a must satisfy k+a>0 for every future innovation.
mean_exists <- function(model,H=5L) {
  p <- model$p; L <- model$L; P <- vector('list',H); P[[1]] <- diag(p)
  if (H>1) for (h in 2:H) {
    P[[h]] <- matrix(0,p,p)
    for (l in seq_len(min(L,h-1L))) P[[h]] <- P[[h]]+model$B[,,l]%*%P[[h-l]]
  }
  sapply(seq_len(H),function(h) {
    Reduce('&',lapply(P[seq_len(h)],function(A) apply(sweep(A,2,model$k,'+')>0,1,all)))
  })
}

graph_metrics <- function(estimate,truth) {
  a <- adjacency(estimate$B); b <- adjacency(truth$B); off <- row(a)!=col(a)
  tp <- sum(a & b & off); fp <- sum(a & !b & off); fn <- sum(!a & b & off)
  precision <- if(tp+fp>0) tp/(tp+fp) else NA_real_
  recall <- if(tp+fn>0) tp/(tp+fn) else NA_real_
  f1 <- if(2*tp+fp+fn>0) 2*tp/(2*tp+fp+fn) else NA_real_
  # Directed edge Hamming distance: reversal counts as deletion+insertion.
  L <- max(estimate$L,truth$L); p <- estimate$p
  A <- B <- array(0,c(p,p,L)); A[,,seq_len(estimate$L)] <- estimate$B; B[,,seq_len(truth$L)] <- truth$B
  c(tp=tp,fp=fp,fn=fn,precision=precision,recall=recall,F1=f1,SHD=fp+fn,
    coefficient_RMSE=sqrt(mean((A-B)^2)),phi_RMSE=sqrt(mean((estimate$phi-truth$phi)^2)))
}
