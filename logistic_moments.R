# Binomial averaging in logistic regression at three doses, 0, eps and 1.
# In the evaluator k is either a common total or three dose totals. Use the three
# squared minors explicitly, retaining the log determinant in both modes.
logistic_dose_eval <- function(B,Y,k,eps,a,extra=0) {
  x <- c(0,eps,1)
  eta <- B[,1]+tcrossprod(B[,2],x)
  l1 <- plogis(eta,log.p=TRUE)
  l0 <- plogis(-eta,log.p=TRUE)
  w <- l1+l0
  if (length(k)==1L) {
    d <- w
    const <- 2*log(k)
  } else {
    stopifnot(length(k)==3L)
    k <- matrix(k,nrow(Y),3,byrow=TRUE)
    d <- w + log(k)
    const <- 0
  }
  # The j-th column represents the minor omitting row j.
  t <- cbind(d[,2]+d[,3]+2*log1p(-eps),d[,1]+d[,3],d[,1]+d[,2]+2*log(eps))
  mx <- pmax(t[,1],t[,2],t[,3])
  s <- exp(t-mx)
  den <- rowSums(s)
  z <- s/den
  ll <- rowSums((Y+extra)*l1+(k-Y+extra)*l0)
  q <- ll + a*(const+mx+log(den))
  p <- exp(l1)
  h <- cbind(z[,2]+z[,3],z[,1]+z[,3],z[,1]+z[,2])
  u <- 1-2*p
  score <- Y*exp(l0)-(k-Y)*p+(extra+a*h)*u
  # Negative Hessian. The final term is minus the weighted covariance
  # of the predictor scores of the three log minors.
  # Pairwise covariance avoids subtracting two order-one quantities when
  # a minor has almost all the mass and curvature is of order eps^2.
  H <- ((k+2*extra+2*a*h)*exp(w))%*%cbind(1,x,x^2)
  for (i in 1:2) for (j in (i+1):3) {
    db <- u[,i]-u[,j]
    dx <- u[,i]*x[i]-u[,j]*x[j]
    H <- H-a*z[,i]*z[,j]*cbind(db^2,db*dx,dx^2)
  }
  list(q=q,g=score%*%cbind(1,x),h=H)
}
logistic_start <- function(B,Y,k,eps,a,extra,maxit=90) {
  N <- nrow(Y)
  cur <- old <- B
  active <- seq_len(N)
  ans <- matrix(NA_real_,N,2)
  q <- rep(-Inf,N)
  for(it in seq_len(maxit)) {
    z <- logistic_dose_eval(cur[active,,drop=FALSE],Y[active,,drop=FALSE],k,eps,a,extra)
    accept <- z$q >= q[active]-2e-12
    if(any(!accept)) {
      r <- active[!accept]
      cur[r,] <- (cur[r,,drop=FALSE]+old[r,,drop=FALSE])/2
    }
    j <- active[accept]
    if(!length(j)) next
    q[j] <- z$q[accept]
    H <- z$h[accept,,drop=FALSE]
    g <- z$g[accept,,drop=FALSE]
    old[j,] <- cur[j,,drop=FALSE]
    det <- H[,1]*H[,3]-H[,2]^2
    pd <- det>0 & H[,1]>0
    D <- cbind((H[,3]*g[,1]-H[,2]*g[,2])/det,(H[,1]*g[,2]-H[,2]*g[,1])/det)
    if (any(!pd)) D[!pd,] <- g[!pd,,drop=FALSE]
    scale <- 1+abs(cur[j,2])
    done <- pd & abs(g[,1])<1e-8 & abs(g[,2])*scale<1e-8 &
      abs(D[,1])<1e-8 & abs(D[,2])/scale<1e-8
    if(any(done)) {
      r <- j[done]
      ans[r,] <- old[r,,drop=FALSE]
      active <- active[!active %in% r]
    }
    if (!length(active)) break
    cur[j,] <- old[j,,drop=FALSE]+D/pmax(1,abs(D[,1])/2,abs(D[,2])/(2+scale))
  }
  q[active] <- -Inf
  list(coef=ans,q=q)
}
logistic_enumerate <- function(n,eps,a,augment=FALSE,check=TRUE,save_fits=FALSE,power=2) {
  k <- n/3
  stopifnot(k==floor(k),eps>0,eps<1,a>=0,!augment || a>0)
  Y <- unname(as.matrix(expand.grid(rep(list(0:k),3))))
  x <- c(0,eps,1)
  extra <- if(a==0) k/n else if(augment) k/n^power else 0
  beta <- log(9)
  mass <- dbinom(Y[,1],k,.5)*dbinom(Y[,2],k,plogis(eps*beta))*dbinom(Y[,3],k,.9)
  stopifnot(abs(sum(mass)-1)<1e-12)
  # Here a=0 denotes the conjugate comparison, p=2.
  # Two moderate starts and the fit obtained by using just doses 0 and eps.
  eta <- qlogis((Y+a+extra)/(k+2*a+2*extra))
  pooled <- qlogis((Y[,1]+Y[,2]+a+2*extra)/(2*k+2*a+4*extra))
  init <- cbind(pooled,eta[,3]-pooled)
  N <- nrow(Y)
  best <- logistic_start(init,Y,k,eps,a,extra)
  # Starts that do not converge are discarded and counted, never used as fits.
  failed <- sum(!is.finite(best$q))
  found <- integer(N)
  alt <- cbind(eta[,1],(eta[,2]-eta[,1])/eps)
  # Try both directions for the logit at the upper dose when homogeneous.
  for(start in list(matrix(0,N,2),alt,
                    cbind(eta[,1],ifelse(Y[,3]==k,1,-1)/eps))) {
    j <- if(max(abs(start))==0) seq_len(N) else if(a==0) next else
      which(Y[,3]==0|Y[,3]==k|eps>=.05)
    cand <- logistic_start(start[j,,drop=FALSE],Y[j,,drop=FALSE],k,eps,a,extra)
    failed <- failed+sum(!is.finite(cand$q))
    multi <- is.finite(cand$q)&is.finite(best$q[j])&
      abs(cand$coef[,2]-best$coef[j,2])>1e-4*(1+abs(best$coef[j,2]))
    found[j[multi]] <- 1L
    use <- which(cand$q>best$q[j])
    best$q[j[use]] <- cand$q[use]
    best$coef[j[use],] <- cand$coef[use,,drop=FALSE]
  }
  stopifnot(all(is.finite(best$q)))
  # Complement symmetry and an independent direct search of samples
  # contributing most to the second moment and to the overlap second moment.
  err <- best$coef[,2]-beta
  lo <- pmin(ifelse(Y[,1]>0,1,4),ifelse(Y[,2]>0,2,4),ifelse(Y[,3]>0,3,4))
  hi <- pmax(ifelse(Y[,1]>0,1,0),ifelse(Y[,2]>0,2,0),ifelse(Y[,3]>0,3,0))
  overlap <- lo < rev(hi) & hi > rev(lo)
  stopifnot(max(abs(best$q-rev(best$q)))<1e-7,
            max(abs(best$coef[,2]+rev(best$coef[,2]))/(1+abs(best$coef[,2])))<1e-6)
  if (check && a>0) {
    loss <- mass*err^2
    ids <- unique(c(head(order(-loss),12),head(order(-loss*overlap),12)))
    for (i in ids) {
      objective <- function(b) {
        u <- b[1]+x*b[2]
        s <- plogis(u,log.p=TRUE); f <- plogis(-u,log.p=TRUE)
        w <- k*exp(s+f)
        sum((Y[i,]+extra)*s+(k-Y[i,]+extra)*f)+
          a*log(w[1]*w[2]*eps^2+w[1]*w[3]+w[2]*w[3]*(1-eps)^2)
      }
      val <- max(vapply(list(init[i,],alt[i,]),function(b) {
        sc <- c(1,1+abs(b[2]))
        optim(b/sc,function(z) objective(z*sc),method="Nelder-Mead",
              control=list(fnscale=-1,reltol=1e-13,maxit=1200))$value
      },0.0))
      stopifnot(val<=best$q[i]+1e-7,abs(objective(best$coef[i,])-best$q[i])<1e-8)
    }
  }
  if(save_fits) return(data.frame(Y,mass,overlap,intercept=best$coef[,1],
                                  slope=best$coef[,2],value=best$q,multi=found))
  if (a==0) {
    # Independent scalar solution of the conjugate score equations.
    # Counts less fitted values must be t times (eps-1,1,-eps).
    v <- c(eps-1,1,-eps)
    z <- sweep(Y+extra,2,v,"/")
    r <- sweep(Y-k-extra,2,v,"/")
    L <- pmin(z,r); U <- pmax(z,r)
    l <- pmax(L[,1],L[,2],L[,3]); u <- pmin(U[,1],U[,2],U[,3])
    for (i in 1:48) {
      b <- (l+u)/2
      p <- (Y+extra-tcrossprod(b,v))/(k+2*extra)
      stopifnot(min(p[,1:2])>0,max(p[,1:2])<1)
      slope <- (qlogis(p[,2])-qlogis(p[,1]))/eps
      value <- plogis(qlogis(p[,1])+slope)-p[,3]
      l <- ifelse(value>0,b,l); u <- ifelse(value<=0,b,u)
    }
    # Recover the slope from the two most widely separated doses unless
    # the third probability is too close to a boundary for logit inversion.
    ok <- p[,3]>1e-5 & p[,3]<1-1e-5
    slope[ok] <- qlogis(p[ok,3])-qlogis(p[ok,1])
    stopifnot(max(abs(best$coef[,2]-slope))<1e-7)
  }
  # At a distant solution the homogeneous third dose contributes
  # exponentially little. Compare with the two-dose saturated solution
  # in (intercept, eps*slope) coordinates.
  distant <- abs(best$coef[,2])>1e5
  if(a>0 && any(distant) && !augment) {
    b <- best$coef[distant,,drop=FALSE]
    stopifnot(all(Y[distant,3]==ifelse(b[,2]>0,k,0)),
              max(abs(b[,1]-eta[distant,1]))<1e-7,
              max(abs(eps*b[,2]-(eta[distant,2]-eta[distant,1])))<1e-7)
  }
  tail_set <- abs(best$coef[,2])>25
  var0 <- solve(crossprod(cbind(1,x)*sqrt(k*dlogis(x*beta))))[2,2]
  penalty <- if(a==0) "conjugate" else if(augment) "determinant plus pseudo-counts" else "determinant"
  data.frame(n,eps,penalty,a=if(a==0) NA_real_ else a,augment,se=sqrt(var0),mean_error=sum(mass*err),
    mae=sum(mass*abs(err)),rmse=sqrt(sum(mass*err^2)),overlap=sum(mass[overlap]),
    rmse_overlap=sqrt(sum((mass*err^2)[overlap])/sum(mass[overlap])),
    fraction_overlap=sum((mass*err^2)[overlap])/sum(mass*err^2),
    upper_success=sum((mass*err^2)[Y[,3]==k])/sum(mass*err^2),
    tail_prob=sum(mass[tail_set]),tail_bias=sum((mass*err)[tail_set]),
    tail_mse_share=sum((mass*err^2)[tail_set])/sum(mass*err^2),
    multi=sum(found),failed_starts=failed)
}
logistic_moments <- function() {
  a <- c(.25,.5,1,0)
  design <- rbind(data.frame(n=c(24,36,48,60),eps=exp(-c(24,36,48,60)/4)),
                  data.frame(n=48,eps=c(.5,.1,.05,.01,.001)))
  out <- do.call(rbind,lapply(seq_len(nrow(design)),function(j)
    do.call(rbind,lapply(a,function(aa) logistic_enumerate(design$n[j],design$eps[j],aa)))))
  out <- rbind(out,logistic_enumerate(48,exp(-12),.5,TRUE))
  out <- rbind(out,logistic_enumerate(48,.01,.5,TRUE))
  longer <- do.call(rbind,lapply(c(72,96), function(n)
    logistic_enumerate(n,exp(-n/4),.5)))
  write.csv(longer,"results/logistic_extension.csv",row.names=FALSE)
  illustration()
  write.csv(out,"results/logistic_moments.csv",row.names=FALSE)
  invisible(out)
}
illustration <- function() {
  Y <- matrix(c(4,12,16),1)
  x <- .01
  pr <- dbinom(4,16,.5)*dbinom(12,16,plogis(x*log(9)))*.9^16
  modes <- function(a) {
    z <- do.call(rbind,lapply(list(c(0,3),c(-1,200)),function(b) {
      fit <- logistic_start(matrix(b,1),Y,16,x,a,0)
      s <- logistic_dose_eval(fit$coef,Y,16,x,a)
      H <- s$h
      stopifnot(is.finite(fit$q),H[1]>0,H[1]*H[3]>H[2]^2,max(abs(s$g))<1e-7)
      data.frame(a=a,intercept=fit$coef[1],slope=fit$coef[2],value=fit$q,
                 prob=pr,mse_term=pr*(fit$coef[2]-log(9))^2)
    }))
    z$selected <- z$value==max(z$value)
    z
  }
  z <- rbind(modes(.5),modes(1))
  write.csv(z,"results/logistic_example.csv",row.names=FALSE)
  invisible(z)
}
