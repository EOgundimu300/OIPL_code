# Independent check of the upper profile limit for empirical bias reduction
# with N=79, on the original scales.
# Nelder-Mead maximization needs no derivatives. The determinant correction
# offsets the rescaling of the neovascularization column in the factorization.
profile_check <- function(high_precision = requireNamespace("Rmpfr", quietly=TRUE)) {
  data <- read.table("Endometrial.dat", header=TRUE)
  X <- cbind(1,as.matrix(data[c("NV","PI","EH")]))
  s <- 2*data$HG-1
  loss <- function(b) {
    z <- drop(X %*% b)*s
    lp <- pnorm(z,log.p=TRUE)
    ld <- dnorm(z,log=TRUE)
    r <- exp(ld-lp)
    w <- exp(2*ld-lp-pnorm(-z,log.p=TRUE))
    scale <- 1/sqrt(sum(w[X[,2]==1]))
    Z <- X
    Z[,2] <- Z[,2]*scale
    M <- function(v) crossprod(Z,v*Z)
    tr <- sum(diag(solve(M(r*(z+r)),M(r^2),tol=0)))
    logdet <- 2*(sum(log(diag(chol(M(w)))))-log(scale))
    -sum(lp)+tr/2-logdet/length(s)
  }
  fit <- function(t=NULL) {
    b <- c(3,3,-.02,-1.4)
    if (!is.null(t)) b <- b[-2]
    full <- function(v) if (is.null(t)) v else append(v,t,1)
    r <- optim(b,function(v) loss(full(v)),method="Nelder-Mead",
               control=list(maxit=5000,reltol=1e-14,parscale=if(is.null(t))
                  c(1,1,.05,1) else c(1,.05,1)))
    stopifnot(r$convergence==0L)
    list(value=-r$value,b=full(r$par))
  }
  # Reevaluate the log criterion at the fitted coefficients at 410 bits.
  # Use Cramer's rule for diagonal elements of J^{-1}e (dimension four).
  mp_value <- function(b) {
    Xm <- Rmpfr::mpfr(X,410)
    z <- (Xm %*% Rmpfr::mpfr(b,410))[,1]*s
    p <- Rmpfr::pnorm(z)
    d <- Rmpfr::dnorm(z)
    r <- d/p
    M <- function(v) t(Xm) %*% (Xm*v)
    J <- M(r*(r+z))
    E <- M(r^2)
    I <- M(d^2/(p*Rmpfr::pnorm(-z)))
    num <- 0
    for (i in 1:4) {
      A <- J
      A[,i] <- E[,i]
      num <- num+det(A)
    }
    as.numeric(sum(log(p))-num/(2*det(J))+log(det(I))/length(s))
  }
  ref <- fit()
  cutoff <- qchisq(.95,1)
  diff2 <- function(t) 2*(ref$value-fit(t)$value)
  endpoint <- uniroot(function(x) diff2(x)-cutoff,c(10,20),tol=1e-10)$root
  cases <- list(ref,fit(12.35),fit(endpoint))
  values <- vapply(cases,function(z) z$value,numeric(1))
  if (high_precision) {
    mp <- vapply(cases,function(z) mp_value(z$b),numeric(1))
    stopifnot(max(abs(values-mp)) < 1e-9)
    message("High-precision profile evaluations agree.")
  }
  out <- data.frame(NV=vapply(cases,function(z) z$b[2],numeric(1)),
                    value=values,twice_drop=2*(values[1]-values),cutoff=cutoff)
  stopifnot(out$twice_drop[2]<cutoff, abs(out$twice_drop[3]-cutoff)<1e-7,
            abs(endpoint-18.06563319)<1e-5)
  write.csv(out,"results/profile_check.csv",row.names=FALSE)
}
