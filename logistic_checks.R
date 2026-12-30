# Further results for the logistic model at three doses. Run after
# logistic_moments.R. The first function adds lambda L to Firth's penalized
# log-likelihood for Table 2.
logistic_extra <- function() {
  base <- read.csv("results/logistic_moments.csv")
  base <- base[!base$augment & base$a %in% .5,]
  d <- do.call(rbind,lapply(c(2,1.5),function(power)
    do.call(rbind,lapply(seq_len(nrow(base)),function(j) {
      z <- logistic_enumerate(base$n[j],base$eps[j],.5,TRUE,power=power)
      cbind(z,power=power,lambda=z$n^(-power))
    }))))
  write.csv(d,"results/logistic_augmented.csv",row.names=FALSE)
  invisible(d)
}
# Last two columns of Table 2, with zero as the only starting value.
zero_moments <- function() {
  base <- read.csv("results/logistic_moments.csv")
  base <- base[!base$augment & base$a %in% .5,]
  one <- function(j,added) {
    n <- base$n[j]
    eps <- base$eps[j]
    k <- n/3
    lambda <- if (added) n^(-2) else 0
    Y <- unname(as.matrix(expand.grid(rep(list(0:k),3))))
    p <- plogis(log(9)*c(0,eps,1))
    mass <- dbinom(Y[,1],k,p[1])*dbinom(Y[,2],k,p[2])*dbinom(Y[,3],k,p[3])
    fit <- logistic_start(matrix(0,nrow(Y),2),Y,k,eps,.5,k*lambda,maxit=5000)
    stopifnot(abs(sum(mass)-1)<1e-12,all(is.finite(fit$q)))
    err <- fit$coef[,2]-log(9)
    data.frame(n=n,eps=eps,lambda=lambda,mean_error=sum(mass*err),
               rmse=sqrt(sum(mass*err^2)))
  }
  z <- do.call(rbind,lapply(c(FALSE,TRUE),function(added)
    do.call(rbind,lapply(seq_len(nrow(base)),one,added=added))))
  write.csv(z,"results/logistic_zero.csv",row.names=FALSE)
  invisible(z)
}
start_comparison <- function() {
  x <- logistic_enumerate(48,.01,.5,save_fits=TRUE)
  y <- as.matrix(x[1:3])
  a <- logistic_start(matrix(0,nrow(y),2),y,16,.01,.5,0)
  stopifnot(all(is.finite(a$q)))
  x$zero_slope <- a$coef[,2]
  x$zero_value <- a$q
  x$changed <- abs(x$slope-x$zero_slope)>1e-5
  x$sq <- x$mass*(x$slope-log(9))^2
  errors <- data.frame(changed=sum(x$changed),mass=sum(x$mass[x$changed]),
    share=sum(x$sq[x$changed])/sum(x$sq),bias=sum(x$mass*(x$zero_slope-log(9))),
    rmse=sqrt(sum(x$mass*(x$zero_slope-log(9))^2)))
  stopifnot(errors$changed==100,round(errors$rmse,3)==.847,round(errors$share,4)==.9812)
  write.csv(x,"results/logistic_starts.csv",row.names=FALSE)
  write.csv(errors,"results/start_comparison.csv",row.names=FALSE)
  invisible(errors)
}

# Upper bounds on the restricted maximum. Grid maxima are computed in
# double precision. Bounds for interpolation are derived in Appendix S3.
# The conditional bound uses the samples with overlap, r>0 and s<16.
logistic_bound <- function() {
  x <- read.csv("results/logistic_starts.csv")
  u <- seq(-5,5,by=.1)
  t <- seq(-2,20,by=.1)
  grid <- expand.grid(u,t)
  X <- rbind(c(1,0),c(.99,.01),c(0,1))
  z <- as.matrix(grid) %*% t(X)
  w <- 16*dlogis(z)
  D <- .0001*w[,1]*w[,2]+w[,3]*(w[,1]+.9801*w[,2])
  base <- 16*(plogis(-z[,1],log.p=TRUE)+plogis(-z[,2],log.p=TRUE)+
              plogis(z[,3],log.p=TRUE))+.5*log(D)
  allowance <- 17*.1^2*sum(X^2)/32
  high <- 16*(plogis(-u,log.p=TRUE)+plogis(-u-1,log.p=TRUE))+
          .5*log(.0016+128*exp(-20))
  low <- c(7,8,10,11,12,13,14,15,15,16,16)
  out <- do.call(rbind,lapply(0:10,function(r)
    do.call(rbind,lapply(low[r+1]:16,function(s) {
      p <- (c(r,s)+.5)/17
      b <- diff(qlogis(p))/.01
      M <- 17*sum(p*log(p)+(1-p)*log1p(-p))+log(.16)
      U1 <- max(base+r*z[,1]+s*z[,2])+allowance
      U2 <- max(high+r*u+s*(u+1))+.01
      y <- c(r,s,16)
      ids <- which((x[,1]==r & x[,2]==s & x[,3]==16) |
                    (x[,1]==16-r & x[,2]==16-s & x[,3]==0))
      overlap <- r>0 && s<16
      stopifnot(length(ids)==2,all(x$changed[ids]),s-r>=6,
                all(x$overlap[ids]==overlap),
                M> -21.5,qlogis(p[1])+b>200,M-U1>.03936,M-U2>.82)
      signed <- ifelse(x[ids,3]==16,b,-b)
      data.frame(r=r,s=s,overlap=overlap,M=M,slope=b,gap1=M-U1,gap2=M-U2,
                 contribution=sum(x$mass[ids]*(abs(signed-log(9))-1e-6)^2))
    }))))
  mse <- c(all=sum(out$contribution),
           overlap=sum(out$contribution[out$overlap])/sum(x$mass[x$overlap]))
  stopifnot(nrow(out)==50,sum(out$overlap)==30,all(sqrt(mse)>c(6.109,6.052)))
  write.csv(out,"results/logistic_bound.csv",row.names=FALSE)
  invisible(sqrt(mse))
}
