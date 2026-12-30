# Tables 1(a) and 1(b) and the unequal allocation in Section 5.2.
# Use the same objective, score, curvature and step control as in Table 2.
intro_tables <- function() {
  x <- c(0,.01,1)
  beta <- log(9)
  p <- plogis(beta*x)
  Y <- as.matrix(expand.grid(rep(list(0:16),3)))
  mass <- apply(sapply(1:3,function(j) dbinom(Y[,j],16,p[j])),1,prod)
  stopifnot(nrow(Y)==4913, abs(sum(mass)-1)<1e-12)
  se <- sqrt(solve(crossprod(cbind(1,x)*sqrt(16*dlogis(beta*x))))[2,2])
  m <- which(Y[,1]==4 & Y[,2]==12 & Y[,3]==16)
  weights <- c(.1,1/6,.5,1)
  out <- vector("list",length(weights))
  for (i in seq_along(weights)) {
    a <- weights[i]
    z <- logistic_start(matrix(0,nrow(Y),2),Y,16,.01,a,0)
    fit <- logistic_enumerate(48,.01,a,save_fits=TRUE)
    stopifnot(all(is.finite(z$q)),max(z$q-fit$value)<1e-8,
              max(abs(fit$mass-mass))<1e-13,all(Y==as.matrix(fit[1:3])))
    b0 <- z$coef[,2]-beta
    b <- fit$slope-beta
    mse <- sum(mass*b^2)
    ov <- fit$overlap
    out[[i]] <- data.frame(a,zero_bias=sum(mass*b0),zero_rmse=sqrt(sum(mass*b0^2)),
      several_bias=sum(mass*b),several_rmse=sqrt(mse),tail_prob=sum(mass[abs(fit$slope)>25]),
      mae=sum(mass*abs(b)),rmse_overlap=sqrt(sum((mass*b^2)[ov])/sum(mass[ov])),
      se=se,mse=mse,mse_fraction=mass[m]*b[m]^2/mse)
    if (a==.5) {
      B <- rbind(z$coef[m,],c(fit$intercept[m],fit$slope[m]))
      u <- B %*% rbind(1,x)
      ll <- drop(plogis(u,log.p=TRUE) %*% Y[m,] +
                 plogis(-u,log.p=TRUE) %*% (16-Y[m,]))
      # Recompute the determinant directly in intercept and slope coordinates.
      penalty <- apply(u,1,function(t) {
        X <- cbind(1,x)
        as.numeric(determinant(crossprod(X,16*dlogis(t)*X),
                               logarithm=TRUE)$modulus)/2
      })
      Q <- ll+penalty
      stopifnot(max(abs(Q-c(z$q[m],fit$value[m])))<1e-8,ov[m],all(Q[2]>Q[1]))
      fits <- data.frame(start=c("Zero","Several"),intercept=B[,1],slope=B[,2],
        p_zero=plogis(u[,1]),p_middle=plogis(u[,2]),p_one=plogis(u[,3]),
        failure_one=plogis(-u[,3]),loglik=ll,penalty=penalty,Q=Q,probability=mass[m])
    }
  }
  tab <- do.call(rbind,out)
  write.csv(fits,"results/intro_fits.csv",row.names=FALSE)
  write.csv(tab,"results/intro_errors.csv",row.names=FALSE)
  invisible(list(fits=fits,averages=tab))
}

allocation_check <- function() {
  k <- c(31,1,16)
  eps <- exp(-12)
  x <- c(0,eps,1)
  X <- cbind(1,x)
  Y <- unname(as.matrix(expand.grid(lapply(k,function(z) 0:z))))
  beta <- log(9)
  mass <- Reduce("*",lapply(1:3,function(j) dbinom(Y[,j],k[j],plogis(x[j]*beta))))
  stopifnot(nrow(Y)==1088L,abs(sum(mass)-1)<1e-12)
  eta <- qlogis(sweep(Y+.5,2,k+1,"/"))
  pool <- qlogis((Y[,1]+Y[,2]+.5)/(k[1]+k[2]+1))
  pooled <- cbind(pool,eta[,3]-pool)
  zero <- matrix(0,nrow(Y),2)
  best <- logistic_start(zero,Y,k,eps,.5,0)
  for (a in list(pooled,cbind(eta[,1],(eta[,2]-eta[,1])/eps),
                  cbind(eta[,1],ifelse(Y[,3]==k[3],1,-1)/eps))) {
    sol <- logistic_start(a,Y,k,eps,.5,0)
    j <- which(sol$q>best$q)
    best$coef[j,] <- sol$coef[j,,drop=FALSE]
    best$q[j] <- sol$q[j]
  }
  stopifnot(all(is.finite(best$q)),max(abs(best$q-rev(best$q)))<1e-7)
  # Cross-check all triples using direct maximization with the usual 2 x 2
  # information matrix, without the analytic derivatives or expansion by minors.
  for (i in seq_len(nrow(Y))) {
    f <- function(b) {
      t <- drop(X%*%b)
      ll <- sum(Y[i,]*plogis(t,log.p=TRUE)+(k-Y[i,])*plogis(-t,log.p=TRUE))
      M <- crossprod(X,k*dlogis(t)*X)
      ll+as.numeric(determinant(M,logarithm=TRUE)$modulus)/2
    }
    nm <- optim(pooled[i,],f,method="Nelder-Mead",
                control=list(fnscale=-1,reltol=1e-13,maxit=1200))
    stopifnot(abs(f(best$coef[i,])-best$q[i])<1e-8,
              nm$convergence==0,abs(nm$value-best$q[i])<1e-7)
  }
  err <- best$coef[,2]-beta
  z <- data.frame(y1=Y[,1],y2=Y[,2],y3=Y[,3],mass=mass,intercept=best$coef[,1],
                  slope=best$coef[,2],value=best$q)
  q <- data.frame(n1=k[1],n2=k[2],n3=k[3],eps=eps,bias=sum(mass*err),
                  rmse=sqrt(sum(mass*err^2)),max_abs_slope=max(abs(z$slope)))
  write.csv(z,"results/allocation_fits.csv",row.names=FALSE)
  write.csv(q,"results/allocation.csv",row.names=FALSE)
  invisible(q)
}
