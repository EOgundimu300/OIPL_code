# Combined penalty, with or without lambda L, in the 16 simulation scenarios.
# Each row is one sample. Parameters are the two group intercepts followed
# by the common continuous slope. No probabilities or weights are truncated.
# For group intercepts the determinant is A0 A1 (V0+V1), where A is the
# total weight and V the weighted sum of squares about the group mean.
# Adding lambda L is the same as adding lambda successes and lambda failures
# per trial to the log-likelihood. I and J use the original responses.
group_parts <- function(B,Y,g,link,lambda=0) {
  x <- g$x
  X <- g$xp
  b <- B[,g$id]
  y <- Y[,g$ii,drop=FALSE]
  t <- b + tcrossprod(B[,3],x)
  z <- link_terms(t, link)
  if (link=="probit") {
    ddw <- 2*z$w*(z$w-1)-(t+2*z$a)*z$dw
    ddh <- 2*z$h*(z$h-1)+(2*z$b-t)*z$dh
    c2 <- -1
  } else {
    ddw <- z$a*z$b + 2*z$w*(z$w-z$b) - (2*z$a-z$c1)*z$dw
    ddh <- z$b
    c2 <- -z$b
  }
  deriv <- function(w,dw,ddw) {
    v <- w %*% X[,1:3]
    d <- dw %*% X[,1:4]
    h <- ddw %*% X
    A <- v[,1]
    mu <- v[,2]/A
    r <- d[,2]-mu*d[,1]
    u <- d[,3]-mu*d[,2]
    da <- d[,1]/A
    db <- d[,2]/A
    list(A=A,V=v[,3]-mu*v[,2],a=da,b=db,
         aa=h[,1]/A-da^2,ab=h[,2]/A-da*db,bb=h[,3]/A-db^2,
         r=u-mu*r,s=d[,4]-2*mu*d[,3]+mu^2*d[,2],
         rr=h[,3]-2*mu*h[,2]+mu^2*h[,1]-2*r*r/A,
         rs=h[,4]-2*mu*h[,3]+mu^2*h[,2]-2*r*u/A,
         ss=h[,5]-2*mu*h[,4]+mu^2*h[,3]-2*u*u/A,
         raw=v)
  }
  w <- exp(z$lw)
  l <- 2*z$c1-z$a+z$b
  i <- deriv(w,w*l,w*(l^2+2*c2+z$w+z$h))
  j <- deriv(y*z$w+(1-y)*z$h,y*z$dw+(1-y)*z$dh,y*ddw+(1-y)*ddh)
  s <- y+lambda
  f <- 1-y+lambda
  # curv is the negative Hessian of the log-likelihood plus lambda L.
  list(i=i,j=j,ll=rowSums(s*z$l1+f*z$l0),
       score=(s*z$a-f*z$b) %*% X[,1:2],
       curv=if (lambda==0) j$raw else (s*z$w+f*z$h) %*% X[,1:3])
}
ld_parts <- function(f,g) {
  v <- f$V+g$V
  d <- cbind(f$r,g$r,f$s+g$s)/v
  list(ll=log(f$A)+log(g$A)+log(v),
       g=cbind(f$a,g$a,f$b+g$b)+d,
       h=cbind(f$aa,0,g$aa,f$ab,g$ab,f$bb+g$bb)+
         cbind(f$rr,0,g$rr,f$rs,g$rs,f$ss+g$ss)/v-
         d[,c(1,1,2,1,2,3)]*d[,c(1,2,2,3,3,3)])
}
c_eval <- function(B,Y,grp,link,lambda=0) {
  f <- group_parts(B,Y,grp[[1]],link,lambda)
  g <- group_parts(B,Y,grp[[2]],link,lambda)
  a <- ld_parts(f$i,g$i)
  b <- ld_parts(f$j,g$j)
  u <- f$curv
  v <- g$curv
  h <- cbind(u[,1],0,v[,1],u[,2],v[,2],u[,3]+v[,3])
  list(q=f$ll+g$ll+a$ll-b$ll/2,
    g=cbind(f$score[,1],g$score[,1],f$score[,2]+g$score[,2])+a$g-b$g/2,
    h=h-a$h+b$h/2)
}
make_groups <- function(X) {
  lapply(1:2,function(i) {
    ii <- which(X[,3]==i-1)
    x <- X[ii,2]
    list(id=i,ii=ii,x=x,xp=outer(x,0:4,"^"))
  })
}
# Newton directions by elimination in the negative Hessian. In an indefinite
# region use an ascent direction. A rejected trial is backtracked along the
# very same direction. Only maxima meeting both terminal tests are retained.
c_newton <- function(B,Y,grp,link,tol=2e-8,objective=c_eval) {
  ids <- seq_len(nrow(B))
  q <- rep(-Inf,nrow(B))
  ans <- B*NA_real_
  cur <- B
  old <- B
  score <- rep(Inf,nrow(B))
  for (it in 1:85) {
    e <- suppressWarnings(objective(cur[ids,,drop=FALSE],Y[ids,,drop=FALSE],grp,link))
    step <- e$q >= q[ids]-1e-11 & is.finite(e$q) &
            is.finite(rowSums(e$h)) & is.finite(rowSums(e$g))
    if (any(!step)) {
      r <- ids[!step]
      cur[r,] <- (cur[r,,drop=FALSE]+old[r,,drop=FALSE])/2
    }
    fin <- integer()
    if (any(step)) {
      j <- ids[step]
      h <- e$h[step,,drop=FALSE]
      g <- e$g[step,,drop=FALSE]
      q[j] <- e$q[step]
      old[j,] <- cur[j,,drop=FALSE]
      r <- h[,2]/h[,1]; u <- h[,4]/h[,1]
      p <- h[,3]-h[,2]*r; v <- (h[,5]-h[,2]*u)/p
      d <- h[,6]-u*h[,4]-v^2*p
      pd <- is.finite(d) & h[,1]>0 & p>0 & d>0
      g2 <- g[,2]-r*g[,1]
      b3 <- (g[,3]-u*g[,1]-v*g2)/d
      b2 <- g2/p-v*b3
      D <- cbind(g[,1]/h[,1]-r*b2-u*b3,b2,b3)
      if (any(!pd)) D[!pd,] <- g[!pd,,drop=FALSE]
      m <- pmax(abs(D[,1]),abs(D[,2]),abs(D[,3]))
      err <- pmax(abs(g[,1]),abs(g[,2]),abs(g[,3]))
      ok <- pd & err < tol & m<1e-7
      if (any(ok)) {
        fin <- j[ok]
        ans[fin,] <- old[fin,,drop=FALSE]
        score[fin] <- err[ok]
      }
      cur[j,] <- old[j,,drop=FALSE] + D/pmax(1,m/1.5)
    }
    if (length(fin)) ids <- ids[!ids %in% fin]
    if (!length(ids)) break
  }
  q[!is.finite(score)] <- -Inf
  list(B=ans,q=q,score=score)
}
# Independent evaluation with the general-purpose implementation, in the
# original (intercept, continuous, binary) parametrization. L is the sum of
# the log-likelihoods for all successes and for all failures.
beta_from_groups <- function(B) cbind(B[,1],B[,3],B[,2]-B[,1])
core_combined <- function(y,sc,lambda=0) {
  model <- function(u) bp_model(sc$X,u,link=sc$link)
  data <- model(y)
  ones <- model(rep(1,sc$n))
  zeros <- model(rep(0,sc$n))
  function(beta) {
    e <- bp_eval(data,beta,"E")
    o <- bp_eval(data,beta,"O")
    if (!(e$ok && o$ok)) return(list(q=-Inf))
    z <- list(q=2*e$value-o$value,g=2*e$grad-o$grad,h=2*e$hess-o$hess)
    if (lambda>0) for (k in list(ones,zeros)) {
      u <- bp_eval(k,beta,"ML")
      if (!u$ok) return(list(q=-Inf))
      z <- list(q=z$q+lambda*u$value,g=z$g+lambda*u$grad,h=z$h+lambda*u$hess)
    }
    z
  }
}
check_combined <- function(B,Y,sc,grp,lambda=0) {
  z <- c_eval(B,Y,grp,sc$link,lambda)
  J <- rbind(c(1,0,0),c(0,0,1),c(-1,1,0))
  for(i in seq_len(nrow(B))) {
    a <- core_combined(Y[i,],sc,lambda)(drop(J%*%B[i,]))
    stopifnot(is.finite(a$q))
    h <- -crossprod(J,a$h%*%J)
    stopifnot(abs(z$q[i]-a$q)<1e-7,
              max(abs(z$g[i,]-drop(crossprod(J,a$g))))<1e-7,
              max(abs(z$h[i,]-h[upper.tri(h,diag=TRUE)]))<1e-6)
  }
}
c_batch <- function(Y,sc,grp,verify=FALSE,lambda=0) {
  N <- nrow(Y)
  b <- sc$beta0
  # Initial values are set independently of the responses.
  b1 <- c(b[1],b[1]+b[3],b[2])
  starts <- list(rep(0,3),b1,2*b1)
  if (sc$n==25 || (sc$n==50 && sc$setting=="S2"))
    starts <- c(starts,list(c(-2,0,0),c(0,2,0),c(0,0,2),
       c(-2,-2,0),c(2,2,0),c(0,-2,0),c(0,0,-2),c(-4,2,5),c(-6,3,6)))
  objective <- function(B,Y,grp,link) c_eval(B,Y,grp,link,lambda)
  val <- rep(-Inf,N); best <- matrix(NA_real_,N,3)
  maxgrad <- numeric(N); success <- multi <- integer(N)
  for (start in starts) {
    init <- matrix(start,N,3,byrow=TRUE)
    if (verify) check_combined(init[1:2,,drop=FALSE],Y[1:2,,drop=FALSE],sc,grp,lambda)
    fit <- c_newton(init,Y,grp,sc$link,objective=objective)
    good <- is.finite(fit$q)
    multi <- multi | (good & is.finite(val) & rowSums(abs(best-fit$B))>1e-4)
    success <- success + good
    use <- which(fit$q>val)
    best[use,] <- fit$B[use,,drop=FALSE]
    maxgrad[use] <- fit$score[use]
    val[use] <- fit$q[use]
  }
  # Independent BFGS search and Newton refinement of unresolved cases.
  rescue <- which(!is.finite(val))
  for (i in rescue) {
    ev <- core_combined(Y[i,],sc,lambda)
    for (start in list(numeric(3),b,2*b,c(-4,4,4))) {
      z <- try(optim(start,function(x)ev(x)$q,function(x)ev(x)$g,
        method="BFGS",control=list(fnscale=-1,maxit=800,reltol=1e-13)),silent=TRUE)
      if (inherits(z,"try-error")) next
      r <- z$par
      for (it in 1:6) {
        u <- ev(r)
        if (!is.finite(u$q)||max(eigen(u$h,symmetric=TRUE,only.values=TRUE)$values)>=0) break
        if (max(abs(u$g))<1e-9) {
          if (u$q>val[i]) {
            best[i,] <- c(r[1],r[1]+r[3],r[2])
            val[i] <- u$q
            maxgrad[i] <- max(abs(u$g))
            success[i] <- 1L
          }
          break
        }
        r <- r-solve(u$h,u$g)
      }
    }
  }
  if (any(!is.finite(val))) stop("No maximum found in a combined fit")
  if (verify) check_combined(best[1:5,,drop=FALSE],Y[1:5,,drop=FALSE],sc,grp,lambda)
  bt <- beta_from_groups(best)
  x <- drop(sc$X%*%sc$beta0)
  z <- make_link(sc$link)$base(x)
  cv <- drop((Y-rep(sc$prob,each=N))%*%((z$r1+z$r0)*drop(sc$X%*%sc$ref$i_inv[,3])))
  fun <- make_link(sc$link)$prob
  contrast <- fun(best[,2])-fun(best[,1])-sc$d0
  result <- cbind(err=bt[,3]-b[3],cv=cv,contrast=contrast,multi=multi,
        success=success,grad=maxgrad,rescue=seq_len(N)%in%rescue)
  attr(result,"maximum") <- val
  result
}
# added=TRUE fits P* + lambda L (Theorem 4) with lambda = n^(-2).
c_sim <- function(id,R=NULL,added=FALSE) {
  sc <- make_scenarios()[[id]]
  grp <- make_groups(sc$X)
  if (is.null(R)) R <- 1000L*read.csv("archive/simulation_summary.csv")$R_thousands[id]
  streams <- substreams(make_streams(cfg$seed)[[id]]$prod_resp,R)
  Y <- t(vapply(streams,function(s) {
    use_stream(s)
    as.numeric(runif(sc$n)<sc$prob)
  },numeric(sc$n)))
  # Detect separation by the two monotone response sequences.
  updn <- function(A) {
    r <- ncol(A)
    d <- A[,2:r,drop=FALSE]-A[,1:(r-1),drop=FALSE]
    cbind(u=rowSums(d<0)==0,d=rowSums(d>0)==0)
  }
  g <- updn(Y[,grp[[1]]$ii,drop=FALSE])
  h <- updn(Y[,grp[[2]]$ii,drop=FALSE])
  cm <- rowSums(g & h)>0
  qm <- !cm & (rowSums(g)==2 | rowSums(h)==2)
  ix <- split(seq_len(R),ceiling(seq_len(R)/1000))
  res <- do.call(rbind,lapply(ix,function(ii)
    c_batch(Y[ii,,drop=FALSE],sc,grp,verify=ii[1]==1L,
            lambda=if (added) sc$n^(-2) else 0)))
  err <- res[,"err"]; adj <- err-res[,"cv"]
  prob <- res[,"contrast"]; rm <- sqrt(mean(err^2))
  data.frame(id,link=sc$link,setting=sc$setting,n=sc$n,R,
    bias100=100*mean(adj),bias_se100=100*sd(adj)/sqrt(R),
    raw100=100*mean(err),RMSE100=100*rm,
    RMSE_se100=100*sd(err^2)/(2*rm*sqrt(R)),
    prob_pp=100*mean(prob),prob_se_pp=100*sd(prob)/sqrt(R),
    complete=100*mean(cm),quasi=100*mean(qm),
    rescued=sum(res[,"rescue"]),multi=sum(res[,"multi"]),min_success=min(res[,"success"]),
    maxgrad=max(res[,"grad"]))
}
