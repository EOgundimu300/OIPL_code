# Regenerate the simulated responses and compute the adjusted-score results in
# Table S4. Fit in two group coordinates. Compare in original coordinates.
source("obsinfo_simulation.R")
source("enumeration.R")
source("combined_fit.R")
e_eval <- function(B,Y,grp,link) {
  f <- group_parts(B,Y,grp[[1]],link); g <- group_parts(B,Y,grp[[2]],link)
  a <- ld_parts(f$i,g$i)
  u <- f$j$raw; v <- g$j$raw
  h <- cbind(u[,1],0,v[,1],u[,2],v[,2],u[,3]+v[,3])
  list(q=f$ll+g$ll+a$ll/2,
       g=cbind(f$score[,1],g$score[,1],f$score[,2]+g$score[,2])+a$g/2,
       h=h-a$h/2)
}
# Derivatives of the weighted mean, within-group sum of squares and
# leverage h = w {1/W + (x-mu)^2 / V}, V pooled over the two groups.
a_eval <- function(B,Y,grp,link) {
  parts <- lapply(grp,function(g) {
    x <- g$x; X <- g$xp
    t <- B[,g$id]+tcrossprod(B[,3],x)
    z <- link_terms(t,link)
    y <- Y[,g$ii,drop=FALSE]
    w <- exp(z$lw); l <- 2*z$c1-z$a+z$b
    f <- w %*% X[,1:3]; W <- f[,1]; mu <- f[,2]/W
    dx <- matrix(x,nrow(B),length(x),byrow=TRUE)-mu
    d <- (w*l) %*% X[,1:2]
    m <- (w*l*dx) %*% X[,1:2]/W
    v <- (w*l*dx^2) %*% X[,1:2]
    list(W=W,V=f[,3]-mu*f[,2],w=w,dx=dx,l=l,d=d,m=m,v=v,
         score=y*z$a-(1-y)*z$b,j=y*z$w+(1-y)*z$h,
         c1=z$c1,c2=if(link=="probit") -1 else -z$b)
  })
  V <- parts[[1]]$V+parts[[2]]$V
  dv <- cbind(parts[[1]]$v[,1],parts[[2]]$v[,1],parts[[1]]$v[,2]+parts[[2]]$v[,2])
  U <- matrix(0,nrow(B),3); J <- matrix(0,nrow(B),9)
  for(i in 1:2) {
    X <- grp[[i]]$xp[,1:2]
    a <- parts[[i]]; h <- a$w*(1/a$W+a$dx^2/V)
    U[,c(i,3)] <- U[,c(i,3)]+(a$score+a$c1*h/2)%*%X
    T <- -a$j+h*(a$c2+a$c1*a$l)/2
    F <- a$w*a$c1/2
    r <- (F*a$dx^2)%*%X/V^2
    t <- F%*%X/a$W^2
    u <- (2*F*a$dx)%*%X/V
    s <- T%*%grp[[i]]$xp[,1:3]
    for(j in 1:3) {
      ix <- (j-1)*3+c(i,3)
      J[,ix] <- J[,ix]-r*dv[,j]
      if(j==i || j==3) {
        k <- if(j==i) 1L else 2L
        J[,ix] <- J[,ix]+s[,k+(0:1)]-t*a$d[,k]-u*a$m[,k]
      }
    }
  }
  list(U=U,J=J)
}
cross <- function(a,b) a[,c(2,3,1),drop=FALSE]*b[,c(3,1,2),drop=FALSE]-
                         a[,c(3,1,2),drop=FALSE]*b[,c(2,3,1),drop=FALSE]
a_newton <- function(B,Y,grp,link) {
  out <- matrix(NA_real_,nrow(B),4)
  id <- seq_len(nrow(B))
  for(i in 1:35) {
    e <- suppressWarnings(a_eval(B[id,,drop=FALSE],Y[id,,drop=FALSE],grp,link))
    a <- e$J[,1:3,drop=FALSE]; b <- e$J[,4:6,drop=FALSE]; c <- e$J[,7:9,drop=FALSE]
    k <- cross(b,c); d <- rowSums(a*k)
    step <- cbind(rowSums(k*e$U),rowSums(cross(c,a)*e$U),rowSums(cross(a,b)*e$U))/d
    ok <- is.finite(rowSums(step)) & abs(d)>1e-13
    r <- rowSums(abs(e$U))
    done <- ok & r<1e-9 & rowSums(abs(step))<1e-8
    out[id[done],] <- cbind(B[id[done],,drop=FALSE],r[done])
    keep <- ok & !done
    id <- id[keep]
    if(!length(id)) break
    step <- step[keep,,drop=FALSE]
    B[id,] <- B[id,,drop=FALSE]-step/pmax(1,rowSums(abs(step))/4)
  }
  out
}
a_batch <- function(Y,sc,grp,verify=FALSE) {
  N <- nrow(Y); b <- sc$beta0
  start <- matrix(c(b[1],b[1]+b[3],b[2]),N,3,byrow=TRUE)
  zero <- start*0
  E <- c_newton(start,Y,grp,sc$link,objective=e_eval)
  ix <- which(!is.finite(E$q) | sc$n<=50)
  if(length(ix)) {
    es <- c_newton(zero[ix,,drop=FALSE],Y[ix,,drop=FALSE],grp,sc$link,objective=e_eval)
    k <- which(es$q>E$q[ix])
    E$B[ix[k],] <- es$B[k,,drop=FALSE]; E$q[ix[k]] <- es$q[k]
  }
  for(i in which(!is.finite(E$q))) {
    m <- bp_model(sc$X,Y[i,],link=sc$link)
    u <- fit_criterion(m,"E",.5,rbind(b,rep(0,3),2*b))$selected$beta
    stopifnot(length(u)==3L)
    E$B[i,] <- c(u[1],u[1]+u[3],u[2])
  }
  ref <- beta_from_groups(E$B)
  val <- rep(Inf,N); best <- matrix(NA_real_,N,4)
  starts <- list(E$B,zero,start)
  if(sc$n<=50 && sc$link=="cloglog") starts <- c(starts,list(2*start, .5*E$B))
  for(j in seq_along(starts)) {
    ix <- if(j==1 || sc$n<=50) seq_len(N) else which(!is.finite(val))
    if(!length(ix)) break
    a <- a_newton(starts[[j]][ix,,drop=FALSE],Y[ix,,drop=FALSE],grp,sc$link)
    distance <- rowSums((beta_from_groups(a)-ref[ix,,drop=FALSE])^2)
    k <- which(distance<val[ix])
    val[ix[k]] <- distance[k]; best[ix[k],] <- a[k,,drop=FALSE]
  }
  for(i in which(!is.finite(val))) {
    m <- bp_model(sc$X,Y[i,],link=sc$link)
    u <- fit_adjscore_protocol(m,rbind(b,rep(0,3),ref[i,]),rbind(diag(3),-diag(3)),ref[i,])$selected$beta
    stopifnot(length(u)==3L)
    best[i,] <- c(u[1],u[1]+u[3],u[2],sum(abs(bp_adjscore(m,u)$U)))
  }
  if(verify) {
    L <- rbind(c(1,0,0),c(0,0,1),c(-1,1,0))
    z <- a_eval(best[1:5,,drop=FALSE],Y[1:5,,drop=FALSE],grp,sc$link)
    for(i in 1:5) {
      m <- bp_model(sc$X,Y[i,],link=sc$link)
      r <- bp_adjscore(m,drop(L%*%best[i,1:3]),TRUE)
      stopifnot(r$ok,max(abs(z$U[i,]-crossprod(L,r$U)))<1e-7,
                max(abs(z$J[i,]-as.vector(crossprod(L,r$J%*%L))))<1e-6)
    }
  }
  bt <- beta_from_groups(best)
  x <- drop(sc$X%*%sc$beta0)
  z <- make_link(sc$link)$base(x)
  cv <- drop((Y-rep(sc$prob,each=N))%*%((z$r1+z$r0)*drop(sc$X%*%sc$ref$i_inv[,3])))
  fun <- make_link(sc$link)$prob
  cbind(err=bt[,3]-b[3],cv=cv,contrast=fun(best[,2])-fun(best[,1])-sc$d0,grad=best[,4])
}
a_sim <- function(id) {
  sc <- make_scenarios()[[id]]; grp <- make_groups(sc$X)
  R <- 1000L*read.csv("archive/simulation_summary.csv")$R_thousands[id]
  streams <- substreams(make_streams(cfg$seed)[[id]]$prod_resp,R)
  Y <- t(vapply(streams,function(s) {
    use_stream(s); as.numeric(runif(sc$n)<sc$prob)
  },numeric(sc$n)))
  ix <- split(seq_len(R),ceiling(seq_len(R)/1000))
  res <- do.call(rbind,lapply(ix,function(ii)
    a_batch(Y[ii,,drop=FALSE],sc,grp,verify=ii[1]==1L)))
  err <- res[,"err"]; prob <- res[,"contrast"]
  data.frame(id,link=sc$link,setting=sc$setting,n=sc$n,R,
    bias100=100*mean(err-res[,"cv"]),RMSE100=100*sqrt(mean(err^2)),
    prob_pp=100*mean(prob),prob_se_pp=100*sd(prob)/sqrt(R),maxgrad=max(res[,"grad"]))
}
args <- commandArgs(TRUE)
cores <- if(length(args) && .Platform$OS.type!="windows") as.integer(args[1]) else 1L
jobs <- c(16,8,15,7,13,14,6,12,4,5,11,3,10,2,9,1)
out <- parallel::mclapply(jobs,function(j) {
  message("Replaying scenario ",j)
  a_sim(j)
},mc.cores=cores,mc.preschedule=FALSE,mc.set.seed=FALSE)
stopifnot(all(vapply(out,is.data.frame,TRUE)))
z <- do.call(rbind,out)
z <- z[order(z$id),]
s <- read.csv("archive/simulation_summary.csv")
print(cbind(z,db=z$bias100-s$biasF100,dr=z$RMSE100-s$rmseF100),digits=6)
stopifnot(all(z$id==1:16),all(z$R==1000*s$R_thousands),
          all(is.finite(z$maxgrad)),all(z$maxgrad<1e-7),
          max(abs(z$bias100-s$biasF100))<.00501,max(abs(z$RMSE100-s$rmseF100))<.05001)
write.csv(z,"results/adjusted_contrast.csv",row.names=FALSE)
