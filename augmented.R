# Three-dose comparisons for the additional penalty lambda * L.
# The information matrices always use the original counts and totals.
# The first two doses need not be well separated.
trial_eval <- function(B, Y, m, x, link, method, lambda = 0, scale = 1) {
  X <- cbind(1, x / scale)
  D <- outer(x, x, "-")^2
  z <- link_terms(B %*% t(X), link)
  ll <- rowSums((Y+m*lambda)*z$l1 + (m-Y+m*lambda)*z$l0)
  score <- (Y+m*lambda)*z$a - (m-Y+m*lambda)*z$b
  i <- m * exp(z$lw)
  h <- i*(i %*% D)
  deti <- rowSums(h)/2
  h <- h / deti
  gi <- h*(2*z$c1-z$a+z$b)
  if (method=="F") return(list(value=NULL,score=(score+h*z$c1/2) %*% X))
  if (method=="E") return(list(value=ll+log(deti)/2,score=(score+gi/2) %*% X))
  j <- Y*z$w + (m-Y)*z$h
  dj <- Y*z$dw + (m-Y)*z$dh
  w <- j %*% D
  detj <- rowSums(j*w)/2
  gj <- dj*w/detj
  if (method=="O") return(list(value=ll+log(detj)/2,score=(score+gj/2) %*% X))
  stopifnot(method %in% c("C","C2","C15"))
  list(value=ll+log(deti)-log(detj)/2,score=(score+gi-gj/2) %*% X)
}

# Newton iterations. Changing scale changes only the slope coordinate.
# Failed starts are discarded and counted, never turned into fitted values.
trial_solve <- function(fun,B,Y,X,link,root=FALSE) {
  ix <- seq_len(nrow(B))
  for (iter in 1:65) {
    if (!length(ix)) break
    g <- fun(B[ix,,drop=FALSE],Y[ix,,drop=FALSE])$score
    a <- which(is.finite(rowSums(g)) & pmax(abs(g[,1]),abs(g[,2]))>2e-10)
    ix <- ix[a]
    if (!length(ix)) break
    g <- g[a,,drop=FALSE]
    H <- dose_jac(fun,B[ix,,drop=FALSE],Y[ix,,drop=FALSE])
    det <- H[,1]*H[,4]-H[,2]*H[,3]
    step <- cbind(H[,3]*g[,2]-H[,4]*g[,1],H[,2]*g[,1]-H[,1]*g[,2])/det
    if (!root) {
      bad <- which(det<=0 | H[,1]>=0)
      step[bad,] <- g[bad,,drop=FALSE]
    }
    b <- B[ix,,drop=FALSE]+step/pmax(1,sqrt(rowSums(step^2)))
    eta <- b %*% t(X)
    ok <- is.finite(rowSums(eta))
    if (link=="probit") {
      # Two bounded predictors suffice in the distant coordinate system.
      keep <- ok & abs(eta[,1])<14 & abs(eta[,2])<14 & abs(eta[,3])<1000
    } else {
      keep <- ok & b[,1]-abs(b[,2]) > -45 & b[,1]+abs(b[,2]) < 19 & b[,1]<5
    }
    take <- which(keep)
    ix <- ix[take]
    B[ix,] <- b[take,,drop=FALSE]
  }
  z <- fun(B,Y)
  H <- dose_jac(fun,B,Y)
  err <- pmax(abs(z$score[,1]),abs(z$score[,2]))
  ok <- is.finite(err) & err<1e-7
  if (root) ok <- ok & abs(H[,1]*H[,4]-H[,2]*H[,3])>1e-9 else
    ok <- ok & is.finite(z$value) & H[,1]<0 & H[,1]*H[,4]>((H[,2]+H[,3])/2)^2
  list(B=B, q=z$value, ok=ok, error=err)
}

trial_table <- function(link,m,near=FALSE) {
  n <- 3*m
  stopifnot(!near || (link=="probit" && m==16))
  x <- if (near) c(0,.01,1) else -1:1
  beta <- if (near) c(0,qnorm(.9)) else c(-.5,1)
  X <- cbind(1,x)
  Y <- unname(as.matrix(expand.grid(0:m,0:m,0:m))[,3:1])
  z <- link_terms(drop(X %*% beta),link)
  pr <- exp(z$l1)
  se <- sqrt(solve(crossprod(X*sqrt(m*exp(z$lw))))[2,2])
  mass <- Reduce("*",lapply(1:3,function(j) dbinom(Y[,j],m,pr[j])))
  stopifnot(abs(sum(mass)-1)<1e-12)
  sep <- rep(FALSE,nrow(Y))
  for (cut in x) for (s in c(-1,1)) {
    eta <- matrix(s*(x-cut),nrow(Y),3,byrow=TRUE)
    sep <- sep | rowSums((Y==0 | eta>=0) & (Y==m | eta<=0))==3
  }
  ids <- seq_len(nrow(Y))
  homo <- which(Y[,3] %in% c(0,m))
  zero <- matrix(0,nrow(Y),2)
  tab <- data.frame(link=link,n=n,near=near,y1=Y[,1],y2=Y[,2],y3=Y[,3],
                    mass=mass,separated=as.integer(sep))
  if (near) {
    sat <- count_fits("probit",m,n,.01)
    p1 <- qnorm((Y[,1]+Y[,2]+.5)/(2*m+1))
    pool <- cbind(p1,qnorm((Y[,3]+.5)/(m+1))-p1)
  } else {
    old <- read.csv("results/dose_fits.csv")
    old <- old[old$link==link & old$trials_per_dose==m,]
    stopifnot(all(as.matrix(old[3:5])==Y))
  }
  answers <- list()
  for (key in c("E","O","C","C2","C15","F")) {
    lam <- switch(key,C2=n^(-2),C15=n^(-1.5),0)
    root <- key=="F"
    best <- rep(-Inf,nrow(Y))
    fit <- zero
    # For fits taken from doses.R the count is in results/doses.csv.
    failed_starts <- if (near || lam>0) 0L else NA_integer_
    f0 <- function(b,y) trial_eval(b,y,m,x,link,key,lam)
    if (!root) {
      b <- zero[1:12,,drop=FALSE]+rep(seq(-.3,.3,length.out=12),2)
      y <- Y[round(seq(1,nrow(Y),length.out=12)),,drop=FALSE]
      chk <- f0(b,y)$score
      stopifnot(max(abs(chk-dose_jac(f0,b,y,"value"))/(1+abs(chk)))<1e-6)
    }
    update_fit <- function(start,i=ids,scale=1) {
      fun <- function(b,y) trial_eval(b,y,m,x,link,key,lam,scale)
      a <- trial_solve(fun,start,Y[i,,drop=FALSE],cbind(1,x/scale),link,root)
      a$B[,2] <- a$B[,2]/scale
      failed_starts <<- failed_starts+sum(!a$ok)
      q <- if (root) -rowSums((a$B-E[i,,drop=FALSE])^2) else a$q
      j <- which(a$ok & q>best[i])
      best[i[j]] <<- q[j]
      fit[i[j],] <<- a$B[j,,drop=FALSE]
    }
    if (near) {
      update_fit(zero)
      update_fit(pool)
      if (key!="E") update_fit(E)
      if (lam>0) update_fit(C)
      # A saturated two-dose start and two further directions, in
      # (intercept, 0.01*slope) coordinates at a homogeneous upper dose.
      k <- if (lam>0) "C" else key
      y <- Y[homo,,drop=FALSE]
      a <- sat[y[,1]+1,k]
      gap <- sat[y[,2]+1,k]-a
      side <- ifelse(y[,3]==m,1,-1)
      for (v in list(gap,side,.2*side)) {
        ii <- which(side*v>0)
        update_fit(cbind(a[ii],v[ii]),homo[ii],x[2])
      }
    } else if (lam>0) {
      update_fit(zero)
      update_fit(E)
      update_fit(C)
      update_fit(unname(as.matrix(old[c("F_intercept","F_slope")])))
    } else {
      fit <- unname(as.matrix(old[paste0(key,c("_intercept","_slope"))]))
      best <- if (root) -rowSums((fit-E)^2) else f0(fit,Y)$value
    }
    if (any(!is.finite(best))) stop("No fit for ",link," ",key," ",n,": ",paste(which(!is.finite(best)),collapse=","))
    if (key=="E") E <- fit
    if (key=="C") C <- fit
    # Verify all reported fits in the original parameterization.
    s <- f0(fit,Y)
    H <- dose_jac(f0,fit,Y)
    stopifnot(max(abs(s$score))<1e-7)
    if (!root) stopifnot(all(H[,1]<0),all(H[,1]*H[,4]>((H[,2]+H[,3])/2)^2),
                        max(abs(best-s$value))<1e-7)
    if (root) stopifnot(all(abs(H[,1]*H[,4]-H[,2]*H[,3])>1e-9))
    tab[[paste0(key,"_intercept")]] <- fit[,1]
    tab[[paste0(key,"_slope")]] <- fit[,2]
    err <- fit[,2]-beta[2]
    answers[[key]] <- data.frame(link=link,n=n,near=near,se=se,separated=sum(mass*sep),
       method=key,lambda=lam,bias=sum(mass*err),RMSE=sqrt(sum(mass*err^2)),
       RMSE_overlap=sqrt(sum((mass*err^2)[!sep])/sum(mass[!sep])),
       max_score=max(abs(s$score)),large=sum(abs(fit[,2])>25),
       tail_prob=sum(mass[abs(fit[,2])>25]),failed_starts=failed_starts)
  }
  list(summary=do.call(rbind,answers),fits=tab)
}

augmented <- function() {
  a <- list(trial_table("probit",16,TRUE))
  for (link in c("probit","cloglog")) for (m in c(6,12))
    a[[length(a)+1L]] <- trial_table(link,m)
  x <- do.call(rbind,lapply(a,"[[","summary"))
  z <- do.call(rbind,lapply(a,"[[","fits"))
  write.csv(x,"results/augmented.csv",row.names=FALSE)
  write.csv(z,"results/augmented_fits.csv",row.names=FALSE)
  invisible(x)
}

# Adjusted-score roots reached by Newton iteration from zero (Table 3). With
# any count triple unresolved, the unconditional errors are left undefined.
adjusted_from_zero <- function() {
  d <- read.csv("results/augmented_fits.csv")
  cases <- unique(d[c("link","n","near")])
  out <- lapply(seq_len(nrow(cases)),function(i) {
    link <- cases$link[i]
    n <- cases$n[i]
    near <- cases$near[i]
    q <- d[d$link==link & d$n==n & d$near==near,]
    x <- if (near) c(0,.01,1) else -1:1
    slope <- if (near) qnorm(.9) else 1
    Y <- as.matrix(q[c("y1","y2","y3")])
    f <- function(b,y) trial_eval(b,y,n/3,x,link,"F")
    fit <- trial_solve(f,matrix(0,nrow(Y),2),Y,cbind(1,x),link,TRUE)
    err <- fit$B[,2]-slope
    ok <- fit$ok
    all_ok <- all(ok)
    data.frame(link=link,n=n,near=near,
      bias=if (all_ok) sum(q$mass*err) else NA_real_,
      RMSE=if (all_ok) sqrt(sum(q$mass*err^2)) else NA_real_,
      unresolved=sum(!ok),unresolved_prob=sum(q$mass[!ok]),
      triples=paste(apply(Y[!ok,,drop=FALSE],1,paste,collapse=" "),collapse="; "))
  })
  out <- do.call(rbind,out)
  write.csv(out,"results/adjusted_zero.csv",row.names=FALSE)
  invisible(out)
}

# All six criteria from zero alone in the probit experiment. This never
# replaces an estimate in Table 3. The two root selection rules are compared.
probit_start_check <- function() {
  d <- subset(read.csv("results/augmented_fits.csv"),near)
  Y <- as.matrix(d[c("y1","y2","y3")])
  x <- c(0,.01,1)
  X <- cbind(1,x)
  zero <- matrix(0,nrow(Y),2)
  p <- d$mass
  results <- lapply(c("E","O","C","C2","C15","F"),function(key) {
    lam <- switch(key,C2=48^(-2),C15=48^(-1.5),0)
    f <- function(b,y) trial_eval(b,y,16,x,"probit",key,lam)
    fit <- trial_solve(f,zero,Y,X,"probit",key=="F")
    stopifnot(all(fit$ok))
    err <- fit$B[,2]-qnorm(.9)
    main <- as.matrix(d[paste0(key,c("_intercept","_slope"))])
    different <- abs(fit$B[,2]-main[,2])>1e-5
    if (key=="F") {
      E <- as.matrix(d[c("E_intercept","E_slope")])
      stopifnot(all(rowSums((main-E)^2)<=rowSums((fit$B-E)^2)+1e-8))
    } else {
      gain <- f(main,Y)$value - fit$q
      stopifnot(all(gain >= -1e-8))
      if (key=="C") stopifnot(any(gain>1e-6))
    }
    data.frame(method=key,bias=sum(p*err),rmse=sqrt(sum(p*err^2)),
        changed=sum(different),mass=sum(p[different]),max_score=max(fit$error))
  })
  results <- do.call(rbind,results)
  stopifnot(round(results$rmse[3],3)==.476,
            results$changed[6]==94,round(results$rmse[6],3)==.461,
            round(results$bias[6],3)==-.014,all(results$changed[4:5]==0))
  write.csv(results,"results/probit_starts.csv",row.names=FALSE)
  invisible(results)
}

# Check the two added penalties by direct evaluation on finite grids.
# A grid disagreement with a fitted value would stop the calculation.
# This is a numerical check, not a certificate of a global optimum.
augmented_grids <- function() {
  d <- read.csv("results/augmented_fits.csv")
  ans <- list()
  groups <- split(d,interaction(d$link,d$n,drop=TRUE))
  for (tab in groups) {
    link <- tab$link[1]
    near <- tab$near[1]
    n <- tab$n[1]
    m <- n/3
    x <- if (near) c(0,.01,1) else -1:1
    Y <- as.matrix(tab[c("y1","y2","y3")])
    v <- seq(-5,5,by=.2)
    grid <- as.matrix(expand.grid(v,v))
    if (near) grid <- rbind(grid,as.matrix(expand.grid(v,seq(-400,400,by=10))))
    eta <- grid%*%t(cbind(1,x))
    if (link=="cloglog") eta <- eta[apply(eta,1,max)<4.6,,drop=FALSE]
    z <- link_terms(eta,link)
    det3 <- function(a,b,c)
      a*b*(x[2]-x[1])^2 + a*c*(x[3]-x[1])^2 + b*c*(x[3]-x[2])^2
    w <- m*exp(z$lw)
    di <- det3(w[,1],w[,2],w[,3])
    L <- m*rowSums(z$l1+z$l0)
    keys <- c("C2","C15")
    lam <- n^(-c(2,1.5))
    lower <- matrix(-Inf,nrow(tab),2)
    for (ii in split(seq_len(nrow(Y)),(seq_len(nrow(Y))-1L)%/%80L)) {
      y <- Y[ii,,drop=FALSE]
      ll <- y%*%t(z$l1)+(m-y)%*%t(z$l0)
      j <- lapply(1:3,function(i) outer(y[,i],z$w[,i])+outer(m-y[,i],z$h[,i]))
      dj <- det3(j[[1]],j[[2]],j[[3]])
      stopifnot(all(is.finite(dj)),all(dj>0),all(di>0))
      base <- ll-.5*log(dj)
      for (k in 1:2) {
        q <- sweep(base,2,log(di)+lam[k]*L,"+")
        lower[ii,k] <- q[cbind(seq_along(ii),max.col(q,ties.method="first"))]
      }
    }
    for (k in 1:2) {
      b <- as.matrix(tab[paste0(keys[k],c("_intercept","_slope"))])
      q <- trial_eval(b,Y,m,x,link,keys[k],lam[k])$value
      stopifnot(all(q>=lower[,k]-1e-8))
      ans[[length(ans)+1L]] <- data.frame(link=link,n=n,method=keys[k],
        count_triples=nrow(tab),grid_size=nrow(eta),smallest_gain=min(q-lower[,k]))
    }
  }
  out <- do.call(rbind,ans)
  write.csv(out,"results/augmented_grids.csv",row.names=FALSE)
  invisible(out)
}
