# Three equally spaced doses. Each row of B and Y describes one sample.
dose_X <- cbind(1,-1:1)
dose_D <- outer(-1:1,-1:1,"-")^2

dose_eval <- function(B,Y,m,link,method) {
  z <- link_terms(B %*% t(dose_X),link)
  r <- Y*z$a-(m-Y)*z$b
  ll <- rowSums(Y*z$l1+(m-Y)*z$l0)
  ans <- function(value,adj) list(value=value, score=(r+adj) %*% dose_X)
  i <- m*exp(z$lw)
  u <- i*(i %*% dose_D)
  di <- rowSums(u)/2
  h <- u/di
  if (method=="F") return(ans(NULL,h*z$c1/2))
  gi <- h*(2*z$c1-z$a+z$b)
  if (method=="E") return(ans(ll+log(di)/2,gi/2))
  j <- Y*z$w+(m-Y)*z$h
  dj <- Y*z$dw+(m-Y)*z$dh
  v <- j %*% dose_D
  detj <- rowSums(j*v)/2
  gj <- dj*v/detj
  if (method=="O") return(ans(ll+log(detj)/2,gj/2))
  if (method=="C") return(ans(ll+log(di)-log(detj)/2,gi-gj/2))
  e <- Y*z$a^2+(m-Y)*z$b^2
  de <- 2*((m-Y)*z$b*z$h-Y*z$a*z$w)
  Tval <- rowSums(e*v)/(2*detj)
  dT <- (de*v+dj*(e %*% dose_D))/(2*detj)-Tval*gj
  N <- if (method=="Rn") 3*m else sqrt(3*m)
  ans(ll-Tval+log(di)/N,-dT+gi/N)
}

# Compute the best grid start for each objective in batches.
grid_starts <- function(Y,m,link,step) {
  v <- (-round(5/step)):round(5/step)*step
  grid <- unname(as.matrix(expand.grid(v,v))[,2:1])
  if (link=="cloglog") grid <- grid[grid[,1]+abs(grid[,2]) < 4.6,,drop=FALSE]
  z <- link_terms(grid %*% t(dose_X),link)
  i <- m*exp(z$lw)
  li <- log(rowSums(i*(i %*% dose_D))/2)
  keys <- c("E","O","C","Rn","Rs")
  best <- starts <- setNames(vector("list",length(keys)),keys)
  for (k in keys) {
    best[[k]] <- numeric(nrow(Y))
    starts[[k]] <- matrix(NA_real_,nrow(Y),2)
  }
  for (ii in split(seq_len(nrow(Y)),(seq_len(nrow(Y))-1L) %/% 72L)) {
    y <- Y[ii,,drop=FALSE]
    ll <- y %*% t(z$l1)+(m-y) %*% t(z$l0)
    wt <- function(s,f) lapply(1:3,function(a)
      outer(y[,a],s[,a])+outer(m-y[,a],f[,a]))
    j <- wt(z$w,z$h)
    e <- wt(z$a^2,z$b^2)
    d <- j[[1]]*j[[2]]+4*j[[1]]*j[[3]]+j[[2]]*j[[3]]
    tr <- (e[[1]]*(j[[2]]+4*j[[3]])+e[[2]]*(j[[1]]+j[[3]])+
             e[[3]]*(4*j[[1]]+j[[2]]))/(2*d)
    a <- matrix(li,nrow(y),nrow(grid),byrow=TRUE)
    for (k in keys) {
      values <- switch(k,E=ll+a/2,O=ll+log(d)/2,C=ll+a-log(d)/2,
                      Rn=ll-tr+a/(3*m),Rs=ll-tr+a/sqrt(3*m))
      stopifnot(all(is.finite(values)))
      idx <- max.col(values,ties.method="first")
      best[[k]][ii] <- values[cbind(seq_along(ii),idx)]
      starts[[k]][ii,] <- grid[idx,]
    }
  }
  list(value=best,start=starts)
}

# Columns of the score Jacobian for all active fits.
dose_jac <- function(fun,B,Y,field="score") {
  h <- 1e-5
  d <- cbind(rep(h,nrow(B)),0)
  delta <- function(H) (fun(B+H,Y)[[field]]-fun(B-H,Y)[[field]])/(2*h)
  cbind(delta(d),delta(d[,2:1,drop=FALSE]))
}

dose_refine <- function(fun,B,Y,link,adjusted) {
  ix <- seq_len(nrow(Y))
  for (iter in 1:60) {
    if (!length(ix)) break
    g <- fun(B[ix,,drop=FALSE],Y[ix,,drop=FALSE])$score
    active <- which(is.finite(rowSums(g)) & pmax(abs(g[,1]),abs(g[,2])) > 1e-10)
    ix <- ix[active]
    if (!length(ix)) break
    g <- g[active,,drop=FALSE]
    H <- dose_jac(fun,B[ix,,drop=FALSE],Y[ix,,drop=FALSE])
    detH <- H[,1]*H[,4]-H[,2]*H[,3]
    # Newton where concave. Else use ascent for the likelihood criteria.
    step <- cbind(H[,3]*g[,2]-H[,4]*g[,1],H[,2]*g[,1]-H[,1]*g[,2])/detH
    if (!adjusted) {
      bad <- which(detH<=0 | H[,1]>=0)
      step[bad,] <- g[bad,,drop=FALSE]
    }
    b <- B[ix,,drop=FALSE]+step/pmax(1,sqrt(rowSums(step^2)))
    lo <- b[,1]-abs(b[,2])
    hi <- b[,1]+abs(b[,2])
    # Stop paths that leave the numerical range. Never truncate a fitted value.
    keep <- which(if (link=="probit") lo > -16 & hi < 16 else
                    lo > -45 & hi < 19 & b[,1] < 5)
    ix <- ix[keep]
    B[ix,] <- b[keep,,drop=FALSE]
  }
  q <- fun(B,Y)
  H <- dose_jac(fun,B,Y)
  ok <- pmax(abs(q$score[,1]),abs(q$score[,2])) < 1e-7
  if (adjusted) ok <- ok & abs(H[,1]*H[,4]-H[,2]*H[,3])>1e-9 else
    ok <- ok & H[,1]<0 & H[,1]*H[,4]>((H[,2]+H[,3])/2)^2
  list(B=B,value=q$value,ok=ok)
}

dose_fit <- function(link,m,step) {
  Y <- unname(as.matrix(expand.grid(0:m,0:m,0:m))[,3:1])
  p <- exp(link_terms(-.5+(-1:1),link)$l1)
  mass <- Reduce("*",lapply(1:3,function(i) dbinom(Y[,i],m,p[i])))
  stopifnot(abs(sum(mass)-1)<1e-12)
  sep <- rep(FALSE,nrow(Y))
  for (cut in -1:1) for (s in c(-1,1)) {
    eta <- matrix(s*((-1:1)-cut),nrow(Y),3,byrow=TRUE)
    sep <- sep | rowSums((Y==0 | eta>=0) & (Y==m | eta<=0))==3
  }
  grid <- grid_starts(Y,m,link,step)
  answers <- list()
  tab <- data.frame(link=link,trials_per_dose=m,y_minus=Y[,1],y_zero=Y[,2],
                    y_plus=Y[,3],mass=mass,separated=as.integer(sep))
  zero <- matrix(0,nrow(Y),2)
  for (k in c("E","O","C","F","Rn","Rs")) {
    fun <- function(b,y) dose_eval(b,y,m,link,k)
    if (k=="F") {
      initial <- list(E,zero)
    } else {
      start <- grid$start[[k]]
      b <- sweep(start,2,c(.07,-.08),"+")
      g <- fun(b,Y)$score
      fd <- dose_jac(fun,b,Y,"value")
      stopifnot(max(abs(fd-g)/(1+abs(g))) < 1e-6)
      initial <- list(start,zero)
      if (k!="E") initial[[3]] <- E
    }
    best <- rep(-Inf,nrow(Y))
    solution <- zero
    failed_starts <- 0L
    for (z in initial) {
      fit <- dose_refine(fun,z,Y,link,k=="F")
      failed_starts <- failed_starts+sum(!fit$ok)
      value <- if (k=="F") -rowSums((fit$B-E)^2) else fit$value
      take <- which(fit$ok & value>best)
      best[take] <- value[take]
      solution[take,] <- fit$B[take,,drop=FALSE]
    }
    failed <- !is.finite(best)
    if (k!="F") failed <- failed | best < grid$value[[k]]-1e-8
    if (any(failed)) stop(link," m=",m," method ",k,", unresolved rows ",
                          paste(which(failed),collapse=", "))
    if (k=="E") E <- solution
    tab[[paste0(k,"_intercept")]] <- solution[,1]
    tab[[paste0(k,"_slope")]] <- solution[,2]
    err <- solution[,2]-1
    answers[[k]] <- data.frame(link=link,trials_per_dose=m,separated=sum(mass*sep),
      method=k,bias=sum(mass*err),RMSE=sqrt(sum(mass*err^2)),
      separated_contribution=sum(mass*err*sep),failed_starts=failed_starts)
  }
  list(summary=do.call(rbind,answers),detail=tab)
}

doses <- function() {
  all <- detail <- list()
  for (link in c("probit","cloglog")) for (m in c(6,12)) {
    message("Three doses, ",link,", ",m," trials per dose")
    a <- dose_fit(link,m,.25)
    b <- dose_fit(link,m,.20)
    stopifnot(max(abs(a$summary$bias-b$summary$bias)) < 1e-7,
              max(abs(a$summary$RMSE-b$summary$RMSE)) < 1e-7)
    all[[length(all)+1L]] <- b$summary
    detail[[length(detail)+1L]] <- b$detail
  }
  write.csv(do.call(rbind,all),"results/doses.csv",row.names=FALSE)
  write.csv(do.call(rbind,detail),"results/dose_fits.csv",row.names=FALSE)
}
