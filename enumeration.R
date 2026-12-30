# Common link calculations for exact binomial averaging.
# Success and failure contributions are formed separately. Each trial is
# an independent score contribution, including when enumerating counts.
link_terms <- function(t, link) {
  if (link == "probit") {
    l1 <- pnorm(t, log.p=TRUE)
    l0 <- pnorm(-t, log.p=TRUE)
    lg <- dnorm(t, log=TRUE)
    a <- exp(lg-l1)
    b <- exp(lg-l0)
    w <- a*(a+t)
    h <- b*(b-t)
    dw <- a-(t+2*a)*w
    dh <- -b+(2*b-t)*h
    c1 <- -t
  } else {
    stopifnot(link == "cloglog")
    z <- exp(t)
    l0 <- -z
    l1 <- log(-expm1(-z))
    lg <- t-z
    c1 <- 1-z
    a <- exp(lg-l1)
    b <- h <- dh <- z
    w <- a*(a-c1)
    dw <- a*z - (2*a-c1)*w
    # Series for the success weight and its derivative near zero.
    i <- z < 1e-3
    q <- z[i]
    w[i] <- q*(.5-q/6+q^3/180-q^5/5040)
    dw[i] <- q*(.5-q/3+q^3/45-q^5/840)
  }
  list(l1=l1,l0=l0,a=a,b=b,w=w,h=h,dw=dw,dh=dh,lw=2*lg-l1-l0,c1=c1)
}

intercept_scores <- function(z, y, m, n) {
  ll <- y*z$l1+(m-y)*z$l0
  S <- y*z$a-(m-y)*z$b
  j <- y*z$w+(m-y)*z$h
  gj <- (y*z$dw+(m-y)*z$dh)/j
  Tval <- (y*z$a^2+(m-y)*z$b^2)/(2*j)
  dT <- ((m-y)*z$b*z$h-y*z$a*z$w)/j-Tval*gj
  li <- log(m)+z$lw
  gi <- 2*z$c1-z$a+z$b
  list(score=cbind(E=S+gi/2,O=S+gj/2,C=S+gi-gj/2,F=S+z$c1/2,
                   Rn=S-dT+gi/n,Rs=S-dT+gi/sqrt(n)),
       value=cbind(E=ll+li/2,O=ll+log(j)/2,C=ll+li-log(j)/2,F=NA_real_,
                   Rn=ll-Tval+li/n,Rs=ll-Tval+li/sqrt(n)))
}

count_fits <- function(link, m, n, step) {
  grid <- if (link=="probit") seq(-10,10,by=step) else seq(-20,5,by=step)
  z <- link_terms(grid, link)
  one_count <- function(y) {
    f <- intercept_scores(z,y,m,n)
    at <- function(t) intercept_scores(link_terms(t,link),y,m,n)
    one_fit <- function(k) {
      g <- f$score[,k]
      stopifnot(all(is.finite(g)), g[1]>0, g[length(g)]<0)
      ix <- which(g[-length(g)]>=0 & g[-1]<0)
      roots <- vapply(ix, function(i)
        uniroot(function(t) at(t)$score[1,k], grid[i+(0:1)], tol=1e-13)$root,
        numeric(1))
      if (k=="F") {
        stopifnot(length(roots)==1L, !any(g[-length(g)]<0 & g[-1]>=0))
        b <- roots
      } else {
        values <- at(roots)$value[,k]
        stopifnot(max(values) >= max(f$value[,k])-1e-8)
        b <- roots[which.max(values)]
      }
      stopifnot(abs(at(b)$score[1,k]) < 1e-7)
      unname(b)
    }
    vapply(colnames(f$score), one_fit, numeric(1))
  }
  t(vapply(0:m, one_count, numeric(6)))
}

binomial_moments <- function(link, m, truth, fits) {
  z <- link_terms(truth, link)
  mass <- dbinom(0:m, m, exp(z$l1))
  stopifnot(abs(sum(mass)-1)<1e-12)
  avg <- colSums(mass*fits)
  list(bias=avg-truth, variance=colSums(mass*sweep(fits,2,avg)^2),
       sep=mass[1]+mass[m+1], E=(z$c1-z$a+z$b)/(2*exp(z$lw)),
       ML=-z$c1/(2*exp(z$lw)))
}

enumeration <- function() {
  intercepts <- groups <- list()
  fit <- function(link, m, n) {
    a <- count_fits(link, m, n, .02)
    b <- count_fits(link, m, n, .005)
    stopifnot(max(abs(a-b)) < 1e-8)
    b
  }
  for (link in c("probit","cloglog")) {
    for (m in c(25,100,400)) {
      u <- fit(link,m,m)
      truths <- if (link=="probit") .5 else c(-.5,.5)
      for (eta in truths) {
        x <- binomial_moments(link,m,eta,u)
        intercepts[[length(intercepts)+1L]] <- data.frame(
          link=link,eta=eta,n=m,ML_leading=x$ML,E_leading=x$E,method=colnames(u),
          scaled_bias=m*x$bias,RMSE=sqrt(x$variance+x$bias^2))
      }
    }
    for (m in list(c(17,8),c(35,15))) {
      a <- binomial_moments(link,m[1],-1.5,fit(link,m[1],sum(m)))
      b <- binomial_moments(link,m[2],.5,fit(link,m[2],sum(m)))
      bias <- b$bias-a$bias
      groups[[length(groups)+1L]] <- data.frame(
        link=link,n0=m[1],n1=m[2],separated=1-(1-a$sep)*(1-b$sep),
        method=names(bias),bias=bias,RMSE=sqrt(bias^2+a$variance+b$variance),
        E_leading=b$E/m[2]-a$E/m[1])
    }
  }
  ex <- c(ML=qnorm(.8),fit("probit",10,10)[9,])
  write.csv(data.frame(method=names(ex),estimate=ex), "results/eight_of_ten.csv",row.names=FALSE)
  write.csv(do.call(rbind,intercepts),"results/intercepts.csv",row.names=FALSE)
  write.csv(do.call(rbind,groups),"results/groups.csv",row.names=FALSE)
}
