# Run from the repository root with Rscript test_interface.R.
# These tests use no stored results or optional packages.
source("obsinfo_core.R")
local({
  close_to <- function(x,y,tol=1e-6)
    stopifnot(length(x)==length(y), all(is.finite(x)), max(abs(x-y))<tol)
  rejects <- function(expr, message) {
    z <- tryCatch({force(expr); NULL}, error=conditionMessage)
    stopifnot(is.character(z), grepl(message,z,fixed=TRUE))
  }
  links <- c("logit","probit","cloglog","loglog")

  # One covariate pattern, including the two separated samples.
  for (y in c(0,3,5)) {
    dat <- data.frame(y=y)
    for (method in c("E","O","C")) {
      f <- obsinfo_fit(cbind(y,5-y)~1,dat,link="logit",method=method)
      close_to(coef(f),log((y+.5)/(5.5-y)))
      stopifnot(ncol(f$starts)==1L)
    }
    for (k in links) {
      f <- obsinfo_fit(cbind(y,5-y)~1,dat,link=k,method="C",lambda=5^(-2))
      ci <- confint(f)
      stopifnot(f$resolved, all(attr(ci,"status")=="resolved"),
                ci[1] < coef(f), ci[2] > coef(f))
      # Check each endpoint using the general matrix implementation.
      for (b in ci) {
        q <- bp_eval(f$model,b,"C",level=0L)$value
        close_to(2*(f$value-q),qchisq(.95,1),2e-6)
      }
    }
  }

  # Grouping must leave both determinants and the extra likelihood term unchanged.
  d <- data.frame(x=c(-1,-.4,.3,1),m=c(8,4,12,7),y=c(1,2,6,6))
  b <- data.frame(x=rep(d$x,d$m),y=as.integer(sequence(d$m)<=rep(d$y,d$m)))
  for (k in links) for (lam in c(0,sum(d$m)^(-2))) {
    f <- obsinfo_fit(cbind(y,m-y)~x,d,link=k,method="C",lambda=lam)
    g <- obsinfo_fit(y~x,b,link=k,method="C",lambda=lam)
    close_to(coef(f),coef(g))
    close_to(f$value,g$value)
  }
  rejects(obsinfo_fit(cbind(y,m-y)~x+offset(x),d),"offset")
  rejects(obsinfo_fit(cbind(y,m-y)~x,rbind(d,data.frame(x=2,m=0,y=-1))),"nonnegative")
  rejects(obsinfo_fit(cbind(y,m-y)~x,d,method="C",a=-.5),"positive")
  rejects(obsinfo_fit(cbind(y,m-y)~x,d,link="cauchit",method="C"),"cauchit")
  rejects(obsinfo_fit(cbind(y,m-y)~x,d,method="A",lambda=.01),"adjusted score")

  # Prediction must use the coding under which the coefficients were estimated.
  old <- options(contrasts=c("contr.treatment","contr.poly"))
  on.exit(options(old),add=TRUE)
  d$group <- factor(c("a","b","a","b"))
  f <- obsinfo_fit(cbind(y,m-y)~x+group,d,link="logit",method="C")
  options(contrasts=c("contr.sum","contr.poly"))
  close_to(predict(f,d),predict(f),1e-10)
  message("Model interface checks passed.")
})
