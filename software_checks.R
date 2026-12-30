# Comparison with the R packages logistf and brglm2 in Section 1. Run after
# run_all.R, in the same directory. All responses are individual trials.
local({
  stopifnot(requireNamespace("logistf",quietly=TRUE),
            requireNamespace("brglm2",quietly=TRUE))
  if (!file.exists("results/logistic_starts.csv")) stop("Run run_all.R first.")
  x <- rep(c(0,.01,1),each=16)
  yfun <- function(y) as.integer(rep(seq_len(16),3)<=rep(y,each=16))
  dat <- data.frame(x=x,y=yfun(c(4,12,16)))
  f <- logistf::logistf(y~x,data=dat)
  print(f$coefficients)
  ci <- unname(c(f$ci.lower[2],f$ci.upper[2]))
  print(ci)
  X <- model.matrix(y~x,dat)
  d <- read.csv("results/logistic_starts.csv")
  Y <- as.matrix(d[,1:3])
  version <- vapply(c("logistf","brglm2"),function(pkg)
    as.character(packageVersion(pkg)),"")
  stopifnot(nrow(Y)==4913,sum(d$mass)>1-1e-12,abs(sum(d$mass)-1)<1e-12)
  out <- lapply(seq_along(version),function(j) {
    pkg <- names(version)[j]
    fit <- function(y) {
      dat$y <- yfun(y)
      if (pkg=="logistf") {
        # Suppress interval calculations only, keeping coefficient defaults.
        z <- logistf::logistf(y~x,data=dat,pl=FALSE)
        stopifnot(isTRUE(z$iter[1] < z$control$maxit))
        unname(coef(z)[2])
      } else {
        z <- brglm2::brglmFit(X,dat$y,family=binomial())
        stopifnot(isTRUE(z$converged))
        unname(z$coefficients[2])
      }
    }
    b <- vapply(seq_len(nrow(Y)),function(i) fit(Y[i,]),0.0)
    stopifnot(all(is.finite(b)))
    data.frame(package=pkg,version=unname(version[j]),triples=length(b),
      slope=b[Y[,1]==4 & Y[,2]==12 & Y[,3]==16],
      rmse=sqrt(sum(d$mass*(b-log(9))^2)),max_abs_slope=max(abs(b)),
      largest_diff=max(abs(b-d$zero_slope)),lower=if(j==1)ci[1] else NA,
      upper=if(j==1)ci[2] else NA)
  })
  a <- do.call(rbind,out)
  print(a,digits=10)
  if(identical(unname(version),c("1.26.1","1.1.1")))
    stopifnot(all(round(a$slope,2)==3.60),all(round(a$rmse,2)==.85),
              all(a$largest_diff<1e-6),
              all(round(ci,2)==c(1.40,8.92)))
  write.csv(a,"results/software_checks.csv",row.names=FALSE)
})
