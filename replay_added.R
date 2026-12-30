# Regenerate the simulated responses and fit P* + lambda L (Theorem 4) with
# lambda = n^(-2).
# Run from the directory containing the R files, e.g. Rscript replay_added.R 8
# The optional argument is the number of parallel workers on Unix-like systems.
source("obsinfo_simulation.R")
source("enumeration.R")
source("combined_fit.R")
jobs <- c(16,8,15,7,14,6,13,5,12,4,11,3,10,2,9,1)
args <- commandArgs(TRUE)
cores <- if(length(args)) as.integer(args[1]) else 1L
if (.Platform$OS.type=="windows") cores <- 1L
dir.create("added_runs",showWarnings=FALSE)
one <- function(j) {
  f <- sprintf("added_runs/sc%02d.csv", j)
  if (!file.exists(f)) {
    cat("Fitting scenario", j, "\n")
    a <- tryCatch(c_sim(j,added=TRUE),error=function(e) {message(j," ",conditionMessage(e));stop(e)})
    write.csv(a,f,row.names=FALSE)
  }
  read.csv(f)
}
out <- if (cores>1L) parallel::mclapply(jobs,one,mc.cores=cores,mc.preschedule=FALSE,
                                       mc.set.seed=FALSE) else lapply(jobs,one)
stopifnot(all(vapply(out,is.data.frame,TRUE)))
z <- do.call(rbind,out)
z <- z[order(z$id),]
d <- read.csv("archive/simdiag.csv")
stopifnot(all(z$id==1:16), all(z$R==1000*d$R_thousands), all(z$link==d$link),
  all(z$n==d$n),max(abs(z$complete-d$complete_percent))<.00501,
  max(abs(z$quasi-d$quasi_percent))<.00501,all(z$maxgrad < 2e-8), all(z$min_success>=1))
write.csv(z,"results/added_simulation.csv",row.names=FALSE)
print(z,digits=5)
