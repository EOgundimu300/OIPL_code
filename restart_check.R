# Ten more starts on every hundredth fit of the combined penalty. The responses
# are regenerated and reserved random-number streams give the starts.
source("obsinfo_simulation.R")
source("enumeration.R")
source("combined_fit.R")
validate_starts <- function(id) {
  sc <- make_scenarios()[[id]]
  grp <- make_groups(sc$X)
  R <- 1000L*read.csv("archive/simulation_summary.csv")$R_thousands[id]
  ix <- seq(100L,R,100L)
  streams <- make_streams(cfg$seed)[[id]]
  Y <- t(vapply(substreams(streams$prod_resp,R)[ix],function(s) {
    use_stream(s); as.numeric(runif(sc$n)<sc$prob)
  },numeric(sc$n)))
  Z <- t(vapply(substreams(streams$prod_audit,R)[ix],function(s) {
    use_stream(s); rnorm(3*10)
  },numeric(30)))
  a <- c_batch(Y,sc,grp)
  # Recover the objective and slopes from the routine searches.
  ref <- attr(a,"maximum")
  best <- ref
  for(i in 1:10) {
    B <- Z[,3*(i-1)+1:3] * 2
    fit <- c_newton(B,Y,grp,sc$link)
    best <- pmax(fit$q,best)
  }
  data.frame(id,n_audit=length(ix),better=sum(best>ref+1e-7),gain=max(best-ref))
}
a <- commandArgs(TRUE)
cores <- if (length(a) && .Platform$OS.type!="windows") as.integer(a[1]) else 1L
out <- parallel::mclapply(1:16,validate_starts,mc.cores=cores,mc.set.seed=FALSE)
stopifnot(all(vapply(out,is.data.frame,TRUE)))
z <- do.call(rbind,out)
print(z)
write.csv(z,"results/combined_restarts.csv",row.names=FALSE)
