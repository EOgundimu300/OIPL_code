# Regenerate the simulated responses and refit the expected and observed
# penalties (Tables S3 and S4). Rounded results must equal those of the original
# run in archive/simulation_summary.csv.
#   Rscript replay_information.R 4          all scenarios, 4 parallel workers
#   Rscript replay_information.R 1 5 13     scenarios 5 and 13 only
# Completed scenarios are kept in information_runs/. When all 16 are present the
# unrounded results are written to results/information_simulation.csv.
source("obsinfo_simulation.R")
source("enumeration.R")
source("combined_fit.R")
obj <- function(type) function(B,Y,grp,link) {
  f <- group_parts(B,Y,grp[[1]],link); g <- group_parts(B,Y,grp[[2]],link)
  a <- ld_parts(f[[type]],g[[type]])
  u <- f$j$raw; v <- g$j$raw
  h <- cbind(u[,1],0,v[,1],u[,2],v[,2],u[,3]+v[,3])
  list(q=f$ll+g$ll+a$ll/2,
       g=cbind(f$score[,1],g$score[,1],f$score[,2]+g$score[,2])+a$g/2,
       h=h-a$h/2)
}
batch_eo <- function(Y,sc,grp) {
  N <- nrow(Y); b <- sc$beta0
  xb <- c(b[1],b[1]+b[3],b[2])
  z <- make_link(sc$link)$base(drop(sc$X%*%b))
  cv <- drop((Y-rep(sc$prob,each=N))%*%((z$r1+z$r0)*drop(sc$X%*%sc$ref$i_inv[,3])))
  fun <- make_link(sc$link)$prob
  run <- function(type,E=NULL) {
    zero <- matrix(0,N,3)
    init <- matrix(xb,N,3,byrow=TRUE)
    st <- if(type=="i") list(init,zero) else list(E,init,zero)
    if(sc$n<=50) st <- c(st,list(2*init))
    best <- zero; bestval <- rep(-Inf,N)
    dofit <- function(ix,B) {
      if(!length(ix)) return()
      t <- c_newton(B,Y[ix,,drop=FALSE],grp,sc$link,objective=obj(type))
      k <- which(t$q>bestval[ix])
      if(length(k)) {
        best[ix[k],] <<- t$B[k,,drop=FALSE]
        bestval[ix[k]] <<- t$q[k]
      }
    }
    for(k in seq_along(st)) {
      ix <- if(k==1 || sc$n<=50) seq_len(N) else which(!is.finite(bestval))
      dofit(ix,st[[k]][ix,,drop=FALSE])
    }
    if(sc$n<=50 && sc$link=="cloglog") {
      # Tail homogeneous at the right, or an entirely homogeneous group
      hom <- function(g) {
        y <- Y[,g$ii,drop=FALSE]
        a <- rowSums(y)
        (((a==0)|(a==ncol(y))) |
          rowSums(y[,seq_len(ncol(y)-1),drop=FALSE]>y[,2:ncol(y),drop=FALSE])==0)
      }
      ix <- which((hom(grp[[1]])&hom(grp[[2]])) | !is.finite(bestval))
      if(length(ix)) {
        for(b0 in list(c(-4,2,5),c(-6,3,6),c(-1,-1,2),c(-3,1,3),c(-8,1,7),
                       c(-2,2,2),c(-1,2,1),c(-2,0,3),c(-6,4,4),c(-2,1,5))) {
          dofit(ix,matrix(b0,length(ix),3,byrow=TRUE))
        }
      }
    }
    if(sc$link=="cloglog" && sc$n<=50) {
      # Use the original separating direction in both sets of coordinates
      # for completely separated samples. Reuse directions for repeated rows.
      ordered <- function(g) {
        y <- Y[,g$ii,drop=FALSE]
        dd <- y[,2:ncol(y),drop=FALSE]-y[,seq_len(ncol(y)-1),drop=FALSE]
        cbind(rowSums(dd<0)==0,rowSums(dd>0)==0)
      }
      i <- which(rowSums(ordered(grp[[1]])&ordered(grp[[2]]))>0)
      if(length(i)) {
        key <- drop(Y[i,,drop=FALSE]%*%2^(seq_len(sc$n)-1))
        kk <- !duplicated(key)
        ds <- t(vapply(i[kk],function(j) {
          a <- separation_direction(separation_check(sc$X,Y[j,]))
          a/sqrt(sum(a^2))
        },numeric(3)))
        ds <- ds[match(key,key[kk]),,drop=FALSE]
        ds <- cbind(ds[,1],ds[,1]+ds[,3],ds[,2])
        b0 <- best[i,,drop=FALSE]
        len <- sqrt(rowSums(beta_from_groups(b0)^2))
        for(t in list(.5,1,2,4,8,.25*len,.5*len,len,2*len)) {
          dofit(i,b0+t*ds)
          dofit(i,b0-t*ds)
        }
      }
    }
    for(i in which(!is.finite(bestval))) {
      m <- bp_model(sc$X,Y[i,],link=sc$link)
      a <- fit_criterion(m,if(type=="i") "E" else "O",.5,rbind(b,rep(0,3),2*b,diag(3),-diag(3)))$selected$beta
      stopifnot(length(a)==3L)
      best[i,] <- c(a[1],a[1]+a[3],a[2])
    }
    best
  }
  E <- run("i"); O <- run("j",E)
  ep <- function(B) fun(B[,2])-fun(B[,1])-sc$d0
  cbind(E=E[,2]-E[,1]-b[3],O=O[,2]-O[,1]-b[3],cv=cv,pE=ep(E),pO=ep(O))
}
do_scenario <- function(id) {
  file <- sprintf("information_runs/sc%02d.csv",id)
  if (file.exists(file)) return(read.csv(file))
  sc <- make_scenarios()[[id]]; grp <- make_groups(sc$X)
  s <- read.csv("archive/simulation_summary.csv")
  R <- 1000L*s$R_thousands[id]
  streams <- substreams(make_streams(cfg$seed)[[id]]$prod_resp,R)
  Y <- t(vapply(streams,function(s) {
    use_stream(s); as.numeric(runif(sc$n)<sc$prob)
  },numeric(sc$n)))
  ix <- split(seq_len(R),ceiling(seq_len(R)/1000))
  res <- do.call(rbind,lapply(ix,function(ii) batch_eo(Y[ii,,drop=FALSE],sc,grp)))
  E <- res[,"E"]; O <- res[,"O"]; cv <- res[,"cv"]; n <- sc$n
  se <- function(x) sd(x)/sqrt(R)
  rmse_se <- function(e) sd(e^2)/(2*sqrt(R*mean(e^2)))
  v <- c(mean(E-cv)*100,mean(O-cv)*100,100*sqrt(mean(E^2)),100*sqrt(mean(O^2)),
    mean(res[,"pE"])*100,mean(res[,"pO"])*100,n*mean(O-E),n*mean(O-2*E+cv))
  za <- s[id,c("biasE100","biasO100","rmseE100","rmseO100","contrast_E_pp","contrast_O_pp","nD2","nZH")]
  names(v) <- names(za)
  if (!all(round(v,c(2,2,1,1,2,2,3,2))==unlist(za)))
    stop("scenario ",id," differs from archive/simulation_summary.csv")
  z <- data.frame(id,link=sc$link,setting=sc$setting,n=n,R=R,as.list(v),
    biasE_se100=100*se(E-cv),biasO_se100=100*se(O-cv),rmseE_se100=100*rmse_se(E),rmseO_se100=100*rmse_se(O),
    contrast_E_se_pp=100*se(res[,"pE"]),contrast_O_se_pp=100*se(res[,"pO"]),
    nD2_se=n*se(O-E),nZH_se=n*se(O-2*E+cv))
  write.csv(z,file,row.names=FALSE)
  z
}
args <- commandArgs(TRUE)
cores <- if(length(args) && .Platform$OS.type!="windows") as.integer(args[1]) else 1L
jobs <- c(13,16,8,15,7,14,6,12,4,5,11,3,10,2,9,1)
if(length(args)>1) jobs <- as.integer(args[-1])
dir.create("information_runs",showWarnings=FALSE)
v <- parallel::mclapply(jobs,do_scenario,mc.cores=cores,mc.preschedule=FALSE,mc.set.seed=FALSE)
stopifnot(all(vapply(v,is.data.frame,TRUE)))
f <- sprintf("information_runs/sc%02d.csv",1:16)
if (all(file.exists(f))) {
  z <- do.call(rbind,lapply(f,read.csv))
  stopifnot(all(z$id==1:16))
  write.csv(z,"results/information_simulation.csv",row.names=FALSE)
  print(z[1:13],digits=5)
} else print(do.call(rbind,v)[1:13],digits=5)
