# Checks of the results. Called by run_all.R.
csv_read <- function(name,folder="results") {
  read.csv(file.path(folder,paste0(name,".csv")),stringsAsFactors=FALSE)
}
check_core <- function() {
  # Use individual Bernoulli rows for the empirical score covariance.
  compare <- function(X,y,link,b,k,N,g,value) {
    model <- bp_model(X,y,link=link,lambda=if (k=="C2") N^(-2) else 0)
    if (k=="F") {
      a <- bp_adjscore(model,b)
      stopifnot(a$ok,max(abs(a$U-g))<1e-8)
      return(invisible(NULL))
    }
    criterion <- function(key,a=.5) bp_eval(model,b,key,a,level=1L)
    if (k=="C2") {
      z <- criterion("C")
    } else if (startsWith(k,"R")) {
      z <- criterion(if (endsWith(k,"j")) "Rj" else "Ri",
                     if (startsWith(k,"Rn")) 1/N else 1/sqrt(N))
    } else z <- criterion(k)
    stopifnot(z$ok,max(abs(z$grad-g))<1e-8,abs(z$value-value)<1e-8)
  }
  dat <- read.table("Endometrial.dat",header=TRUE)
  X <- cbind(1,dat$NV,scale(dat[c("PI","EH")]))
  f <- probit_criterion(X,dat$HG)
  for (b in list(c(-.3,1.5,-.28,.42),c(.1,.3,.3,-.8))) {
    for (k in c("ML","E","O","F","C","C2","Rn","Rs","Rnj","Rsj")) {
      a <- f(b,k)
      compare(X,dat$HG,"probit",b,k,nrow(X),a$score,a$value)
    }
  }
  for (link in c("probit","cloglog")) {
    Y <- matrix(c(0,3,5),1)
    B <- matrix(c(-.5,1),1)
    X <- dose_X[rep(1:3,each=6),]
    y <- unlist(lapply(Y,function(v) as.integer(1:6<=v)))
    for (k in c("E","O","C","F","Rn","Rs")) {
      z <- dose_eval(B,Y,6,link,k)
      compare(X,y,link,drop(B),k,nrow(X),drop(z$score),z$value)
      u <- intercept_scores(link_terms(.4,link),4,6,15)
      compare(matrix(1,6,1),c(1,1,1,1,0,0),link,.4,k,15,u$score[,k],u$value[,k])
    }
  }
  message("Criterion values and estimating functions agree with obsinfo_core.R at the test points.")
}

check_results <- function() {
  a <- csv_read("design")
  b <- csv_read("simulation_summary","archive")
  d <- csv_read("simdiag","archive")
  stopifnot(nrow(a)==16,nrow(b)==16,nrow(d)==16,all(a$link==b$link),
    all(a$n==b$n),all(a$scenario==b$setting),
    all(d$link==b$link),all(d$n==b$n),all(d$setting==b$setting),
    all(b$R_thousands==d$R_thousands),sum(b$R_thousands)==892,
    sum(d$multi_F_count)==173,d$multi_F_count[13]==171,
    all(a$K<0 & a$L>0),sum(abs(a$O_prob)<abs(a$E_prob))==12,
    sum(abs(b$contrast_O_pp)<abs(b$contrast_E_pp))==15,
    all(abs(b$biasF100)<pmin(abs(b$biasE100),abs(b$biasO100))),
    all(b$rmseF100<pmin(b$rmseE100,b$rmseO100)))
  for (i in 0:2)
    stopifnot(max(abs(a[[paste0("nB",i)]]-b[[paste0("nb",i)]]))<.00051)
  st <- csv_read("strata","archive")
  stopifnot(sum(st$percent)==100,abs(sum(st$percent*st$mean_error_E)/100-.088)<.001,
            all(st$percent[1:2]==c(d$complete_percent[5],d$quasi_percent[5])))
  message("Design calculations agree with the stored simulation summaries.")
  q <- csv_read("dose_fits")
  t <- csv_read("doses")
  stopifnot(nrow(q)==5080,nrow(t)==24)
  for (i in seq_len(nrow(t))) {
    m <- t$trials_per_dose[i]
    z <- q[q$link==t$link[i] & q$trials_per_dose==m,]
    stopifnot(nrow(z)==(m+1)^3,!anyDuplicated(z[c("y_minus","y_zero","y_plus")]))
    p <- z$mass
    err <- z[[paste0(t$method[i],"_slope")]]-1
    sep <- z$separated
    x <- c(sum(p),sum(p*err),sqrt(sum(p*err^2)),sum(p*sep),sum(p*err*sep))
    ref <- c(1,t$bias[i],t$RMSE[i],t$separated[i],t$separated_contribution[i])
    stopifnot(max(abs(x-ref))<1e-10)
  }
  g <- csv_read("groups")
  stopifnot(nrow(g)==24,nrow(csv_read("intercepts"))==54,
            abs(g$bias[2]-g$bias[1]-.03019623)<1e-7,
            all(round(csv_read("eight_of_ten")$estimate[1:3],3)==c(.842,.783,.800)))
  message("Binomial averages and the 5,080 three-dose fits agree.")
  z <- csv_read("clinical")
  x <- csv_read("curves")
  local_fits <- csv_read("multiple_maxima")
  stopifnot(all(round(local_fits$beta2[1:3],3)==c(-4.571,-2.671,-2.572)),
     all(round(local_fits$value[1:2],5)==c(-1.12891,-1.13089)),
     nrow(x)==206,nrow(z)==12,all(local_fits$max_score<1e-7),
     all(local_fits$largest_eigenvalue<0),
     abs(z$profile_hi[z$fit=="Rn"]-csv_read("profile_check")$NV[3])<1e-6,
     abs(z$profile_hi[z$fit=="Rs"]-6.64309144)<1e-5)
  for (k in c("E","O","C","C2","Rn","Rs","ML","Equarter","Eone")) {
    L <- x[[k]]
    ix <- which(diff(as.integer(2*L>= -qchisq(.95,1)))!=0)
    roots <- unlist(z[z$fit==k,c("profile_lo","profile_hi")])
    roots <- roots[is.finite(roots)]
    stopifnot(max(L)<1e-6,length(ix)==length(roots),
              all(x$beta[ix]<=roots & roots<=x$beta[ix+1L]))
  }
  message("Clinical profiles and interval endpoints agree.")
}

# obsinfo_fit() against the separate programs for the article.
check_interface <- function() {
  near <- function(x,y,tol=1e-6) stopifnot(all(is.finite(x)),max(abs(x-y))<tol)
  dat <- read.table("Endometrial.dat",header=TRUE)
  z <- csv_read("clinical")
  fit <- function(...) coef(obsinfo_fit(HG~NV+PI+EH,data=dat,link="probit",...))[["NV"]]
  for (k in c("E","O","C","F"))
    near(fit(method=if (k=="F") "A" else k),z$estimate[z$fit==k])
  near(fit(method="C",lambda=1/79^2),z$estimate[z$fit=="C2"])
  # Section 1: two local maxima for counts (4,12,16), one estimate with lambda L.
  d <- data.frame(x=c(0,.01,1),y=c(4,12,16))
  f <- function(...) obsinfo_fit(cbind(y,16-y)~x,data=d,...)
  ex <- csv_read("logistic_example")
  a <- f(link="logit",method="E",starts=c(-1,200))
  near(coef(a)[[2]],ex$slope[2],1e-4)
  near(sort(vapply(a$fit$distinct,function(s) s$beta[2],0)/a$scale[2]),ex$slope[1:2],1e-4)
  stopifnot(round(coef(f(link="logit",method="C",lambda=1/48^2,starts=c(-1,200)))[[2]],2)==3.59)
  # The log-log link is the reflection of the complementary log-log link.
  b <- f(link="loglog",method="C",lambda=1/48^2)
  r <- obsinfo_fit(cbind(16-y,y)~x,data=d,link="cloglog",method="C",lambda=1/48^2)
  near(coef(b),-coef(r))
  # Some of the fits behind Table 3.
  q <- csv_read("augmented_fits")
  q <- q[!q$near & q$n==18,]
  for (i in seq(5,nrow(q),by=61)) {
    u <- data.frame(x=-1:1,y=unlist(q[i,c("y1","y2","y3")]))
    for (k in c("C","C2","C15"))
      near(coef(obsinfo_fit(cbind(y,6-y)~x,data=u,link=q$link[i],method="C",
                            lambda=switch(k,C=0,C2=18^(-2),C15=18^(-1.5)))),
           unlist(q[i,paste0(k,c("_intercept","_slope"))]))
  }
  message("obsinfo_fit() agrees with the separate programs for the article.")
}

# Starting values that did not converge. They are discarded, and every sample
# has at least one accepted fit.
report_starts <- function() {
  a <- csv_read("logistic_moments"); b <- csv_read("logistic_augmented")
  k <- csv_read("doses"); m <- csv_read("augmented")
  message("Starts without convergence, discarded: ",sum(a$failed_starts)+sum(b$failed_starts),
    " in the logistic model and ",sum(k$failed_starts)+sum(m$failed_starts,na.rm=TRUE),
    " in the probit and complementary log-log models (columns failed_starts in results/).")
}

# Logistic model at three doses and the simulation comparisons.
check_additions <- function() {
  z <- csv_read("logistic_moments")
  x <- subset(z,n==48 & eps==0.01 & a==0.5 & !augment)
  stopifnot(nrow(z)==38, nrow(x)==1,
    all(round(unlist(x[c("se","rmse","rmse_overlap")]),2)==c(.91,6.17,6.11)),
    round(100*x$fraction_overlap,1)==98.2,round(100*x$upper_success,1)==99.0,
    all(z$overlap>0 & z$overlap<=1),all(z$mae<=z$rmse),
    all(abs(z$rmse[z$augment]-c(.8390548126,3.1799389162))<1e-6))
  ext <- csv_read("logistic_extension")
  stopifnot(all(ext$n==c(72,96)),all(round(ext$mean_error,3)==c(.060,.034)),
            all(round(z$mean_error[which(z$a==.5 & abs(log(z$eps)+z$n/4)<1e-10 & !z$augment)],3)==
                c(.002,.091,.126,.139)),all(z$penalty[is.na(z$a)]=="conjugate"),
            sum(is.na(z$a))==9L)
  ex <- csv_read("logistic_example")
  stopifnot(all(ex$a==c(.5,.5,1,1)), all(ex$selected==c(FALSE,TRUE,TRUE,FALSE)),
    all(round(ex$slope[1:3],2)==c(3.60,204.33,2.90)),
    all(round(ex$value[1:2],2)==c(-21.87,-21.48)), round(ex$prob[1],6)==.000156,
    round(100*ex$mse_term[2]/x$rmse^2,1)==16.7,
    round(x$tail_bias,3)==.164)
  # Zero as the only starting value.
  zero <- csv_read("logistic_zero")
  one <- csv_read("start_comparison")
  stopifnot(nrow(zero)==18L,all(zero$rmse<1.1),
    abs(zero$rmse[zero$n==48 & zero$eps==.01 & zero$lambda==0]-one$rmse)<1e-9)
  # Profile set for counts (4,12,16), at the slopes used in Fig. 1.
  p <- csv_read("dose_profile")
  inside <- p$original>=max(p$original)-qchisq(.95,1)/2
  stopifnot(all(inside[p$slope>=60 & p$slope<=367]),!inside[which.min(abs(p$slope-25))],
            inside[which.min(abs(p$slope-3.6))])
  cfit <- csv_read("combined_simulation")
  a <- csv_read("simulation_summary","archive")
  b <- csv_read("simdiag","archive")
  d <- csv_read("design")
  extra <- csv_read("combined_restarts")
  stopifnot(identical(cfit$id,1:16), all(cfit$n==a$n),
    all(cfit$R==1000*a$R_thousands), all(cfit$setting==paste0("S",a$setting)),
    all(cfit$link==a$link), all(cfit$min_success>=1),
    max(cfit$maxgrad)<2e-8,sum(cfit$multi)==222,
    all(abs(cfit$complete-b$complete_percent)<.00501),
    all(abs(cfit$quasi-b$quasi_percent)<.00501),
    sum(extra$n_audit)==8920, max(extra$gain)<=1e-7, sum(extra$better)==0,
    max(cfit$bias_se100)<.23,max(cfit$RMSE_se100)<.77,max(cfit$prob_se_pp)<.15,
    all(abs(cfit$bias100)<pmin(abs(a$biasE100),abs(a$biasO100))),
    all(abs(cfit$bias100)>abs(a$biasF100)),all(d$L>0 & d$L<abs(d$K)))
  sc <- csv_read("adjusted_contrast")
  stopifnot(nrow(sc)==16L,identical(sc$id,cfit$id),
    all(pmin(abs(sc$prob_pp),abs(cfit$prob_pp)) >
        pmax(abs(a$contrast_E_pp),abs(a$contrast_O_pp))))
  # The same responses with lambda L added to the combined penalty.
  add <- csv_read("added_simulation")
  extra <- csv_read("added_restarts")
  same <- c("id","link","setting","n","R","complete","quasi")
  stopifnot(isTRUE(all.equal(add[same],cfit[same])),max(add$maxgrad)<2e-8,
    all(add$min_success>=1),sum(add$multi)==0,
    sum(extra$n_audit)==8920,max(extra$gain)<=1e-7,sum(extra$better)==0,
    max(add$bias_se100)<.23,max(add$RMSE_se100)<.77,max(add$prob_se_pp)<.15)
  # Monte Carlo standard errors quoted under Tables S3 and S4.
  info <- csv_read("information_simulation")
  stopifnot(max(info$biasE_se100,info$biasO_se100)<.235,max(info$rmseE_se100,info$rmseO_se100)<.775,
    max(info$nD2_se)<.0085,max(info$nZH_se)<.0565,max(info$contrast_E_se_pp,info$contrast_O_se_pp,sc$prob_se_pp)<.155)
  # Signs of the observed information at the points in Appendix S1.
  w <- function(u) {
    pr <- pcauchy(u)
    (1/pi+2*u*pr)/(pi*(1+u^2)^2*pr^2)
  }
  stopifnot(all(sign(9*w(-3*c(0,1,4))+.36*w(.3*c(0,1,4)))==c(1,-1,1)))
  message("Logistic moments, simulation comparisons and the cauchit example agree.")
}

check_augmented <- function() {
  a <- csv_read("augmented")
  f <- csv_read("augmented_fits")
  stopifnot(nrow(f)==9993,nrow(a)==30,max(a$max_score)<1e-7)
  for (i in seq_len(nrow(a))) {
    q <- f[f$link==a$link[i] & f$n==a$n[i] & f$near==a$near[i],]
    stopifnot(nrow(q)==(a$n[i]/3+1)^3,!anyDuplicated(q[c("y1","y2","y3")]))
    err <- q[[paste0(a$method[i],"_slope")]] - if (a$near[i]) qnorm(.9) else 1
    stopifnot(abs(sum(q$mass)-1)<1e-12,abs(sum(q$mass*err)-a$bias[i])<1e-10,
              abs(sqrt(sum(q$mass*err^2))-a$RMSE[i])<1e-10)
  }
  stopifnot(all(round(a$RMSE[3:6],3)==c(3.737,.474,.464,3.729)))
  zero <- csv_read("adjusted_zero")
  stopifnot(all(zero$unresolved==c(0,0,0,0,2)),zero$triples[5]=="2 11 12; 12 11 2")
  orig <- csv_read("logistic_moments")
  aug <- csv_read("logistic_augmented")
  stopifnot(nrow(aug)==18L,all(round(aug$rmse[c(3,8,17)],2)==c(.84,3.18,.82)),
            abs(aug$mean_error[17]+.07343679)<1e-7,orig$tail_mse_share[14]>.99999)
  # Grouping check on the objective including both determinants.
  m <- c(11,9,17)
  Y <- c(2,4,17)
  X <- cbind(1,c(0,.01,1))
  b <- c(-.6,2.1)
  L <- function(X,m,y,link) {
    z <- link_terms(drop(X%*%b),link)
    I <- crossprod(X,m*exp(z$lw)*X)
    J <- crossprod(X,(y*z$w+(m-y)*z$h)*X)
    c(ll=sum(y*z$l1+(m-y)*z$l0), P=log(det(I))-.5*log(det(J)),
      extra=sum(m*(z$l1+z$l0))/sum(m)^2)
  }
  i <- rep(1:3,m)
  y <- unlist(lapply(1:3,function(j) as.integer(seq_len(m[j])<=Y[j])))
  for (link in c("probit","cloglog"))
    stopifnot(max(abs(L(X,m,Y,link)-L(X[i,],rep(1,sum(m)),y,link)))<1e-10)
  message("Additional penalty, trial grouping and all 9,993 count triples verified.")
}

check_opening <- function() {
  f <- csv_read("intro_fits")
  a <- csv_read("intro_errors")
  x <- a[a$a==.5,]
  u <- csv_read("allocation")
  v <- csv_read("allocation_fits")
  m <- subset(csv_read("logistic_moments"),n==48 & eps==.01 & a==.5 & !augment)
  p <- csv_read("eight_of_ten")
  y <- setNames(p$estimate,p$method)
  stopifnot(nrow(x)==1L,nrow(m)==1L,round(diff(f$loglik),2)==4.46,
    round(diff(f$penalty),2)==-4.07,all(round(f$probability,6)==.000156),
    round(x$mse_fraction,3)==.167,round(x$se,2)==.91,round(x$mae,3)==.845,
    round(x$rmse_overlap,2)==6.11,abs(x$several_rmse-m$rmse)<1e-9,
    nrow(v)==1088L,abs(sum(v$mass)-1)<1e-12,round(u$rmse,3)==.843,
    abs(sum((v$slope-log(9))^2*v$mass)-u$rmse^2)<1e-10,
    round(2*y["E"]-y["O"],3)==.765,round(y["C"],3)==.767,round(y["F"],3)==.765)
  invisible(TRUE)
}
