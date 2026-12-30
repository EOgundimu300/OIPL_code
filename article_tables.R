# Arrange the results as in the tables of the article and its Supplementary
# Material. The files in tables/ have the printed rows and precision. All of
# them are computed from the unrounded values in results/.
# E, O and C denote the expected, observed and combined penalties, C2 and C15
# the combined penalty with L/m^2 and L/m^(3/2) added, F the adjusted score,
# and Rn and Rs empirical bias reduction with N = n and N = n^(1/2).
article_tables <- function() {
  read <- csv_read
  d <- function(x,n=2) ifelse(is.na(x),"",sprintf(paste0("%.",n,"f"),round(x,n)+0))
  g <- function(x) ifelse(x>=1000,d(x,0),ifelse(x>=100,d(x,1),d(x)))
  sci <- function(x) {
    k <- floor(log10(x))
    paste0(d(x/10^k),"e",k)
  }

  # Table 1
  x <- read("intro_fits")
  T1a <- data.frame(start=x$start,slope=d(x$slope),p_0=d(x$p_zero,3),p_0.01=d(x$p_middle,3),
    p_1=ifelse(x$failure_one<.001,">0.999",d(x$p_one,3)),Q=d(x$Q))
  x <- read("intro_errors")
  T1b <- data.frame(a=c("0.1","1/6","1/2","1"),zero_bias=d(x$zero_bias),zero_RMSE=d(x$zero_rmse),
    several_bias=d(x$several_bias),several_RMSE=d(x$several_rmse),prob_above_25=sci(x$tail_prob))

  # Table 2. Rows of each block follow the order of (n, eps) in the article.
  x <- subset(read("logistic_moments"),!augment)
  D <- x[is.na(x$a),]
  fit <- lapply(c(.25,.5,1),function(a) x[x$a %in% a,])
  A <- read("logistic_augmented")
  Z <- read("logistic_zero")
  e <- D$eps
  close <- abs(log(e)+D$n/4)<1e-10
  A <- split(A,A$power)
  Z <- split(Z,Z$lambda>0)
  for (b in c(fit,A,Z)) stopifnot(all(b$n==D$n),max(abs(b$eps-e))<1e-14)
  T2 <- data.frame(D$n,ifelse(close,paste0("exp(-",D$n/4,")"),as.character(e)),d(D$se),
    ifelse(close,d(fit[[1]]$mean_error,1),d(fit[[1]]$mean_error)),g(fit[[1]]$rmse),
    d(fit[[2]]$mean_error,3),d(fit[[2]]$mae),g(fit[[2]]$rmse),g(fit[[2]]$rmse_overlap),
    d(fit[[3]]$mean_error,3),d(fit[[3]]$rmse),d(D$rmse),d(A[["2"]]$rmse),d(A[["1.5"]]$rmse),
    d(Z[["FALSE"]]$rmse),d(Z[["TRUE"]]$rmse))
  names(T2) <- c("n","eps","SE","a=1/4 bias","a=1/4 RMSE","a=1/2 bias","a=1/2 MAE","a=1/2 RMSE",
    "a=1/2 RMSE overlap","a=1 bias","a=1 RMSE","P_D RMSE","lambda=n^-2 RMSE","lambda=n^-1.5 RMSE",
    "from zero lambda=0 RMSE","from zero lambda=n^-2 RMSE")

  # Table 3
  x <- read("augmented")
  z <- read("adjusted_zero")
  cases <- unique(x[c("link","n","near","separated")])
  key <- function(q) paste(q$link,q$n)
  stopifnot(nrow(cases)==5L,all(key(z)==key(cases)))
  T3 <- data.frame(method=c("Expected","Observed","Combined","Combined + L/m^2","Combined + L/m^1.5",
                            "Adjusted score","Adjusted from zero","Separation"))
  for (i in 1:5) {
    q <- x[key(x)==key(cases)[i],]
    q <- q[match(c("E","O","C","C2","C15","F"),q$method),]
    s <- cases$separated[i]
    name <- paste(cases$link[i],cases$n[i],sep="_")
    T3[[paste0(name,"_bias")]] <- c(d(q$bias,3),d(z$bias[i],3),if (s<.001) sci(s) else d(s,3))
    T3[[paste0(name,"_RMSE")]] <- c(d(q$RMSE,3),d(z$RMSE[i],3),"")
  }

  # Tables S1 and S2
  x <- read("intercepts")
  pick <- function(k) {
    q <- x[x$method==k,]
    q[order(match(q$link,c("probit","cloglog")),q$eta,q$n),]
  }
  q <- pick("E")
  S1 <- data.frame(link=q$link,eta=q$eta,n=q$n,first_order_ML=d(q$ML_leading,3),first_order_E=d(q$E_leading,3))
  for (k in c("E","O","C","F","Rn","Rs")) S1[[k]] <- d(pick(k)$scaled_bias,3)
  x <- read("groups")
  S2 <- data.frame(method=c("Expected","Observed","Combined","Adjusted score","Empirical N = n",
                            "Empirical N = n^0.5","Separation","First-order bias expected"))
  for (q in split(x,rep(1:4,each=6))) {
    stopifnot(all(q$method==c("E","O","C","F","Rn","Rs")))
    name <- paste(q$link[1],q$n0[1],q$n1[1],sep="_")
    S2[[paste0(name,"_bias")]] <- c(d(q$bias,3),d(q$separated[1],3),d(q$E_leading[1],3))
    S2[[paste0(name,"_RMSE")]] <- c(d(q$RMSE,3),"","")
  }

  # Tables S3 and S4. The rounded summaries of the original run in archive/ give
  # the number of samples and serve as a check.
  s <- read("simulation_summary","archive")
  I <- read("information_simulation")
  C <- read("combined_simulation")
  C2 <- read("added_simulation")
  A <- read("adjusted_contrast")
  k <- read("design")
  for (q in list(I,C,C2,A)) stopifnot(all(q$id==1:16),all(q$n==s$n),all(q$link==s$link),
                                     all(q$R==1000*s$R_thousands))
  stopifnot(all(k$n==s$n),all(k$link==s$link),all(k$scenario==s$setting))
  id <- data.frame(link=s$link,setting=paste0("S",s$setting),n=s$n)
  S3 <- data.frame(id,R_thousands=s$R_thousands,
    bias_E=d(I$biasE100),bias_O=d(I$biasO100),bias_C=d(C$bias100),bias_C2=d(C2$bias100),bias_F=d(A$bias100),
    RMSE_E=d(I$rmseE100,1),RMSE_O=d(I$rmseO100,1),RMSE_C=d(C$RMSE100,1),RMSE_C2=d(C2$RMSE100,1),
    RMSE_F=d(A$RMSE100,1),nD=d(I$nD2,3),nb2=d(k$nB2,3),nZ=d(I$nZH))
  S4 <- data.frame(id,K=d(k$K),L=d(k$L),K_plus_L=d(k$E_prob),K_plus_2L=d(k$O_prob),
    bias_E=d(I$contrast_E_pp),bias_O=d(I$contrast_O_pp),bias_C=d(C$prob_pp),bias_C2=d(C2$prob_pp),
    bias_F=d(A$prob_pp))
  same <- function(x,y) all(as.numeric(x)==y)
  stopifnot(same(S3$bias_E,s$biasE100),same(S3$bias_O,s$biasO100),same(S3$bias_F,s$biasF100),
    same(S3$RMSE_E,s$rmseE100),same(S3$RMSE_O,s$rmseO100),same(S3$RMSE_F,s$rmseF100),
    same(S3$nD,s$nD2),same(S3$nb2,s$nb2),same(S3$nZ,s$nZH),
    same(S4$bias_E,s$contrast_E_pp),same(S4$bias_O,s$contrast_O_pp))

  # Table S5
  x <- read("clinical")
  x <- x[match(c("ML","Equarter","E","Eone","O","C","C2","F","Rn","Rs"),x$fit),]
  S5 <- data.frame(method=c("Maximum likelihood","Expected a = 1/4","Expected a = 1/2","Expected a = 1",
      "Observed a = 1/2","Combined","Combined + L/79^2","Adjusted score","Empirical N = n","Empirical N = n^0.5"),
    estimate=d(x$estimate,3),lower=d(x$profile_lo,3),upper=d(x$profile_hi,3),
    probability=d(x$fitted_probability,4))

  tab <- list(Table1a=T1a,Table1b=T1b,Table2=T2,Table3=T3,TableS1=S1,TableS2=S2,
              TableS3=S3,TableS4=S4,TableS5=S5)
  dir.create("tables",showWarnings=FALSE)
  for (key in names(tab)) write.csv(tab[[key]],file.path("tables",paste0(key,".csv")),
                                    row.names=FALSE,quote=FALSE)
  invisible(tab)
}
