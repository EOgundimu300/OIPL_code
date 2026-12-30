# Reproduce the tables and figures from this directory, using the stored
# summaries of the simulation study. The simulation itself is not repeated.
# RStudio: source("run_all.R", chdir=TRUE)   Terminal: Rscript run_all.R
local({
  path <- tryCatch(sys.frame(1L)$ofile, error=function(e) NULL)
  if (is.null(path)) {
    path <- grep("^--file=",commandArgs(FALSE),value=TRUE)
    path <- sub("^--file=","",path)
  }
  if (length(path)==1L && file.exists(path)) {
    old <- setwd(dirname(normalizePath(path)))
    on.exit(setwd(old),add=TRUE)
  }
  if (!file.exists("obsinfo_core.R") || !file.exists("archive/simulation_summary.csv"))
    stop("Run from the folder containing the R files, archive/ and results/.")
  if (!capabilities("cairo")) stop("The figures need an R installation with Cairo support.")
  for (f in c("obsinfo_core","enumeration","doses","clinical","design","profile_check","intro",
              "logistic_moments","logistic_checks","augmented","check_results","article_tables"))
    source(paste0(f,".R"),local=TRUE)
  dir.create("results",showWarnings=FALSE)
  check_core()
  message("Logistic slope errors at three doses")
  z <- logistic_moments()
  stopifnot(nrow(z)==38, all(round(z$rmse[z$augment],2)==c(.84,3.18)),
            round(z$rmse[z$n==48 & z$eps==0.01 & z$a %in% .25],2)==13.23,
            round(z$rmse[z$n==48 & z$eps<.001 & z$a %in% .25],2)==4944.47)
  intro_tables()
  allocation_check()
  logistic_extra()
  zero_moments()
  start_comparison()
  bound <- floor(1000*logistic_bound())/1000
  message("Lower bounds from 100 triples, RMSE > ",bound[1],", or ",bound[2]," given overlap")
  design_results()
  message("Intercept and two-group binomial averages")
  enumeration()
  doses()
  message("Additional penalty and the closely spaced probit doses")
  augmented()
  adjusted_from_zero()
  probit_start_check()
  augmented_grids()
  check_augmented()
  multiple_maxima()
  clinical()
  profile_check()
  # Both figures, saving the curves in Figure 1 as well.
  source("make_figures.R",local=TRUE)
  profile_doses(refit=TRUE)
  check_results()
  check_additions()
  check_opening()
  check_interface()
  report_starts()
  article_tables()
  message("Finished. See results/, tables/, dose_profile.pdf and endometrial_profiles.pdf.")
})
