# Figures 1 and S1. Source this script from the folder containing
# logistic_moments.R and results/. Both PDFs are written to the working
# directory. In RStudio, use the arrows in the Plots pane or call either
# function separately. Setting refit = TRUE also regenerates the
# corresponding CSV files.

.draw_profile <- function(draw, file, width, height, show) {
  if (!capabilities("cairo"))
    stop("The article PDFs require an R installation with Cairo graphics support.")

  # Close only the PDF opened here. Keep the user's graphics device open.
  previous <- dev.cur()
  cairo_pdf(filename = file, width = width, height = height,
            pointsize = 10, family = "serif")
  pdf_id <- dev.cur()
  tryCatch(draw(), finally = {
    dev.off(pdf_id)
    if (previous > 1L && dev.cur() != previous) dev.set(previous)
  })
  message("Saved ", normalizePath(file, winslash = "/"))

  if (show) {
    # Let R choose its usual screen device, including the RStudio Plots pane.
    screens <- c(deviceIsInteractive(), "RStudioGD", "httpgd")
    if (!names(dev.cur()) %in% screens) dev.new()
    old <- par(no.readonly = TRUE)
    on.exit(par(old), add = TRUE)
    par(mfrow = c(1L, 1L), family = "serif", ps = 10)
    draw()
  }
  invisible(NULL)
}

# Figure 1. Both curves are computed on a grid of slopes. The two labelled
# maxima come from illustration() in logistic_moments.R.
profile_doses <- function(file = "dose_profile.pdf", show = interactive(),
                          refit = FALSE) {
  source("logistic_moments.R", local = TRUE)
  if (refit) {
    dir.create("results", showWarnings = FALSE)
    illustration()
  }
  if (!file.exists("results/logistic_example.csv"))
    stop("Run profile_doses(refit = TRUE) to generate results/logistic_example.csv.")
  y <- c(4,12,16)
  x <- c(0,.01,1)
  z <- read.csv("results/logistic_example.csv")
  modes <- z[z$a==.5,]
  b <- sort(unique(c(exp(seq(log(.5),log(500),length.out=441)),modes$slope)))
  prof <- function(b,lambda) {
    fn <- function(a) {
      u <- a+x*b
      w <- 16*dlogis(u)
      D <- .0001*w[1]*w[2]+w[1]*w[3]+.9801*w[2]*w[3]
      sum((y+16*lambda)*plogis(u,log.p=TRUE)+
          (16-y+16*lambda)*plogis(-u,log.p=TRUE))+.5*log(D)
    }
    p <- optimize(fn,c(-9,9),maximum=TRUE,tol=1e-10)
    stopifnot(abs(p$maximum)<8.99,p$objective+1e-8>=max(vapply(-9:9,fn,numeric(1))))
    p$objective
  }
  a <- data.frame(slope=b,original=vapply(b,prof,numeric(1),lambda=0),
                  added=vapply(b,prof,numeric(1),lambda=48^(-2)))
  stopifnot(max(abs(a$original[match(modes$slope,b)]-modes$value))<1e-7)
  if (refit) write.csv(a,"results/dose_profile.csv",row.names=FALSE)
  sol <- logistic_enumerate(48,.01,.5,TRUE,save_fits=TRUE)
  ex <- subset(sol,X1==4 & X2==12 & X3==16)
  stopifnot(nrow(ex)==1,round(ex$slope,2)==3.59,abs(prof(ex$slope,48^(-2))-ex$value)<1e-7)
  if (refit) write.csv(ex,"results/dose_example_augmented.csv",row.names=FALSE)

  draw <- function() {
    par(mar=c(3,3.65,.40,1.03),mgp=c(1.9,.48,0),tcl=-.23,las=1,bty="l",
        xaxs="i",yaxs="i",lend="butt")
    col <- c("#152738","#9B3E19")
    plot(b,a$original,type="n",log="x",ylim=c(-31.3,-20.6),xlim=c(.5,500),
         axes=FALSE,xlab="",ylab="")
    ticks <- c(.5,1,2,5,10,20,50,100,200,500)
    axis(1,at=ticks,labels=as.character(ticks),lwd=.7,cex.axis=.96)
    axis(2,at=seq(-31,-21,by=2),cex.axis=.96,lwd=.7)
    mtext("Slope (logarithmic scale)",1,line=1.75,cex=1.02)
    mtext("Profile criterion",2,line=2.26,las=0,cex=1.02)
    # Figure 1 uses the higher of the two maxima of Firth's criterion.
    abline(h = max(modes$value) - qchisq(0.95, df = 1) / 2,
           col = "grey38", lty = 3, lwd = 1.1)
    lines(b,a$original,col=col[1],lwd=1.9)
    lines(b,a$added,col=col[2],lwd=1.7,lty="52")
    points(modes$slope,modes$value,col=col[1],pch=16,cex=.75)
    text(modes$slope,modes$value+.43,sprintf("%.2f",modes$slope),cex=.96)
  }
  .draw_profile(draw, file, width = 6.2, height = 2.35, show = show)
  invisible(a)
}

# Figure S1. By default read the profiles in results/curves.csv. For a full
# refit from Endometrial.dat, run clinical_figure(refit = TRUE).
clinical_figure <- function(file = "endometrial_profiles.pdf",
                            source_file = "results/curves.csv",
                            show = interactive(), refit = FALSE) {
  if (refit) {
    if (!identical(source_file, "results/curves.csv"))
      stop("For a refit, use the default source_file.")
    dir.create("results", showWarnings = FALSE)
    source("clinical.R", local = TRUE)
    clinical()
  }
  if (!file.exists(source_file))
    stop("Missing ", source_file, ". Run clinical_figure(refit = TRUE) to refit.")
  d <- read.csv(source_file)
  stopifnot(all(c("beta", "ML", "E", "O", "C", "Rs", "Rn") %in% names(d)))

  draw <- function() {
    par(mfrow=c(1,2), mar=c(3.25,3.4,2.15,.65),oma=c(0,.2,0,.2),
        mgp=c(1.65,.37,0),tcl=-.22,las=1,cex=1,bty="l",xaxs="i",yaxs="i")
    pal <- c(ML="#232323",E="#A74717",O="#3A518D",C="#00736B",Rs="#A74717",Rn="#3A518D")
    style <- c(ML="13",E="52",O="5212",C="solid",Rs="52",Rn="5212")
    panel <- function(keys,title,xmax,ticks,ylab) {
      plot(NA,xlim=c(-.25,xmax),ylim=c(-3.05,.155),axes=FALSE,xlab="",ylab="")
      axis(1,at=ticks,lwd=.75,cex.axis=.93)
      axis(2,at=-3:0,lwd=.75,cex.axis=.93)
      title(main=title,adj=0,cex.main=1.08,line=.66)
      if (ylab) mtext("Relative profile criterion",side=2,las=0,line=2,cex=.96)
      mtext(expression("Neovascularization coefficient  "*beta[v]),side=1,line=1.84,cex=1)
      abline(h=-qchisq(.95,1)/2,col="grey52",lwd=.85)
      for (k in keys) lines(d$beta,d[[k]],col=pal[k],lty=style[k],lwd=1.95)
    }
    panel(c("ML","E","O","C"),"(a)  Determinant penalties",5.1,0:5,TRUE)
    panel(c("ML","C","Rs","Rn"),"(b)  Empirical bias reduction",20.15,seq(0,20,4),FALSE)
  }
  .draw_profile(draw, file, width = 7.2, height = 3, show = show)
  invisible(d)
}

# Run both figures when this script is sourced.
profile_doses()
clinical_figure()
