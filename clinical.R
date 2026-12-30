# Probit regression for the endometrial data and the example with multiple maxima.
# Each row is one independent Bernoulli observation.
probit_criterion <- function(X, y) {
  s <- 2 * y - 1
  function(beta, method) {
    eta <- drop(X %*% beta)
    z <- s * eta
    ld <- dnorm(z, log = TRUE)
    lp <- pnorm(z, log.p = TRUE)
    r <- exp(ld - lp)
    sc <- s * r
    result <- function(value, adjustment = 0, V = NULL)
      list(value = value, score = drop(crossprod(X, sc + adjustment)), V = V)
    if (method == "ML") return(result(sum(lp)))
    info <- function(w) crossprod(X, w * X)
    quad <- function(A) rowSums((X %*% A) * X)
    w <- exp(2 * ld - lp - pnorm(-z, log.p = TRUE))
    A <- chol(info(w))
    V <- chol2inv(A)
    h <- quad(V) * w
    if (method == "F") return(result(NA_real_, -eta * h / 2, V))
    li <- 2 * sum(log(diag(A)))
    gi <- h * (-2 * eta - exp(ld - pnorm(eta, log.p = TRUE)) +
                  exp(ld - pnorm(-eta, log.p = TRUE)))
    if (method %in% c("E","Equarter","Eone")) {
      a <- switch(method, Equarter=.25,E=.5,Eone=1)
      return(result(sum(lp) + li*a, gi*a, V))
    }
    j <- r * (r + z)
    dj <- s * (r - (2*r + z) * j)
    A <- chol(info(j))
    H <- chol2inv(A)
    lj <- 2 * sum(log(diag(A)))
    gj <- quad(H) * dj
    if (method == "O") return(result(sum(lp) + lj/2, gj/2, V))
    if (method == "C") return(result(sum(lp) + li - lj/2, gi - gj/2, V))
    if (method == "C2") {
      # L is a function of the original predictor. Both information
      # matrices retain the original trial weights.
      l1 <- pnorm(eta, log.p=TRUE)
      l0 <- pnorm(-eta, log.p=TRUE)
      lambda <- length(y)^(-2)
      return(result(sum(lp) + li - lj/2 + lambda*sum(l1+l0),
                    gi - gj/2 + lambda*(exp(ld-l1)-exp(ld-l0)), V))
    }
    stopifnot(method %in% c("Rn", "Rs", "Rnj", "Rsj"))
    N <- if (startsWith(method, "Rn")) length(y) else sqrt(length(y))
    if (endsWith(method, "j")) { li <- lj; gi <- gj }
    E <- info(sc^2)
    Tval <- sum(H * E)/2
    DT <- -quad(H) * j * sc - quad(H %*% E %*% H) * dj/2
    result(sum(lp) - Tval + li/N, -DT + gi/N, V)
  }
}

jacobian_fd <- function(f, b, h = 2e-5) {
  d <- diag(h, length(b))
  vapply(seq_along(b), function(i) (f(b + d[i, ]) - f(b - d[i, ]))/(2*h),
         numeric(length(f(b))))
}

# Newton refinement of a stationary point, or solution of Firth's equations.
root_fit <- function(score, b, maximum = FALSE) {
  for (it in seq_len(45L)) {
    g <- score(b)
    J <- jacobian_fd(score, b)
    if (max(abs(g)) < 1e-10) break
    step <- solve(J, g, tol = 0)
    t <- 1
    while (t > 1e-9 && sum(score(b - t*step)^2) >= sum(g^2)) t <- t/2
    if (t <= 1e-9) break
    b <- b - t*step
  }
  J <- jacobian_fd(score, b)
  if (max(abs(score(b))) >= 1e-7) return(NULL)
  if (maximum) {
    if (max(eigen((J+t(J))/2, symmetric = TRUE, only.values = TRUE)$values) >= 0)
      return(NULL)
  } else if (min(svd(J, 0, 0)$d) < 1e-6) return(NULL)
  b
}

fit_clinical <- function(f, method, starts, fixed = NULL) {
  full <- function(b) if (is.null(fixed)) b else append(b, fixed, 1L)
  eval_b <- function(b) f(full(b), method)
  score <- function(b) {
    g <- eval_b(b)$score
    if (is.null(fixed)) g else g[-2L]
  }
  candidate <- function(start) {
    objective <- function(b) tryCatch(-eval_b(b)$value, error = function(e) Inf)
    fit <- optim(start, objective, function(b) -score(b), method = "BFGS",
                 control = list(reltol = 1e-12, maxit = 400))
    b <- root_fit(score, fit$par, TRUE)
    if (!is.null(b)) list(coef = b, value = eval_b(b)$value)
  }
  ans <- lapply(seq_len(nrow(starts)), function(i)
    tryCatch(candidate(starts[i, ]), error = function(e) NULL))
  ans <- Filter(Negate(is.null), ans)
  if (!length(ans)) stop("No qualifying maximum for ", method, " at ", fixed)
  ans[[which.max(vapply(ans, function(z) z$value, numeric(1)))]]
}

multiple_maxima <- function() {
  x1 <- c(-1.10,-1.31,-.39,-.57,2.56,.08,-.85,-.72,-.21,-.23,.40,1.30)
  x2 <- c(0,1,1,1,1,0,0,1,0,1,1,1)
  y <- c(0,0,0,0,1,1,0,0,1,0,0,0)
  stopifnot(all(y == (x1 > -.5 + 2.5*x2)))
  f <- probit_criterion(cbind(1, x1, x2), y)
  starts <- rbind(c(1,2,-4.5), c(.6,1.2,-2.7), c(.6,1.2,-2.6),
                  c(2.85,5.37,-11.66), c(2.85,5.37,-14.77), c(2.1,3.96,-9.74))
  methods <- c("E","E","O","Rn","Rn","Rn")
  out <- lapply(seq_along(methods), function(i) {
    k <- methods[i]
    g <- function(b) f(b, k)$score
    b <- root_fit(g, starts[i, ], TRUE)
    stopifnot(!is.null(b))
    data.frame(method = k, intercept = b[1], beta1 = b[2], beta2 = b[3],
               value = f(b, k)$value, max_score = max(abs(g(b))),
               largest_eigenvalue = max(eigen(jacobian_fd(g,b), symmetric=TRUE)$values))
  })
  write.csv(do.call(rbind, out), "results/multiple_maxima.csv", row.names = FALSE)
}

clinical <- function() {
  dat <- read.table("Endometrial.dat", header = TRUE)
  v <- dat$NV
  y <- dat$HG
  stopifnot(length(v) == 79, sum(y) == 30, sum(v) == 13, sum(v*y) == 13)
  W <- scale(dat[c("PI","EH")])
  X <- cbind(1, v, W)
  xx <- c(1, 1, (c(21, .98) - attr(W, "scaled:center")) / attr(W, "scaled:scale"))
  f <- probit_criterion(X, y)
  starts <- unname(rbind(numeric(4), diag(4), -diag(4),
                         as.matrix(expand.grid(rep(list(c(-1,1)),4)))))
  ref <- fit_clinical(probit_criterion(X[v==0,-2], y[v==0]), "ML", matrix(0,1,3))
  cut <- qchisq(.95, 1)/2
  curves <- data.frame(beta = seq(-.5, 20, by = .1))
  rows <- list()
  for (k in c("E","O","C","C2","F","Rs","Rn","Rsj","Rnj","ML","Equarter","Eone")) {
    if (k == "ML") {
      top <- ref$value
      initial <- ref$coef
      est <- Inf
      center <- 5
      half <- NA_real_
      prob <- 1
    } else {
      if (k == "F") {
        roots <- lapply(seq_len(nrow(starts)), function(i)
          tryCatch(root_fit(function(b) f(b, k)$score, starts[i, ]),
                   error = function(e) NULL))
        roots <- Filter(Negate(is.null), roots)
        stopifnot(length(roots) > 0)
        b <- roots[[which.min(vapply(roots, function(r) sum((r-bE)^2), numeric(1)))]]
      } else {
        fit <- fit_clinical(f, k, starts)
        b <- fit$coef
        top <- fit$value
        if (k == "E") bE <- b
        for (q in list(numeric(4), .7*b)) {
          fd <- jacobian_fd(function(z) f(z, k)$value, q)
          stopifnot(max(abs(fd - f(q,k)$score)) < 2e-6)
        }
      }
      initial <- b[-2]
      center <- est <- unname(b[2])
      half <- qnorm(.975)*sqrt(f(b, k)$V[2,2])
      prob <- pnorm(sum(xx*b))
    }
    lo <- hi <- NA_real_
    if (k != "F" && !endsWith(k, "j")) {
      profile <- function(t, extra = FALSE) {
        start <- rbind(initial, ref$coef)
        if (extra) start <- rbind(start, numeric(3), diag(3), -diag(3))
        d <- fit_clinical(f, k, start, t)$value - top
        stopifnot(d < 1e-7)
        d
      }
      target <- function(t) profile(t) + cut
      lo <- uniroot(target, c(-1, center), tol=1e-10)$root
      hi <- if (k == "ML") Inf else uniroot(target, c(center, 20), tol=1e-10)$root
      for (t in c(lo,hi)) if (is.finite(t)) stopifnot(abs(profile(t, TRUE)+cut) < 1e-6)
      curves[[k]] <- vapply(curves$beta, profile, numeric(1))
      # Competing nuisance maxima are possible in the far tail.
      # Follow each end of the grid and compare stationary values pointwise.
      if (k %in% c("E","O","C","C2","Equarter","Eone")) {
        for (idx in list(seq_along(curves$beta),rev(seq_along(curves$beta)))) {
          z <- rbind(initial,ref$coef)
          for (i in idx) {
            fit <- fit_clinical(f,k,z,curves$beta[i])
            curves[[k]][i] <- max(curves[[k]][i],fit$value-top)
            z <- matrix(fit$coef,1L)
          }
        }
      }
      stopifnot(all(diff(curves$beta[curves[[k]] >= -cut]) < .11))
    }
    rows[[k]] <- data.frame(fit=k, estimate=est, Wald_lo=est-half, Wald_hi=est+half,
                            fitted_probability=prob, profile_lo=lo, profile_hi=hi)
    message("Clinical fit ", k, "   ", round(est, 6), "   ", round(lo,6), "   ", round(hi,6))
  }
  write.csv(do.call(rbind, rows), "results/clinical.csv", row.names=FALSE)
  write.csv(curves, "results/curves.csv", row.names=FALSE)
}
