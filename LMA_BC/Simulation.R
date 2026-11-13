#--------------------------------------------------------------------------------
# Simulation study: Latent moderation analysis
#
# Author: Yang Liu
#
# Last modified: 09/19/2026
#--------------------------------------------------------------------------------

#--------------------------------------------------------------------------------
# load packages and source files
#--------------------------------------------------------------------------------
source("LMA.R")

#--------------------------------------------------------------------------------
# main functions
#--------------------------------------------------------------------------------
# save.data: save simulated data
save.data <- function(
    n, # sample size (int)
    rel, # reliability (character)
    nsim # number of simulations (int)
    ) {
  # initialize
  path <- paste0("./n", n, rel, "/")
  system(paste0("rm -r ", path, " 2>/dev/null"))
  system(paste0("mkdir ", path))
  m <- 15 # total numbers of MVs

  # true parameters
  lambda0 <- c(1, 0.8, 0.8, 0.8, 0.8) # factor loadings per factor
  Lambda0 <- diag(3) %x% lambda0 # factor loading matrix
  # unique vars per factor
  if (rel == "high") {
    sigmasq0 <- c(0.44, 0.66, 0.88, 1.10, 1.32)
  } # high reliability (0.8)
  else if (rel == "med") {
    sigmasq0 <- c(0.76, 1.13, 1.51, 1.89, 2.27)
  } # medium reliability (0.7)
  else if (rel == "low") {
    sigmasq0 <- c(1.18, 1.76, 2.35, 2.94, 3.53)
  } # low reliability (0.6)
  else {
    stop("reliability keyword not supported")
  }
  var.x0 <- c(1, 1) # variances of the two x-side LVs
  cov.x0 <- 0.3 # covariance between the two x-side LVs
  Cov.x0 <- matrix(
    c(var.x0[1], cov.x0, cov.x0, var.x0[2]),
    2, 2
  ) # covariance matrix of x-side LVs
  beta0 <- c(0.4, 0.4, 0.2) # latent regression coefficients
  var.e0 <- 0.5404 # error variance of y-side LV
  var.y0 <- var.e0 +
    beta0[1]^2 * var.x0[1] +
    beta0[2]^2 * var.x0[2] +
    2 * beta0[1] * beta0[2] * cov.x0 +
    beta0[3]^2 * (var.x0[1] * var.x0[2] + cov.x0^2) # variance for y-side LV
  phi0 <- c(cov.x0, beta0) # focal parameters
  nu0 <- c(
    rep(lambda0[-1], 3), rep(sigmasq0, 3),
    var.x0, var.y0
  ) # nuisance parameters

  # main loop
  for (r in seq_len(nsim))
  {
    u <- matrix(rnorm(n * (m + 3)), n, m + 3) # random comp
    dat <- data.gen(u, phi0, nu0) # observed data
    file <- paste0(path, "rep", r, ".csv")
    write.csv(dat, file = file, quote = F, row.names = F)
  }
}

# run.sim: run simulation
run.sim <- function(
    n, # sample size (int)
    rel, # reliability (character)
    reps # replications (int[.])
    ) {
  # initialize
  # general
  path <- paste0("./n", n, rel, "/")
  m <- 15 # total numbers of MVs
  nphi <- 4 # number of focal parameters
  nsim <- length(reps)
  estim.naive <- estim.bc <- matrix(NA, nsim, nphi)
  se.bc <- matrix(NA, nsim, nphi)
  time.bc <- matrix(NA, nsim, 2)

  # bias-corrected FSR
  niter <- 2000 # number of SA iterations
  kept <- (niter %/% 2 + 1):niter # kept cycles in SA
  nrep <- 2000 # number of MC replications to approx SE

  # model definitions
  mod1 <- "f =~ x1 + x2 + x3 + x4 + x5"
  mod2 <- "f =~ x6 + x7 + x8 + x9 + x10"
  mod3 <- "f =~ x11 + x12 + x13 + x14 + x15"

  # additional functions
  # ugen: generate common and unique factors
  ugen <- function() {
    matrix(rnorm(n * (m + 3)), n, m + 3)
  }

  # proj: projection map to avoid invalid parameters
  proj <- function(phi, tol = 1e-6) {
    # initialize
    par <- theta2par(phi, nuh)
    sd.x <- sqrt(par$var.x)
    sd.y <- sqrt(par$var.y)
    scale.x <- prod(sd.x)
    rho.x <- par$cov.x / scale.x

    # transform to xi = (rho.x, rho.xy[1], rho.xy[2], rho.yz).
    # z = prod(lv.x)
    gamma <- par$beta[1:2] * sd.x / sd.y # standardized regression coef
    rho.xy <- gamma + rho.x * rev(gamma) # cor(lv.x, lv.y)
    rho.yz <- par$beta[3] * scale.x * sqrt(1 + rho.x^2) / sd.y # cor(lv.y, z)
    xi <- c(rho.x, rho.xy, rho.yz)

    # skip projection when matrix is PD
    makeCor <- function(xi) {
      matrix(c(
        1, xi[1], xi[2], 0,
        xi[1], 1, xi[3], 0,
        xi[2], xi[3], 1, xi[4],
        0, 0, xi[4], 1
      ), 4, 4)
    }
    Cor.all <- makeCor(xi)
    is.pd <- tryCatch(
      chol(Cor.all - tol * diag(4)),
      error = function(e) NULL
    )
    if (!is.null(is.pd)) {
      return(phi)
    }

    # SCS specification and solution
    # b - A %*% xi = svec(Cor.all - tol * I).
    A <- matrix(0, 10, 4)
    A[cbind(c(2, 3, 6, 9), 1:4)] <- -sqrt(2)
    b <- c(1, 0, 0, 0, 1, 0, 0, 1, 0, 1)
    b[c(1, 5, 8, 10)] <- 1 - tol
    sol <- scs(
      A = A, b = b,
      P = diag(2, 4),
      obj = -2 * xi,
      cone = list(s = 4),
      control = scs_control(
        eps_abs = 0.01 * tol,
        eps_rel = 0.01 * tol,
        max_iters = 1e+4,
        verbose = F
      )
    )

    # transform back to parameters
    Cor.all <- makeCor(sol$x)
    rho.x <- Cor.all[1, 2]
    Rho.x <- Cor.all[1:2, 1:2]
    rho.xy <- Cor.all[1:2, 3]
    rho.yz <- Cor.all[3, 4]
    gamma <- solve(Rho.x, rho.xy)
    cov.x <- rho.x * scale.x
    beta12 <- gamma * sd.y / sd.x
    beta3 <- rho.yz * sd.y / (scale.x * sqrt(1 + rho.x^2))
    c(cov.x, beta12, beta3)
  }

  # ml.nu: estimate nuisance parameters by ML
  ml.nu <- function(mv) {
    fit1 <- tryCatch(cfa(model = mod1, data = mv, meanstructure = F),
      warning = function(w) NULL, error = function(e) NULL
    )
    fit2 <- tryCatch(cfa(model = mod2, data = mv, meanstructure = F),
      warning = function(w) NULL, error = function(e) NULL
    )
    fit3 <- tryCatch(cfa(model = mod3, data = mv, meanstructure = F),
      warning = function(w) NULL, error = function(e) NULL
    )
    if (is.null(fit1) || is.null(fit2) || is.null(fit3)) {
      stop("estimation failed")
    } else {
      param1 <- coef(fit1)
      param2 <- coef(fit2)
      param3 <- coef(fit3)
      nu <- c(
        param1[1:4], param2[1:4], param3[1:4], # loadings
        param1[5:9], param2[5:9], param3[5:9], # unique vars
        param1[10], param2[10], param3[10] # factor vars
      )
      return(nu)
    }
  }

  # main loop
  for (r in reps)
  {
    cat("replication", r, "\n")
    # import data
    file <- paste0(path, "rep", r, ".csv")
    dat <- as.matrix(read.csv(file, header = T))

    # FSR and bias correction
    t0 <- Sys.time()
    nuh <- tryCatch(ml.nu(dat),
      error = function(e) NULL
    ) # estimate nuisance parameters
    if (!is.null(nuh)) {
      # naive FSR
      naive <- tryCatch(fsr(dat, nuh),
        error = function(e) NULL
      ) # naive FSR may fail too (Heywood case)
      if (!is.null(naive)) {
        estim.naive[r, ] <- naive # biased estimate
        # bias correction
        result.bc <- robbins.monro(
          x0 = rep(0, nphi), ghat = bind.eq,
          phih = estim.naive[r, ], nu = nuh,
          ugen = ugen, proj = proj, niter = niter, gain = c(3, 0.6)
        )
        estim.bc[r, ] <-
          colMeans(result.bc$x[kept + 1, ]) # biased-corrected estimate
        t1 <- Sys.time()
        se.bc[r, ] <- calc.se(
          phi = estim.bc[r, ],
          nu = nuh, nu.est = ml.nu,
          aux.est = fsr, ugen = ugen, nrep = nrep,
          eps = 1e-3, blk = rep(1, nphi + length(nuh))
        ) # SE calculation
        t2 <- Sys.time()
      }
      time.bc[r, ] <- c(t1 - t0, t2 - t1) # computation time
    }
  }

  # write result
  file <- paste0("n", n, rel, "-res.rds")
  saveRDS(
    list(
      estim.naive = estim.naive,
      estim.bc = estim.bc,
      se.bc = se.bc,
      time.bc = time.bc
    ),
    file = file
  )
}

#--------------------------------------------------------------------------------
# simulation study
#--------------------------------------------------------------------------------
## data generation
# save.data(n = 450, rel = "high", nsim = 500)
# save.data(n = 450, rel = "med", nsim = 500)
# save.data(n = 450, rel = "low", nsim = 500)
# save.data(n = 150, rel = "high", nsim = 500)
# save.data(n = 150, rel = "med", nsim = 500)
# save.data(n = 150, rel = "low", nsim = 500)
# save.data(n = 50, rel = "high", nsim = 500)
# save.data(n = 50, rel = "med", nsim = 500)
# save.data(n = 50, rel = "low", nsim = 500)

# run simulation
# run.sim(n = 50, rel = "high", reps = 1:500)
# run.sim(n = 150, rel = "high", reps = 1:500)
# run.sim(n = 450, rel = "high", reps = 1:500)
# run.sim(n = 50, rel = "med", reps = 1:500)
# run.sim(n = 150, rel = "med", reps = 1:500)
# run.sim(n = 450, rel = "med", reps = 1:500)
# run.sim(n = 50, rel = "low", reps = 1:500)
# run.sim(n = 150, rel = "low", reps = 1:500)
# run.sim(n = 450, rel = "low", reps = 1:500)
