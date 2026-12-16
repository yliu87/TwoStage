#-------------------------------------------------------------------------------
# Simulation study: MH-RM estimation of the multidimensional latent regression
#
# Data:  n<n>/rep<r>.csv.
# Output: n<n>-mhrm-res.rds, a list with one entry per replication:
#   phi        point estimates of the 21 focal parameters (named)
#   se         SEs of the 21 focal parameters
#   a, c       item parameter estimates
#   Sigma      LV covariance estimate
#   converged  `converged` indicator of mhrm()
#   max.diff   largest parameter change in the last MH-RM cycle
#   time       point / SE estimation time in seconds
#
#-------------------------------------------------------------------------------

require(Matrix)
require(MASS)

source("MHRM-final.R")

# focal parameters in the order of the last 21 SEs of calc.se():
# off(Phi) column-major, vec(Beta) column-major, off(Psi)
str2vec <- function(Phi, Beta, Psi) {
  c(Phi[lower.tri(Phi)], c(Beta), Psi[lower.tri(Psi)])
}

# names of the focal parameters, matching str2vec()
str.names <- function(dx, dy) {
  lb <- function(d, pre) {
    i <- which(lower.tri(matrix(0, d, d)), arr.ind = TRUE)
    paste0(pre, "[", i[, 1], ",", i[, 2], "]")
  }
  beta <- expand.grid(i = 1:dy, j = 1:dx)
  c(lb(dx, "Phi"), paste0("Beta[", beta$i, ",", beta$j, "]"), lb(dy, "Psi"))
}

# true parameters of the data-generating design
truth.mhrm <- function() {
  a0 <- seq(0.7, , 0.1, 15) # slopes per factor
  b0 <- c(seq(-0.25, , -0.25, 7), 0, rev(seq(0.25, , 0.25, 7)))
  Phi <- matrix(0.3, 5, 5)
  diag(Phi) <- 1
  Beta <- matrix(c(0.1, 0.15, 0.2, 0.25, 0.3), 2, 5, byrow = TRUE)
  Rho.y <- matrix(0.3, 2, 2)
  diag(Rho.y) <- 1
  Psi <- Rho.y - Beta %*% Phi %*% t(Beta)

  list(
    a = rep(a0, 7), c = -rep(a0 * b0, 7), Phi = Phi, Beta = Beta,
    Psi = Psi, phi = str2vec(Phi, Beta, Psi)
  )
}

# suppress the MH-RM / calc.se() progress output
quiet <- function(expr) {
  log <- tempfile()
  sink(log)
  on.exit(
    {
      sink()
      unlink(log)
    },
    add = TRUE
  )
  force(expr)
}

# point and SE estimation for one replication
fit.one <- function(
    n, r,
    d = 7, dx = 5,
    seed = 2026, # replication r uses seed + r
    disper = 0.2, alpha1 = 0.5, alpha2 = 0.5, epsilon = 0.6,
    stage1 = 1000, stage2 = 1000, conv = 1e-4, burn_rm = 10,
    M = 2000, post_burn = 100, thin = burn_rm) {
  # data
  pattern <- as.matrix(read.csv(paste0("n", n, "/rep", r, ".csv")))
  storage.mode(pattern) <- "double"
  m <- ncol(pattern)
  dy <- d - dx

  # starting values, as in the example call (MHRM-final.R)
  a_start <- rep(1, m)
  c_start <- rep(0, m)
  Sigma_start <- matrix(0.2, d, d)
  diag(Sigma_start) <- 1

  set.seed(seed + r)
  Theta_start <- mvrnorm(n, rep(0, d), Sigma_start)

  # point estimation
  t0 <- Sys.time()
  fit <- quiet(mhrm(
    a_start, c_start, Sigma_start, Theta_start, pattern,
    disper, alpha1, alpha2, epsilon, stage1, stage2, conv, burn_rm
  ))
  t1 <- Sys.time()

  # structural parameters
  est <- fit$estimates
  phi <- sigma2str(est$Sigma, dx, dy)

  # SE calculation
  t2 <- Sys.time()
  se <- quiet(calc.se(
    est$a, est$c, est$Sigma, fit$Theta, pattern, disper,
    dx, dy, M, post_burn, thin
  ))
  t3 <- Sys.time()

  phi <- str2vec(phi$Phi, phi$Beta, phi$Psi)
  names(phi) <- str.names(dx, dy)
  nphi <- dx * (dx - 1) / 2 + dx * dy + dy * (dy - 1) / 2 # 21

  list(
    a = est$a, c = est$c, Sigma = est$Sigma,
    phi = phi,
    se = se$se[2 * m + seq_len(nphi)],
    converged = fit$converged,
    max.diff = fit$max_abs_diff,
    time = c(
      point = as.numeric(difftime(t1, t0, units = "secs")),
      se = as.numeric(difftime(t3, t2, units = "secs"))
    )
  )
}


# run the simulation over replications
run.sim <- function(
    n,
    reps = 1:500,
    outfile = paste0("n", n, "-mhrm-res.rds"),
    seed = 2026,
    ...) {
  res <- vector("list", length(reps))
  state <- function(k) {
    list(
      n = n, reps = reps, seed = seed,
      res = res[seq_len(k)], truth = truth.mhrm()
    )
  }
  t0 <- Sys.time()

  for (i in seq_along(reps))
  {
    res[i] <- list(tryCatch(fit.one(n, reps[i], seed = seed, ...),
      error = function(e) NULL
    ))
    r <- res[[i]]

    cat(sprintf(
      "[%s] %d/%d (rep %d) %s | %.1f min elapsed\n",
      format(Sys.time(), "%H:%M:%S"), i, length(reps), reps[i],
      if (is.null(r)) {
        "failed"
      } else {
        sprintf("point %.0fs, se %.0fs", r$time[1], r$time[2])
      },
      as.numeric(difftime(Sys.time(), t0, units = "mins"))
    ))

    saveRDS(state(i), outfile)
  }

  out <- state(length(reps))
  saveRDS(out, outfile)
  invisible(out)
}


#-------------------------------------------------------------------------------
# command line:  Rscript MHRM-Simulation.R <n> <reps> [outfile]
#-------------------------------------------------------------------------------
if (sys.nframe() == 0) {
  arg <- commandArgs(trailingOnly = TRUE)
  if (length(arg)) {
    n <- as.integer(arg[1])
    run.sim(
      n = n, reps = eval(parse(text = arg[2])),
      outfile = if (length(arg) >= 3) arg[3] else paste0("n", n, "-mhrm-res.rds")
    )
  }
}
