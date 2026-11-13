#--------------------------------------------------------------------------------
# Simulation study: MIRT
#
# Author: Yang Liu
#
# Last modified: 09/23/2026
#--------------------------------------------------------------------------------

#--------------------------------------------------------------------------------
# load packages and source files
#--------------------------------------------------------------------------------
source("CatMultivarLatentReg.R")

#--------------------------------------------------------------------------------
# main functions
#--------------------------------------------------------------------------------
# save.data: save simulated data
save.data <- function(
  n,    # sample size (int)
  nsim  # number of simulations (int)
)
{
  # initialize
  path <- paste0("./n", n, '/')
  system( paste0("rm -r ", path, " 2>/dev/null") )
  system( paste0("mkdir ", path) )
  
  # true parameters 
  nitem1 <- 15  # # of items per dimension
  nitem <- nitem1 * 7  # total # of items
  a0 <- seq(0.7, , 0.1, nitem1)  # slopes per factor
  A0 <- diag(7) %x% a0  # slope matrix
  b0 <- c(seq(-0.25, , -0.25, nitem1 %/% 2), 0,
    rev( seq(0.25, , 0.25, nitem1 %/% 2) ) )  # difficulties per factor
  d0 <- - rowSums(A0) * b0  # all intercepts
  Rho.x0 <- diag(5); 
  Rho.x0[lower.tri(Rho.x0)] <- Rho.x0[upper.tri(Rho.x0)] <- 0.3  # cov of x-side LVs
  Beta0 <- matrix(c(0.1, 0.15, 0.2, 0.25, 0.3), 5, 2)  # true regression slopes
  Rho.y0 <- matrix(0.3, 2, 2); diag(Rho.y0) <- 1  # cov for y-side LVs
  Sigma.e0 <- Rho.y0 - crossprod(Beta0, Rho.x0 %*% Beta0)
  phi0 <- par2phi( list(Rho.x = Rho.x0, Sigma.e = Sigma.e0, Beta = Beta0) )  # focal
  nu0 <- c(rep(a0, 7), d0) # nuisance parameters

  # main loop
  for ( r in seq_len(nsim) )
  {
    u <- cbind(
      matrix(rnorm( n * 7 ), n, 7), 
      matrix(runif( n * nitem ), n, nitem)  
    )  # random comp
    dat <- data.gen(u, phi0, nu0)  # observed data
    file <- paste0(path, "rep", r, ".csv")
    write.csv(dat, file = file, quote = F, row.names = F)
  }
}

# run.sim: run simulation
run.sim <- function(
  n,    # sample size (int)
  reps,  # replications (int[.])
  outfile = NULL
)
{
  # initialize
  # general
  path <- paste0("./n", n, '/')
  m1 <- 15  # # of items per dimension
  m <- m1 * 7  # total # of items
  nphi <- 21  # number of focal parameters
  nnu <- 210  # number of nuisance parameters
  npar <- nnu + nphi
  nsim <- length(reps)
  estim.naive <- estim.bc <- matrix(NA, nsim, nphi)
  se.bc <- matrix(NA, nsim, nphi)
  time.bc <- matrix(NA, nsim, 2)

  # bias-corrected FSR
  niter <- 2000  # number of SA iterations
  kept <- (niter %/% 2 + 1):niter  # kept cycles in SA
  nrep <- 2000  # number of MC replications to approx SE
  
  # rectangular quadrature
  nquad <- 61
  qnd <- seq(-6, 6, , nquad)
  qwt <- dnorm(qnd); qwt <- qwt / sum(qwt)

  # additional functions
  # ugen: generate common and unique factors
  ugen <- function()
  {
    cbind( 
      matrix(rnorm(n * 7), n, 7), # for LVs
      matrix(runif(n * m), n, m)  # for MVs
    )
  }
  
  # proj: projection step to avoid invalid parameters
  proj <- function(phi, tol = 1e-6)
  {
    # transform to full correlation
    par <- phi2par(phi)
    Rho.xy <- matrix(0, 7, 7)
    Rho.xy[1:5, 1:5] <- par$Rho.x
    Rho.xy[6:7, 1:5] <- crossprod(par$Beta, par$Rho.x)
    Rho.xy[1:5, 6:7] <- t(Rho.xy[6:7, 1:5])
    Rho.xy[6:7, 6:7] <- Rho.xy[6:7, 1:5] %*% par$Beta + par$Sigma.e
  
    # feasible input is already its own projection
    is.pd <- tryCatch(
      chol( Rho.xy - tol * diag(7) ),
      error = function(e) NULL
    )
    if ( !is.null(is.pd) ) return(phi)
  
    # SCS specification and solution
    # b - A %*% x = svec(X - tol*I)
    indx.diag <- cumsum( c(1, 7:2) )  # indices for diagonals
    indx.off <- (1:28)[-indx.diag]  # indices for off-diagonals
    A <- matrix(0, 28, 21)
    A[cbind(indx.off, 1:21)] <- -sqrt(2)
  
    b <- numeric(28)
    b[indx.diag] <- 1 - tol
  
    # objective: half the squared Frobenius distance, up to a constant
    sol <- scs(
      A = A,
      b = b,
      obj = -2 * Rho.xy[lower.tri(Rho.xy)],
      P = 2 * diag(21),
      cone = list(s = 7),
      control = scs_control(
        eps_abs = 0.01 * tol,
        eps_rel = 0.01 * tol,
        max_iters = 1e+4,
        verbose = F
      )
    )
  
    # recover projected correlation matrix
    Rho.xy <- diag(7)
    Rho.xy[lower.tri(Rho.xy)] <- sol$x
    Rho.xy[upper.tri(Rho.xy)] <- t(Rho.xy)[upper.tri(Rho.xy)]
  
    # back transform
    par$Rho.x <- Rho.xy[1:5, 1:5]
    par$Beta <- solve(par$Rho.x, Rho.xy[1:5, 6:7])
    par$Sigma.e <- Rho.xy[6:7, 6:7] - Rho.xy[6:7, 1:5] %*% par$Beta
  
    # return
    par2phi(par)
  }

  # liml1.nu: one-step limited-info estimator
  liml1.nu <- function(
    mv,     # data set (matrix[n x m])
    start   # starting value (num[2m], with attr "pars" and "hinv")
  )
  {
    # initialize
    m <- ncol(mv)   # total number of items
    m1 <- m %/% 7    # number of items per factor
    nnu <- length(start)  # number of nuisance parameters
  
    # setup the model
    step <- numeric(nnu)
    for (d in 1:7) 
    {
      indx <- (d - 1) * m1 + 1:m1
      a.d <- start[indx]  # slopes
      d.d <- start[m + indx]  # intercepts
      scores <- score.fun(mv[, indx], d.d, a.d)  # score functions
      g <- colSums(scores, na.rm = T)
      #fit <- mirt(mv[, indx], 1, pars = attr(start, "pars")[[d]], 
      #  verbose = F, TOL = NaN)  # not running
      #g <- colSums(estfun.AllModelClass(fit), na.rm = T)  # score function
      step.d <- attr(start, "hinv")[[d]] %*% g  # update per factor
      step[indx] <- step.d[seq(1, 2 * m1 - 1, by = 2)]  # slope updates
      step[m + indx] <- step.d[seq(2, 2 * m1, by = 2)]  # intercept updates
    }
  
    # return
    start + step
  }
  
  # liml.nu: estimate nuisance parameters by factor-by-factor (limited-info) ML
  liml.nu <- function(
    mv  # data set (matrix[n x m])
  )
  {
    # initialize
    m <- ncol(mv)   # total number of items
    m1 <- m %/% 7    # number of items per factor
    fit <- vector("list", 7)
  
    # factor-by-factor fitting
    for (d in 1:7) 
    {
      indx <- (d - 1) * m1 + 1:m1
      fit[[d]] <- mirt(mv[, indx], 1, SE = T, verbose = F)
    }
        
    # check convergence
    if ( any( sapply(fit, function(f) !extract.mirt(f, "converged") ) ) ) 
      stop("estimation failed")
    else 
    {
      # parameter estimates
      Nu <- Reduce( rbind, 
        lapply(fit, function(f) coef(f, simplify = T)$items[, 1:2]) )
      nu <- c(Nu)  
      attr(nu, "pars") <- lapply(fit, mod2values)  # append starting frame as attr
  
      # factor-by-factor ACOV matrices
      attr(nu, "hinv") <- lapply(fit, vcov)
    }
    nu
  }

  # main loop
  for (i in seq_along(reps))
  {
    r <- reps[i]
    cat("replication", r, '\n')

    # import data
    file <- paste0(path, "rep", r, ".csv")
    dat <- as.matrix( read.csv(file, header = T) )

    # FSR and bias correction
    t0 <- Sys.time()
    nuh <- tryCatch(liml.nu(dat),
      error = function(e) NULL)  # estimate nuisance parameters
    if ( !is.null(nuh) )
    {
      # naive FSR
      estim.naive[i, ] <- fsr.sum(dat, nuh)
      # bias correction
      result.bc <- robbins.monro( x0 = rep(0, nphi), ghat = bind.eq, 
        phih = estim.naive[i, ], nu = nuh, aux.est = fsr.sum,
        ugen = ugen, proj = proj, niter = niter, gain = c(3, 0.6) )
      estim.bc[i, ] <- colMeans(result.bc$x[kept + 1, ])  # biased-corrected estimate
      t1 <- Sys.time()
      se.bc[i, ] <- calc.se(phi = estim.bc[i, ], nu = nuh,
        nu.est = liml1.nu, nu.args = list(start = nuh), aux.est = fsr.sum, 
        ugen = ugen, nrep = nrep, eps = 1e-2, 
        blk = rep(1:100, each = 10)[1:npar])  # SE calculation
      t2 <- Sys.time()
      time.bc[i, ] <- c(t1 - t0, t2 - t1)  # computational time
      print(time.bc[i, ])
    }
  }

  # write result
  file <- if (is.null(outfile)) paste0("n", n, '-res.rds') else outfile
  saveRDS(
    list(
      estim.naive = estim.naive,
      estim.bc = estim.bc,
      se.bc = se.bc,
      time.bc = time.bc
    ), file = file
  )
}

#--------------------------------------------------------------------------------
# simulation study
#--------------------------------------------------------------------------------
# rectangular quadrature
nquad <- 61
qnd <- seq(-6, 6, , nquad)
qwt <- dnorm(qnd); qwt <- qwt / sum(qwt)

## data generation
#save.data(n = 1000, nsim = 500)
#save.data(n = 500, nsim = 500)
#save.data(n = 200, nsim = 500)
#save.data(n = 100, nsim = 500)

# run simulation
#run.sim(n = 1000, reps = 1:500)
#run.sim(n = 500, reps = 1:500)
#run.sim(n = 200, reps = 1:500)
#run.sim(n = 100, reps = 1:500)
