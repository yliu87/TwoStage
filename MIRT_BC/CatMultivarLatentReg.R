#--------------------------------------------------------------------------------
# Multivariate latent regression with categorical predictors
#
# Author: Yang Liu
#
# Last modified: 10/02/2026
#--------------------------------------------------------------------------------

#--------------------------------------------------------------------------------
# load packages and source files
#--------------------------------------------------------------------------------
require(mirt)
require(mvnfast)
require(numDeriv)
require(scs)
source("StochApprox.R")  # stochastic approximation

#--------------------------------------------------------------------------------
# data generation
#--------------------------------------------------------------------------------
# par2phi: obtain focal parameter vector from a list
par2phi <- function(
  phi.list   # list(Rho.x, Sigma.e, Beta)
)
{
  c(
    phi.list$Rho.x[lower.tri(phi.list$Rho.x)],  # lower-tri of Rho.x
    phi.list$Sigma.e[lower.tri(phi.list$Sigma.e)],  # lower-tri of Sigma.e
    c(phi.list$Beta)  # vectorized Beta
  )
}

# nu2par: obtain parameter list from nuisance parameters nu
nu2par <- function(
  nu    # nuisance parameters (num[2m])
)
{
  # initialize
  m <- length(nu) %/% 2  # total # of MVs
  m1 <- m %/% 7   # # of MVs per factor
  ret <- list()

  # item slopes
  ret$A <- diag(7) %x% rep(1, m1)
  ret$A[ret$A == 1] <- nu[1:m]

  # item intercepts
  ret$d <- nu[m + 1:m]

  ret
}

# phi2par: obtain parameter list from focal parameters phi
phi2par <- function(
  phi    # focal parameters (num[21])
)
{
  # initialize
  ret <- list()

  # x-side LV correlation matrix
  ret$Rho.x <- diag(5)
  ret$Rho.x[lower.tri(ret$Rho.x)] <- phi[1:10]  # first 10 parameters
  ret$Rho.x[upper.tri(ret$Rho.x)] <- t(ret$Rho.x)[upper.tri(ret$Rho.x)]  # symm

  # standardized latent regression paths
  ret$Beta <- matrix(phi[12:21], 5, 2)

  # y-side LV residual correlation matrix
  ret$Sigma.e <- matrix(0, 2, 2)
  ret$Sigma.e[lower.tri(ret$Sigma.e)] <- phi[11]  # next parameter
  ret$Sigma.e[upper.tri(ret$Sigma.e)] <- t(ret$Sigma.e)[upper.tri(ret$Sigma.e)]  # symm
  diag(ret$Sigma.e) <- 1 - apply(ret$Beta, 2, 
    function(b) sum( b * (ret$Rho.x %*% b) ) )

  ret
}

# theta2par: obtain parameter list from (theta, nu)
theta2par <- function(
  phi,  # focal parameters (num[21])
  nu    # nuisance parameters (num[2m])
)
{
  list.nu <- nu2par(nu)  # nuisance
  phi.list <- phi2par(phi)  # focal
  c(list.nu, phi.list)
}

# data.gen: data generating equation
data.gen <- function(
  u,       # std normal & uniform random components (num[n x (m + 7)])
  phi,     # focal parameters (num[21])
  nu       # nuisance parameters (num[2m])
)
{
  # initialize
  m <- ncol(u) - 7  # number of MVs
  par <- theta2par(phi, nu)  # parameters

  # latent regression: u[, 1:7] are N(0, 1) variates
  sqrt.Rho.x <- chol(par$Rho.x)  # upper Cholesky factor for Rho.x
  lv.x <- u[, 1:5] %*% sqrt.Rho.x  # x-side LVs
  sqrt.Sigma.e <- chol(par$Sigma.e)  # upper Cholesky factor for Sigma.e
  lv.y <- lv.x %*% par$Beta + u[, 6:7] %*% sqrt.Sigma.e  # y-side LV

  # generate MVs  
  lin.pred <- tcrossprod( cbind(1, lv.x, lv.y), 
    cbind(par$d, par$A) )  # linear predictor
  pr <- plogis(lin.pred)  # probability correct
  mv <- 1 - (u[, -(1:7)] - pr > 0)  # item responses
  colnames(mv) <- paste0('x', 1:m)
  mv
}

#--------------------------------------------------------------------------------
# IRT related calculation
#--------------------------------------------------------------------------------
# eap: compute 1-dim EAP scores
eap <- function(
  mv,   # data set (matrix[n x m])
  d,    # item intercepts (num[m])
  a     # item slopes (num[m])
)
{
  lin.pred <- tcrossprod( cbind(1, qnd), cbind(d, a) )  # linear predictor
  logp <- plogis(lin.pred, log = T)  # log(pr correct) (num[61 x m])
  logq <- plogis(lin.pred, log = T, lower.tail = F)  # log(pr wrong) (num[61 x m])
  cloglik <- tcrossprod( mv, logp ) + tcrossprod( 1 - mv, logq )
  clik <- exp(cloglik)  # conditional likelihood
  ( clik %*% (qnd * qwt) ) / (clik %*% qwt)
}

# score.fun: compute sample score functions for 1-dim 2PL model
score.fun <- function(
  mv,   # data set (matrix[n x m])
  d,    # item intercepts (num[m])
  a     # item slopes (num[m])
)
{
  # initialize
  n <- nrow(mv)  # number of observations
  m <- ncol(mv)  # number of items
  
  # conditional probabilities
  lin.pred <- tcrossprod( cbind(1, qnd), cbind(d, a) )
  logp <- plogis(lin.pred, log = T)  # log probability correct
  logq <- plogis(lin.pred, log = T, lower.tail = FALSE) # log probability wrong
  P <- exp(logp)  # probability correct
  
  # posterior probabilities
  cloglik <- tcrossprod(mv, logp) + tcrossprod(1 - mv, logq)
  clik <- exp(cloglik)  # conditional likelihood
  jlik <- sweep(clik, 2, qwt, `*`)  # joint likelihood
  post <- jlik / rowSums(jlik)  # normalize
  
  # analytical gradients
  eap <- c(post %*% qnd)  # EAP scores
  grad.d <- mv - post %*% P  # grad w/r.t. intercepts
  grad.a <- mv * eap - post %*% (P * qnd)  # grad w/r.t. slopes
  
  # reorder to match mirt's ordering
  grad <- matrix(0, nrow = n, ncol = 2 * m)
  grad[, seq(1, 2 * m - 1, by = 2)] <- grad.a
  grad[, seq(2, 2 * m, by = 2)] <- grad.d
  grad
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
    
    ## individual score matrix and sample Hessian matrix
    #S.list <- lapply(fit, estfun.AllModelClass)
    #V.list <- lapply(fit, vcov) 
    #    
    ## compute sandwich form ACOV matrix
    #SV.list <- mapply(function(S, V) S %*% V, 
    #  S.list, V.list, SIMPLIFY = F)  # per-factor multiplication
    #SV <- do.call(cbind, SV.list) # columnwise concatenation
    #Acov <- crossprod(SV)  # sandwich-form ACOV matrix
    #    
    ## reordering
    #indx.a <- seq(1, 2 * m - 1, by = 2)  # indices for slopes in mirt
    #indx.d <- seq(2, 2 * m, by = 2)  # indices for intercepts in mirt      
    #indx <- c(indx.a, indx.d)  # match the parameter order
    #attr(nu, "vcov") <- Acov[indx, indx]  # append ACOV matrix as attr
  }
  nu
}

#--------------------------------------------------------------------------------
# factor score regression
#--------------------------------------------------------------------------------
# bind.eq: binding equation
bind.eq <- function(
  u,               # std normal common and unique factors (num[n x (m + 7)])
  phi,             # focal parameters (num[21])
  phih,            # estimated parameters (num[21])
  nu,              # nuisance parameters (num[2m])
  aux.est,         # aux estim (num[nphi] = function(num[n x m], num[nnu]))
  aux.args = NULL  # additional arguments for aux.est
)
{
  dat.sim <- data.gen(u, phi, nu)  # simulated data
  phih.sim <- do.call( aux.est, 
    args = c(list(mv = dat.sim, nu = nu), aux.args) )   # auxiliary estimator
  phih.sim - phih
}

# fsr.sum: factor score regression with summed scores
fsr.sum <- function(
  mv,  # data set (matrix)
  nu   # nuisance parameters (num[2m - 1])
)
{
  # initialize
  n <- nrow(mv)  # number of observations
  m <- ncol(mv)  # number of items
  m1 <- m %/% 7  # number of items per factor
  aux <- list()  # list of auxiliary estimator

  # calculate
  sco <- matrix(NA, n, 7)
  for (d in 1:7)
  {
    indx <- (d - 1) * m1 + 1:m1  # item indices
    sco[, d] <- rowSums(mv[, indx])  # summed score per factor
  }
  Gamma <- cov(sco) + diag( rep(1e-6, 7) )  # ridge-adjusted cov matrix of all scores
  Rho <- cov2cor(Gamma)  # ridge-adjusted corr matrix of all scores
  aux$Rho.x <- Rho[1:5, 1:5]
  aux$Beta <- solve( aux$Rho.x, Rho[1:5, 6:7])  # std regression coef
  Rho.y <- Rho[6:7, 6:7]  # sample corr of x-scores
  aux$Sigma.e <- Rho.y - 
    crossprod(aux$Beta, aux$Rho.x %*% aux$Beta)  # residual covariance
  par2phi(aux)
}

# fsr.eap: factor score regression with EAP scores
fsr.eap <- function(
  mv,  # data set (matrix)
  nu   # nuisance parameters (num[2m - 1])
)
{
  # initialize
  n <- nrow(mv)  # number of observations
  m <- ncol(mv)  # number of items
  m1 <- m %/% 8  # number of items per factor
  aux <- list()  # list of auxiliary estimator

  # calculate
  list.nu <- nu2par(nu)  # parameters
  sco <- matrix(NA, n, 8)
  for (d in 1:8)
  {
    indx <- (d - 1) * m1 + 1:m1  # item indices
    sco[, d] <- eap(mv[, indx], list.nu$d[indx], list.nu$A[indx, d])  # EAP scores
  }
  Gamma <- cov(sco) + diag( rep(1e-6, 7) )  # ridge-adjusted cov matrix of all scores
  Rho <- cov2cor(Gamma)  # ridge-adjusted corr matrix of all scores
  aux$Rho.x <- Rho[1:5, 1:5]
  aux$Beta <- solve( aux$Rho.x, Rho[1:5, 6:7])  # std regression coef
  Rho.y <- Rho[6:7, 6:7]  # sample corr of x-scores
  aux$Sigma.e <- Rho.y - 
    crossprod(aux$Beta, aux$Rho.x %*% aux$Beta)  # residual covariance
  par2phi(aux)
}

#--------------------------------------------------------------------------------
# SE calculation
#--------------------------------------------------------------------------------
# calc.se: compute SEs for bias corrected estimates (simultaneous perturbation)
calc.se <- function(
  phi,              # focal parameters (num[21])
  nu,               # nuisance parameter estimates (num[nnu=2m])
  nu.est,           # estimator for nu (nu = function(mv))
  aux.est,          # auxiliary estimator (phi = function(mv, nu))
  nu.args = NULL,   # additional arguments for nu.est
  aux.args = NULL,  # additional arguments for aux.est
  ugen,             # generating function for u (num[n x (m + 8)] = function())
  nrep,             # number of replications in MC approx (int)
  eps,              # FD perturbation (num)
  blk               # FD block indicators (int[npar] w/ values 1:npar)
)
{
  # initialize
  nnu <- length(nu)  # number of nuisance parameters
  nphi <- length(phi)  # number of focal parameters
  npar <- nnu + nphi  # total number of parameters
  nblk <- max(blk)  # number of blocks

  # simulation loop
  estim <- matrix(NA, nrep, npar)  # placeholder initial estimates  
  J.estim <- array( NA, c(nphi, npar, nrep) )  # SP Jacobian estimates
  for ( r in seq_len(nrep) )
  {
    # generate u
    cat("\rSE estimation rep ", r, sep = '')
    u <- ugen()

    # nuisance estimates and initial focal estimates
    dat.sim <- data.gen(u, phi, nu)
    do.call( nu.est, args = c(list(mv = dat.sim), nu.args) )
    nuh <- tryCatch(
      do.call( nu.est, args = c(list(mv = dat.sim), nu.args) ), 
      error = function(e) NULL)
    if ( is.null(nuh) ) next   # in case nu.est fails
    phih <- tryCatch(
      do.call( aux.est, args = c(list(mv = dat.sim, nu = nuh), aux.args) ), 
      error = function(e) NULL)
    if ( is.null(phih) ) next   # in case aux.est fails
    estim[r, ] <- c(phih, nuh)

    # blockwise simultaneous perturbation Jacobian estimates
    D <- matrix(0, npar, nblk)
    D[cbind(1:npar, blk)] <- eps * 
      (2 * rbinom(npar, 1, 0.5) - 1)  # perturbation
    for (b in 1:nblk)
    {
      phi.p <- phi + D[1:nphi, b]  # focal (+)
      phi.m <- phi - D[1:nphi, b]  # focal (-)
      nu.p <- nu + D[nphi + 1:nnu, b]  # nuisance (+)
      nu.m <- nu - D[nphi + 1:nnu, b]  # nuisance (-)
      dat.sim.p <- data.gen(u, phi.p, nu.p)  # data w/ smoothing (+)
      dat.sim.m <- data.gen(u, phi.m, nu.m)  # data w/ smoothing (-)
      phih.p <- tryCatch(
        do.call(aux.est, args = c(list(mv = dat.sim.p, nu = nu.p), aux.args)), 
        error = function(e) NULL)  # auxiliary estimates (+)
      phih.m <- tryCatch(
        do.call(aux.est, args = c(list(mv = dat.sim.m, nu = nu.m), aux.args)), 
        error = function(e) NULL)  # auxiliary estimates (-)
      if ( !is.null(phih.p) && !is.null(phih.m) )  # in case estimation fails
      {
        w <- which(blk == b)
        J.estim[, w, r] <- outer(0.5 * (phih.p - phih.m), D[w, b], `/`)
      }
    }
  }
  cat('\n')

  # SE calculation
  ACM.naive <- cov(estim, use = "complete.obs")  # ACM of nuisance + init
  J <- rowMeans(J.estim, dims = 2, na.rm = T)  # Jacobian
  Delta <- solve( J[, 1:nphi], cbind(diag(nphi), -J[, nphi + 1:nnu]) )
  ACM.bc <- Delta %*% tcrossprod(ACM.naive, Delta)
  sqrt( diag(ACM.bc) )
}

# boot.se: parametric bootstrap
boot.se <- function(
  phi,              # focal parameters (num[21])
  nu,               # nuisance parameter estimates (num[nnu=2m])
  nu.est,           # estimator for nu (nu = function(mv))
  aux.est,          # auxiliary estimator (phi = function(mv, nu))
  nu.args = NULL,   # additional arguments for nu.est
  aux.args = NULL,  # additional arguments for aux.est
  ugen,             # generating function for u (num[n x (m + 8)] = function())
  proj,             # projection map (num[p] = function(num[p]))
  nrep,             # number of replications in MC approx (int)
  niter,            # number of SA iterations (int)
  kept,             # kept cycles (int[])
  gain              # gain constants (num[2])
)
{
  # initialize
  nnu <- length(nu)  # number of nuisance parameters
  nphi <- length(phi)  # number of focal parameters
  npar <- nnu + nphi  # total number of parameters

  # resample loop
  estim.bc <- matrix(NA, nrep, nphi)
  for ( r in seq_len(nrep) )
  {
    # generate u
    cat("\rSE estimation rep ", r, sep = '')
    u <- ugen()

    # nuisance estimates and initial focal estimates
    dat.sim <- data.gen(u, phi, nu)
    nuh <- tryCatch(
      do.call( nu.est, args = c(list(mv = dat.sim), nu.args) ), 
      error = function(e) NULL)
    if ( is.null(nuh) ) next   # in case nu.est fails
    phih <- tryCatch(
      do.call( aux.est, args = c(list(mv = dat.sim, nu = nuh), aux.args) ), 
      error = function(e) NULL)
    if ( is.null(phih) ) next   # in case aux.est fails

    # run the bias-correction algorithm
    result.bc <- robbins.monro(x0 = phih, ghat = bind.eq, 
      phih = phih, nu = nuh, aux.est = aux.est, aux.args = aux.args,
      ugen = ugen, proj = proj, niter = niter, gain = gain)
    estim.bc[r, ] <- colMeans(result.bc$x[kept + 1, ])  # biased-corrected estimate
  }
  cat('\n')

  # SE calculation
  ACM.bc <- cov(estim.bc, use = "complete.obs")
  sqrt( diag(ACM.bc) )
}

##--------------------------------------------------------------------------------
## pilot simulation
##--------------------------------------------------------------------------------
## initialize
#set.seed(787)
#nobsn <- 500  # sample size
#nitem1 <- 15  # # of items per dimension
#nitem <- nitem1 * 7  # total # of items
#
## true parameters 
#a0 <- seq(0.7, , 0.1, nitem1)  # slopes per factor
#A0 <- diag(7) %x% a0  # slope matrix
#b0 <- c(seq(-0.25, , -0.25, nitem1 %/% 2), 0,
#  rev( seq(0.25, , 0.25, nitem1 %/% 2) ) )  # difficulties per factor
#d0 <- - rowSums(A0) * b0  # all intercepts
#Rho.x0 <- diag(5); 
#Rho.x0[lower.tri(Rho.x0)] <- Rho.x0[upper.tri(Rho.x0)] <- 0.3  # cov of x-side LVs
#Beta0 <- matrix(c(0.1, 0.15, 0.2, 0.25, 0.3), 5, 2)  # true regression slopes
#Rho.y0 <- matrix(0.3, 2, 2); diag(Rho.y0) <- 1  # cov for y-side LVs
#Sigma.e0 <- Rho.y0 - crossprod(Beta0, Rho.x0 %*% Beta0)
#phi0 <- par2phi( list(Rho.x = Rho.x0, Sigma.e = Sigma.e0, Beta = Beta0) )  # focal
#nu0 <- c(rep(a0, 7), d0) # nuisance parameters
#nphi <- length(phi0)  # number of focal parameters
#nnu <- length(nu0)  # number of nuisance parameters
#npar <- nnu + nphi  # number of total parameters
#niter <- 2000  # number of SA iterations
#kept <- (niter %/% 2 + 1):niter  # kept cycles in SA
#nrep <- 2000  # number of replications in SE calculation
#nsim <- 500  # number of simulations
#
## rectangular quadrature
#nquad <- 61
#qnd <- seq(-6, 6, , nquad)
#qwt <- dnorm(qnd); qwt <- qwt / sum(qwt)
### Gauss quadrature
##nquad <- 49
##quad <- gaussHermiteData(nquad)
##quad$x <- quad$x * sqrt(2)
##quad$w <- quad$w / sqrt(pi)
##prior <- function(Theta, Etable) quad$w
#
## additional functions
## ugen: generate common and unique factors
#ugen <- function()
#{
#  cbind( 
#    matrix(rnorm(nobsn * 7), nobsn, 7),     # for LVs
#    matrix(runif(nobsn * nitem), nobsn, nitem)  # for MVs
#  )
#}
#
## proj: projection step to avoid invalid parameters
#proj <- function(phi, tol = 1e-6)
#{
#  # transform to full correlation
#  par <- phi2par(phi)
#  Rho.xy <- matrix(0, 7, 7)
#  Rho.xy[1:5, 1:5] <- par$Rho.x
#  Rho.xy[6:7, 1:5] <- crossprod(par$Beta, par$Rho.x)
#  Rho.xy[1:5, 6:7] <- t(Rho.xy[6:7, 1:5])
#  Rho.xy[6:7, 6:7] <- Rho.xy[6:7, 1:5] %*% par$Beta + par$Sigma.e
#
#  # feasible input is already its own projection
#  is.pd <- tryCatch(
#    chol( Rho.xy - tol * diag(7) ),
#    error = function(e) NULL
#  )
#  if ( !is.null(is.pd) ) return(phi)
#
#  # SCS specification and solution
#  # b - A %*% x = svec(X - tol*I)
#  indx.diag <- cumsum( c(1, 7:2) )  # indices for diagonals
#  indx.off <- (1:28)[-indx.diag]  # indices for off-diagonals
#  A <- matrix(0, 28, 21)
#  A[cbind(indx.off, 1:21)] <- -sqrt(2)
#
#  b <- numeric(28)
#  b[indx.diag] <- 1 - tol
#
#  # objective: half the squared Frobenius distance, up to a constant
#  sol <- scs(
#    A = A,
#    b = b,
#    obj = -2 * Rho.xy[lower.tri(Rho.xy)],
#    P = 2 * diag(21),
#    cone = list(s = 7),
#    control = scs_control(
#      eps_abs = 0.01 * tol,
#      eps_rel = 0.01 * tol,
#      max_iters = 1e+4,
#      verbose = F
#    )
#  )
#
#  # recover projected correlation matrix
#  Rho.xy <- diag(7)
#  Rho.xy[lower.tri(Rho.xy)] <- sol$x
#  Rho.xy[upper.tri(Rho.xy)] <- t(Rho.xy)[upper.tri(Rho.xy)]
#
#  # back transform
#  par$Rho.x <- Rho.xy[1:5, 1:5]
#  par$Beta <- solve(par$Rho.x, Rho.xy[1:5, 6:7])
#  par$Sigma.e <- Rho.xy[6:7, 6:7] - Rho.xy[6:7, 1:5] %*% par$Beta
#
#  # return
#  par2phi(par)
#}
#
## main loop
#estim.naive <- estim.bc <- estim.mhrm <- matrix(NA, nsim, nphi)
#se.bc <- se.mhrm <- matrix(NA, nsim, nphi)
#nu.estim <- nu.se <- matrix(NA, nsim, nnu)
#for ( r in seq_len(nsim) )
#{
#  cat("\rrep", r)
#  # data generation
#  dat <- data.gen(ugen(), phi0, nu0)
#  stop()
#
#  # fitting measurement models 
#  nuh <- tryCatch(liml.nu(dat),  # estimate nuisance parameters
#    error = function(e) NULL)
#  if ( is.null(nuh) )
#    next
#  estim.naive[r, ] <- fsr.sum(dat, nuh)  # naive FSR
#  
#  # bias correction
#  print( system.time( 
#    result.bc <- robbins.monro( x0 = rep(0, nphi), ghat = bind.eq, 
#    phih = estim.naive[r, ], nu = nuh, aux.est = fsr.sum,
#    ugen = ugen, proj = proj, niter = niter, gain = c(3, 0.6) )
#  ) )
#  estim.bc[r, ] <- colMeans(result.bc$x[kept + 1, ])  # biased-corrected estimate
#  #print( system.time(
#  #  se.bc[r, ] <- calc.se( phi = estim.bc[r, ], nu = nuh,
#  #  nu.est = liml1.nu, aux.est = fsr.sum, nu.args = list(start = nuh), 
#  #  ugen = ugen, nrep = nrep, eps = 1e-2, 
#  #  blk = rep(1:100, each = 10)[1:npar]
#  #) ) )
#  #print( system.time(
#  #  result.se.bc <- calc.se( phi = phi0, nu = nu0,
#  #  nu.est = liml1.nu, aux.est = fsr.sum, nu.args = list(start = nuh), 
#  #  ugen = ugen, nrep = nrep, eps = 1e-2, 
#  #  blk = rep(1:100, each = 10)[1:npar]
#  #  #blk = rep(1:100, each = 50)[1:npar]
#  #  #blk = rep(1, npar)
#  #) ) )
#  #se.bc[r, ] <- result.se.bc
#
#  ## ML estimation (via MHRM)
#  #fit <- mirt(dat, mod5, method = "MHRM", SE = T, SE.type = "FMHRM", 
#  #  technical = list(logLik_if_converged = F, MHcand = 0.3, SEMCYCLES = 500,
#  #                   MHRM_SE_draws = 5000))
#  #if ( extract.mirt(fit, "converged") )
#  #{
#  #  corr.mhrm <- extract.mirt(fit, "parvec")[81:90]  # estimated correlations
# #  J <- jacobian(func = trans, x = corr.mhrm)  # numerical Jacobian
#  #  estim.mhrm[r, ] <- trans(corr.mhrm)  # transformed param
#  #  vcov.mhrm <- J %*% tcrossprod(extract.mirt(fit, "vcov")[81:90, 81:90], J) # ACOV matrix
#  #  se.mhrm[r, ] <- sqrt( diag(vcov.mhrm) )  # delta-method SE
#  #}
#  #print(se.bc)
#  #print(se.mhrm)
#}
