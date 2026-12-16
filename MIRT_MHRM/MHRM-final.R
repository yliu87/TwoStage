#-------------------------------------------------------------------------------
# ML estimation of multivariate latent regression by MHRM
#
# Authors: Youjin Sung & Yang Liu
#
# Last modified: 11/22/2026
#-------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
# load packages
#-------------------------------------------------------------------------------
require(Matrix)
require(MASS)

#-------------------------------------------------------------------------------
# complete-data log-likelihood and derivatives 
#-------------------------------------------------------------------------------
# loglik.meas1: log-likelihood for a single measurement component; for
# derivatives, parameters are ordered as a[1], c[1], a[2], c[2], ...
loglik.meas1 <- function(
  a,             # slopes (num[m1])
  c,             # intercepts (num[m1])
  theta,         # latent variables (num[n])
  pattern,       # response patterns (int[n x m1])
  deriv = FALSE  # computing derivatives? (bool)
) 
{
  # initialize
  n <- length(theta)  # sample size
  ret <- list(
    loglik = numeric(n),  # log-likelihood values (num[n])
    grad = NULL,  # gradient (num[n x npar])
    hess = NULL   # Hessian  (num[n x m1 x 2 x 2])
  )

  # log-likeliood per person per item
  Eta <- sweep(theta %o% a, 2, c, `+`)  # linear predictors
  LL <- pattern * plogis(Eta, log.p = TRUE) + 
    (1 - pattern) * plogis(Eta, lower.tail = FALSE, log.p = TRUE)
  ret$loglik <- rowSums(LL)

  # derivatives
  if (deriv)
  {
    # initialize
    m1 <- length(a)

    # gradient
    G <- pattern - plogis(Eta)  # dLL / deta
    Theta <- cbind(theta, 1)  # design matrix (slp first)
    ret$grad <- G[, rep(1:m1, each = 2), drop = FALSE] * 
      Theta[, rep(1:2, times = m1), drop = FALSE]

    # Hessian
    H <- - dlogis(Eta)  # - d^2LL / deta^2
    XTh <- Theta[, rep(1:2, each = 2), drop = FALSE] * 
      Theta[, rep(1:2, times = 2), drop = FALSE]
    ret$hess <- array(
      c(H) * XTh[, rep(1:4, each = m1), drop = FALSE],  # c(H) is recycled
      dim = c(n, m1, 2, 2)
    )
  }
  
  ret  # return log-likelihood and derivatives
}

# loglik.lv.full: log-likelihood for the LV component; derivatives are
# ordered as vec(Sigma), including both symmetric off-diagonal entries
loglik.lv.full <- function(
  Sigma,         # full LV covariance matrix (num[d x d])
  Theta,         # latent variables (num[n x d])
  deriv = FALSE  # computing derivatives? (bool)
) 
{
  # initialize
  d <- ncol(Sigma)  # number of LVs
  n <- nrow(Theta)  # sample size
  ret <- list(
    loglik = numeric(n),  # log-likelihood values (num[n])
    grad = NULL,  # gradient (num[n x d^2])
    hess = NULL   # Hessian  (num[n x d^2 x d^2])
  )

  # log-likelihood
  chol.Sigma <- chol(Sigma)  # upper Cholesky factor of Sigma
  W <- chol2inv(chol.Sigma)  # inverse of Sigma
  Z <- Theta %*% W  # standardized LV
  ret$loglik <- - 0.5 * (
    # d * log(2 * pi) +  # comment out constant terms
    2 * sum( log( diag(chol.Sigma) ) ) + rowSums(Theta * Z)
  )

  # derivatives
  if (deriv)
  {
    # gradient
    WSW <- Z[, rep(seq_len(d), times = d), drop = FALSE] * 
      Z[, rep(seq_len(d), each = d), drop = FALSE]
    ret$grad <- 0.5 * ( WSW - rep(c(W), each = n) )

    # Hessian for symmetric covariance perturbations
    WSW <- aperm( array( WSW, dim = c(n, d, d) ), c(2, 3, 1) )
    ret$hess <- 0.5 * aperm(
      array( kronecker(W, W), dim = c(d^2, d^2, n) ) -
      kronecker(W, WSW) - kronecker(WSW, W),
      c(3, 1, 2)
    )
  }

  ret  # return log-likelihood and derivatives
}

# loglik.lv: wrapper for reducing derivatives output by loglik.lv.full to the
# unique off-diagonal entries in the lower triangle of Sigma, column by column
loglik.lv <- function(
  Sigma,         # full LV covariance matrix (num[d x d])
  Theta,         # latent variables (num[n x d])
  deriv = FALSE  # computing derivatives? (bool)
)
{
  # derivatives with respect to all covariance entries
  ret <- loglik.lv.full(
    Sigma = Sigma,
    Theta = Theta,
    deriv = deriv
  )

  # reduce to unique off-diagonal entries
  if (deriv)
  {
    # lower and upper triangular indices
    d <- ncol(Sigma)  # number of LVs
    lower.Sigma <- lower.indx(d)
    upper.Sigma <- upper.indx(d)

    # gradient
    G <- ret$grad
    ret$grad <- G[, lower.Sigma, drop = FALSE] +
      G[, upper.Sigma, drop = FALSE]

    # Hessian
    H <- ret$hess
    ret$hess <- H[, lower.Sigma, lower.Sigma, drop = FALSE] +
      H[, lower.Sigma, upper.Sigma, drop = FALSE] +
      H[, upper.Sigma, lower.Sigma, drop = FALSE] +
      H[, upper.Sigma, upper.Sigma, drop = FALSE]
  }

  ret  # return log-likelihood and derivatives
}


# loglik.str: log-likelihood for the LV structural model; derivatives are
# ordered as off(Phi), vec(Beta), and off(Psi), with fixed diagonals
loglik.str <- function(
  Phi,           # x-side LV covariance matrix (num[dx x dx])
  Beta,          # latent regression coefficients (num[dy x dx])
  Psi,           # error covariance matrix (num[dy x dy])
  Theta,         # latent variables (num[n x (dx + dy)])
  deriv = FALSE  # computing derivatives? (bool)
)
{
  # initialize
  dx <- nrow(Phi)  # number of x-side LVs
  dy <- nrow(Psi)  # number of y-side LVs
  d <- dx + dy  # total number of LVs
  n <- nrow(Theta)  # sample size

  # full LV covariance matrix
  A <- rbind(diag(dx), Beta)
  B <- rbind( matrix(0, nrow = dx, ncol = dy), diag(dy) )
  Sigma <- A %*% tcrossprod(Phi, A) + B %*% tcrossprod(Psi, B)

  # log-likelihood and derivatives with respect to all covariance entries
  ret <- loglik.lv.full(
    Sigma = Sigma,
    Theta = Theta,
    deriv = deriv
  )

  # derivatives with respect to the structural parameters
  if (deriv)
  {
    # initialize
    lower.Phi <- lower.indx(dx)  # lower-triangle indices for Phi
    lower.Psi <- lower.indx(dy)  # lower-triangle indices for Psi
    upper.Phi <- upper.indx(dx)  # corresponding upper-triangle indices
    upper.Psi <- upper.indx(dy)  # corresponding upper-triangle indices
    indx1 <- seq_along(lower.Phi)  # indices for Phi
    indx2 <- length(indx1) + seq_len(dx * dy)  # indices for Beta
    indx3 <- length(indx1) + length(indx2) +
      seq_along(lower.Psi)  # indices for Psi
    npar <- length(indx1) + length(indx2) + length(indx3)  # number of parameters

    # Jacobian of vec(Sigma) with respect to the structural parameters
    JPhi <- kronecker(A, A)
    JBeta <- kronecker(A %*% Phi, B)
    JPsi <- kronecker(B, B)
    indx.trans <- c( t( matrix(seq_len(d^2), nrow = d) ) )
    J <- cbind(
      JPhi[, lower.Phi, drop = FALSE] + JPhi[, upper.Phi, drop = FALSE],
      JBeta + JBeta[indx.trans, , drop = FALSE],
      JPsi[, lower.Psi, drop = FALSE] + JPsi[, upper.Psi, drop = FALSE]
    )

    # gradient chain rule
    G <- ret$grad
    ret$grad <- G %*% J

    # Hessian chain rule: J' H_sigma J
    H <- crossprod(J, matrix( aperm(ret$hess, c(2, 1, 3)), nrow = d^2) )
    H <- matrix(aperm( array(H, dim = c(npar, n, d^2)), c(2, 1, 3) ),
      nrow = n * npar)
    ret$hess <- array( H %*% J, dim = c(n, npar, npar) )

    # covariance curvature: Beta-Beta contribution
    G <- aperm( array(G, dim = c(n, d, d)), c(2, 3, 1) )
    iy <- dx + seq_len(dy)
    GYY <- G[iy, iy, , drop = FALSE]
    ret$hess[, indx2, indx2] <- ret$hess[, indx2, indx2, drop = FALSE] +
      2 * aperm( kronecker(Phi, GYY), c(3, 1, 2) )

    # covariance curvature: Beta-Phi contribution
    M <- matrix( aperm(G[iy, , , drop = FALSE], c(1, 3, 2) ),
      nrow = dy * n) %*% A
    M <- aperm( array(M, dim = c(dy, n, dx)), c(1, 3, 2) )
    Hbp <- 2 * kronecker(diag(dx), M)
    Hbp <- aperm(
      Hbp[, lower.Phi, , drop = FALSE] + Hbp[, upper.Phi, , drop = FALSE],
      c(3, 1, 2)
    )
    ret$hess[, indx2, indx1] <-
      ret$hess[, indx2, indx1, drop = FALSE] + Hbp
    ret$hess[, indx1, indx2] <-
      ret$hess[, indx1, indx2, drop = FALSE] + aperm(Hbp, c(1, 3, 2))
  }

  ret  # return log-likelihood and derivatives
}

# loglik.all: wrapper for computing total log-likelihood
loglik.all <- function(
  a,        # slopes (num[m])
  c,        # intercepts (num[m])
  Sigma,    # full LV covariance matrix (num[d x d])
  Theta,    # latent variables (num[n x d])
  pattern   # response patterns (int[n x m])
)
{
  d <- ncol(Sigma)    # number of LVs
  n <- nrow(Theta)    # sample size
  m  <- ncol(pattern) # number of items 
  m1 <- m / d         # equal number of items per dimension
  
  # measurement components
  loglik_meas <- numeric(n)
  
  for (j in seq_len(d)) {
    item_idx <- seq.int((j - 1) * m1 + 1, j * m1)
    meas_j <- loglik.meas1(
      a = a[item_idx],
      c = c[item_idx],
      theta = Theta[, j],
      pattern = pattern[, item_idx]
    )
    loglik_meas <- loglik_meas + meas_j$loglik
  }
  
  # lv component
  loglik_lv <- loglik.lv(Sigma = Sigma, Theta = Theta)$loglik
  
  # complete-data log-likelihood
  LL <- loglik_meas + loglik_lv
  
  list(
    loglik_meas = loglik_meas,
    loglik_lv = loglik_lv,
    LL = LL
  )
}

#-------------------------------------------------------------------------------
# MCMC sampling
#-------------------------------------------------------------------------------
# rwm1: one random-walk Metropolis step
rwm1 <- function(
  a,        # slopes (num[m])
  c,        # intercepts (num[m])
  Sigma,    # full LV covariance matrix (num[d x d])
  Theta,    # latent variables (num[n x d])
  pattern,  # response patterns (int[n x m])
  disper    # dispersion (num[1])
)
{
  d <- ncol(Sigma)    
  n <- nrow(Theta)    

  LL.current <- loglik.all(
    a = a,
    c = c,
    Sigma = Sigma,
    Theta = Theta,
    pattern = pattern
  )$LL
  
  incre <- disper * Sigma
  Theta.cand <- Theta + mvrnorm(n = n, mu = rep(0, d), Sigma = incre)
  
  LL.cand <- loglik.all(
    a = a,
    c = c,
    Sigma = Sigma,
    Theta = Theta.cand,
    pattern = pattern
  )$LL
  
  # acceptance
  diff <- LL.cand - LL.current
  accept <- log(runif(n)) < diff
 
  # new random effects
  Theta.new <- Theta
  Theta.new[accept, ] <- Theta.cand[accept, , drop = FALSE]

  list(
    Theta = Theta.new,
    accept.rate = mean(accept)
  )
}
  
#-------------------------------------------------------------------------------
# Robbins-Monro algorithm
#-------------------------------------------------------------------------------
# get.meas.deriv: calculate gradient and negative hessian (information) for each
# item & collect all
get.meas.deriv <- function(
  a,        # slopes (num[m])
  c,        # intercepts (num[m])
  Theta,    # latent variables (num[n x d])
  pattern   # response patterns (int[n x m])
)
{
  d <- ncol(Theta)
  m <- ncol(pattern)
  m1 <- m / d
  
  out <- vector("list", m)
  
  for (j in seq_len(d)) {
    item_idx <- seq.int((j - 1) * m1 + 1, j * m1)
    
    meas_j <- loglik.meas1(
      a = a[item_idx],
      c = c[item_idx],
      theta = Theta[, j],
      pattern = pattern[, item_idx, drop = FALSE],
      deriv = TRUE
    )
    
    for (q in seq_len(m1)) {
      cols <- c(2 * q - 1, 2 * q)
      
      grad_q <- colSums(
        meas_j$grad[, cols, drop = FALSE]
      )                     # grad_q: num[2] (sum of slp grad, sum of int grad)
      
      hess_q <- apply(
        meas_j$hess[, q, , , drop = FALSE], # item q's 2 x 2 hessian block for every person
        MARGIN = c(3, 4),
        FUN = sum
      )    # hess_q: num[2 x 2] -- summed over people
      
      item <- item_idx[q]
      out[[item]] <- list(
        grad = grad_q,
        info = -hess_q
      )
    }
  }
  out
}

# mhrm1: one MH-RM step
mhrm1 <- function(
  a,        # slopes (num[m])
  c,        # intercepts (num[m])
  Sigma,    # full LV covariance matrix (num[d x d])
  Theta,    # latent variables (num[n x d])
  pattern,  # response patterns (int[n x m])
  disper,   # dispersion (num[1])
  alpha1,   # step size for Stage 1 (num[1])
  alpha2,   # step size for Stage 2 (num[1])
  epsilon,  # gain exponent (num[1])
  cycle,    # current MH-RM cycle (int[1])
  burn_rm,  # burn-in before RM updates (num[1])
  I,        # information matrices; initialized as NULL
  dec.gain  # logical; decreasing gain stage?
)
{
  d <- ncol(Theta)
  m <- ncol(pattern)
  m1 <- m / d
  
  if(dec.gain == FALSE)  # constant gain 
  {
  # MH updates for the latent variables (burn-in)
  accept_rates <- numeric(burn_rm)
  
  for (b in seq_len(burn_rm)) {
    new_rand <- rwm1(
      a = a,
      c = c,
      Sigma = Sigma,
      Theta = Theta,
      pattern = pattern,
      disper = disper
    )
    
    Theta <- new_rand$Theta
    accept_rates[b] <- new_rand$accept.rate
  }
  accept_stage1 <- mean(accept_rates)
  
  # update item parameters
  meas_deriv <- get.meas.deriv(a, c, Theta, pattern)
  
  for (item in seq_len(m)) {
    update_item <- alpha1 * solve(meas_deriv[[item]]$info, meas_deriv[[item]]$grad)
    a[item] <- a[item] + update_item[1]
    c[item] <- c[item] + update_item[2]
  }
  
  # update the full LV covariance matrix
  deriv_lv <- loglik.lv(
    Sigma = Sigma,
    Theta = Theta,
    deriv = TRUE
  )
  grad_Sigma <- colSums(deriv_lv$grad)     # num[p]
  hess_Sigma <- apply(                     # num[p x p]
    deriv_lv$hess,
    MARGIN = c(2, 3),
    FUN = sum
  )
  update_Sigma <- alpha1 * solve(-hess_Sigma, grad_Sigma)
  vech_Sigma <- Sigma[lower.tri(Sigma)] + update_Sigma
  
  # ensure positive definiteness and diag = 1
  Sigma_new <- diag(d)
  Sigma_new[lower.tri(Sigma_new)] <- vech_Sigma
  Sigma_new[upper.tri(Sigma_new)] <- t(Sigma_new)[upper.tri(Sigma_new)]
  Sigma <- as.matrix(Matrix::nearPD(Sigma_new, corr = TRUE)$mat)
  
  list(
    a = a,
    c = c,
    Sigma = Sigma,
    Theta = Theta,
    accept_stage1 = accept_stage1
  )
  } 
  
  else   # decreasing gain
    
  {
    gam <- alpha2 / (cycle^epsilon)
  
    # initialize the information matrices on the first call
    if (is.null(I)) {
      meas_init <- get.meas.deriv(a, c, Theta, pattern)
    
      deriv_lv_init <- loglik.lv(
        Sigma = Sigma,
        Theta = Theta,
        deriv = TRUE
      )
    
      I <- list(
        meas = lapply(meas_init, function(x) x$info),
        Sigma = -apply(
          deriv_lv_init$hess,
          MARGIN = c(2, 3),
          FUN = sum
        )
      )
    }
  
    # MH updates for the latent variables (burn-in)
    accept_rates <- numeric(burn_rm)
  
    for (b in seq_len(burn_rm)) {
      new_rand <- rwm1(
        a = a,
        c = c,
        Sigma = Sigma,
        Theta = Theta,
        pattern = pattern,
        disper = disper
      )
    
      Theta <- new_rand$Theta
      accept_rates[b] <- new_rand$accept.rate
    }
    accept_stage2 <- mean(accept_rates)
  
    # update item parameters
    meas_deriv <- get.meas.deriv(a, c, Theta, pattern)
  
    for (item in seq_len(m)) {
      I$meas[[item]] <-
        (1 - gam) * I$meas[[item]] +
        gam * meas_deriv[[item]]$info
    
      update_item <- gam * solve(
        I$meas[[item]],
        meas_deriv[[item]]$grad
      )
    
      a[item] <- a[item] + update_item[1]
      c[item] <- c[item] + update_item[2]
    }
  
    # update the full LV covariance matrix
    deriv_lv <- loglik.lv(
      Sigma = Sigma,
      Theta = Theta,
      deriv = TRUE
    )
  
    grad_Sigma <- colSums(deriv_lv$grad)     # num[p]
    hess_Sigma <- apply(                     # num[p x p]
      deriv_lv$hess,
      MARGIN = c(2, 3),
      FUN = sum
    )
    info_Sigma <- -hess_Sigma
  
    I$Sigma <-
      (1 - gam) * I$Sigma +
      gam * info_Sigma
  
    update_Sigma <- gam * solve(I$Sigma, grad_Sigma)
    vech_Sigma <- Sigma[lower.tri(Sigma)] + update_Sigma
  
    # ensure positive definiteness and diag = 1
    Sigma_new <- diag(d)
    Sigma_new[lower.tri(Sigma_new)] <- vech_Sigma
    Sigma_new[upper.tri(Sigma_new)] <- t(Sigma_new)[upper.tri(Sigma_new)]
    Sigma <- as.matrix(Matrix::nearPD(Sigma_new, corr = TRUE)$mat)
  
    list(
      a = a,
      c = c,
      Sigma = Sigma,
      Theta = Theta,
      I = I,
      accept_stage2 = accept_stage2
    )
  }
}

# mhrm: wrapper function to run MH-RM algorithm
mhrm <- function(
  a,        # slopes (num[m])
  c,        # intercepts (num[m])
  Sigma,    # full LV covariance matrix (num[d x d])
  Theta,    # latent variables (num[n x d])
  pattern,  # response patterns (int[n x m])
  disper,   # dispersion (num[1])
  alpha1,   # step size for Stage 1 (num[1])
  alpha2,   # step size for Stage 2 (num[1])
  epsilon,  # gain exponent (num[1])
  stage1,   # number of burn-in MH cycles (int[1])
  stage2,   # number of decreasing-gain MH-RM cycles (int[1])
  conv,     # tolerance for convergence diagnostic (num[1])
  burn_rm,  # burn-in before RM updates (num[1])
  I = NULL  # information matrices, initially NULL
)
{
  d <- ncol(Theta)
  m <- ncol(pattern)
  n_item_par <- 2 * m
  n_sig_par <- d * (d - 1) / 2

  # storage of parameter estimates over cycles
  itempars <- matrix(NA, stage2, n_item_par)     # all a, all c
  sigmas <- matrix(NA, stage2, n_sig_par)        # lower.tri(Sigma)

  # storage for acceptance rate
  accept_stage1 <- numeric(stage1)   # stage 1 (constant gain)
  accept_stage2 <- numeric(stage2)   # stage 2 (decreasing gain)

  # :::::::::::::: Stage 1: Constant gain MH-RM updates ::::::::::::::::::
  
  for (cycle in seq_len(stage1)) {
    fit <- mhrm1(
      a = a,
      c = c,
      Sigma = Sigma,
      Theta = Theta,
      pattern = pattern,
      disper = disper,
      alpha1 = alpha1,   
      alpha2 = alpha2,  
      epsilon = epsilon,
      cycle = cycle,
      burn_rm = burn_rm,
      I = I,
      dec.gain = FALSE
    )
    
    a <- fit$a
    c <- fit$c
    Sigma <- fit$Sigma
    Theta <- fit$Theta
    accept_stage1[cycle] <- fit$accept_stage1
    
    cat(
      "Stage 1 cycle", cycle,
      ": acceptance rate =", round(accept_stage1[cycle], 2), "\n"
    )
  }
  
  # :::::::::: Stage 2: Decreasing gain MH-RM updates ::::::::::
  
  for (cycle in seq_len(stage2)) {
    fit <- mhrm1(
      a = a,
      c = c,
      Sigma = Sigma,
      Theta = Theta,
      pattern = pattern,
      disper = disper,
      alpha1 = alpha1,   
      alpha2 = alpha2,  
      epsilon = epsilon,
      cycle = cycle,
      burn_rm = burn_rm,
      I = I,
      dec.gain = TRUE
    )
    
    a <- fit$a
    c <- fit$c
    Sigma <- fit$Sigma
    Theta <- fit$Theta
    I <- fit$I
    
    itempars[cycle, ] <- c(a, c)
    sigmas[cycle, ] <- Sigma[lower.tri(Sigma)]
    accept_stage2[cycle] <- fit$accept_stage2
    
    cat(
      "Stage 2 cycle", cycle,
      ": acceptance rate =", round(accept_stage2[cycle], 2), "\n"
    )
  }
  
  #::::::::::::::: Convergence check :::::::::::::::::::::
  
  path <- cbind(itempars, sigmas)
  estimate_final <- colMeans(path)
  
  estimate_first <- colMeans(
    path[seq_len(stage2 - 1), , drop = FALSE]
  )
  
  max_abs_diff <- max(abs(estimate_final - estimate_first))
  converged <- max_abs_diff < conv
  
  # final estimates
  a_hat <- estimate_final[seq_len(m)]
  c_hat <- estimate_final[m + seq_len(m)]
  
  vech_Sigma_hat <- estimate_final[2 * m + seq_len(n_sig_par)]
  Sigma_hat <- diag(d)
  Sigma_hat[lower.tri(Sigma_hat)] <- vech_Sigma_hat
  Sigma_hat[upper.tri(Sigma_hat)] <- t(Sigma_hat)[upper.tri(Sigma_hat)]

  list(
    estimates = list(a = a_hat, c = c_hat, Sigma = Sigma_hat),
    converged = converged,
    max_abs_diff = max_abs_diff,
    itempars = itempars,
    sigmas = sigmas,
    accept_stage1 = accept_stage1,
    accept_stage2 = accept_stage2,
    Theta = Theta,
    I = I
  )
  
}


# calc.se: compute standard errors by Louis formula (edited to add thinning; YL)
calc.se <- function(
    a, 
    c, 
    Sigma, 
    Theta, 
    pattern, 
    disper,
    dx, 
    dy,
    M,          # number of imputation
    post_burn,  # number of burn-in
    thin        # thinning interval (int)
) 
{
  n <- nrow(Theta)
  d <- ncol(Theta)
  m <- ncol(pattern)
  
  m1 <- m / d
  str_par <- sigma2str(Sigma, dx, dy)
  
  n_phi  <- dx * (dx - 1) / 2
  n_beta <- dx * dy
  n_psi  <- dy * (dy - 1) / 2
  p_str <- n_phi + n_beta + n_psi
  npar <- 2 * m + p_str  # total number of parameters
  
  # ingredients for the Louis formula
  ES <- matrix(0, nrow = n, ncol = npar)
  sum_EB <- matrix(0, nrow = npar, ncol = npar)
  sum_ESS <- matrix(0, nrow = npar, ncol = npar)
  
  # post burn-in
  for (b in seq_len(post_burn)) {
    draw <- rwm1(
      a = a, c = c, Sigma = Sigma,
      Theta = Theta, pattern = pattern,
      disper = disper
    )
    Theta <- draw$Theta
  }
  
  # main loop of imputation 
  for (s in seq_len(M)) 
  {
    # added thinning (YL)
    for ( b in seq_len(thin) ) 
    {
      draw <- rwm1(
        a = a, c = c, Sigma = Sigma,
        Theta = Theta, pattern = pattern,
        disper = disper
      )
      Theta <- draw$Theta
    }
    
    # person-level complete-data scores for this latent draw
    S <- matrix(0, nrow = n, ncol = npar)
    
    # sum of person-level negative Hessians for this draw
    B_sum <- matrix(0, nrow = npar, ncol = npar)
    
    # item parameter derivatives
    for (j in seq_len(d)) {
      item_idx <- seq.int((j - 1L) * m1 + 1L, j * m1)
      
      meas <- loglik.meas1(
        a = a[item_idx],
        c = c[item_idx],
        theta = Theta[, j],
        pattern = pattern[, item_idx, drop = FALSE],
        deriv = TRUE
      )
      
      for (q in seq_len(m1)) {
        item <- item_idx[q]
        a_idx <- item
        c_idx <- m + item
        idx <- c(a_idx, c_idx)
        
        S[, a_idx] <- meas$grad[, 2L * q - 1L]
        S[, c_idx] <- meas$grad[, 2L * q]
        
        # aggregate negative Hessian over persons
        H_item <- apply(
          meas$hess[, q, , , drop = FALSE],
          MARGIN = c(3, 4),
          FUN = sum
        )
        
        B_sum[idx, idx] <- B_sum[idx, idx] - H_item
      }
    }
    
    # structural parameter derivatives
    str <- loglik.str(
      Phi = str_par$Phi,
      Beta = str_par$Beta,
      Psi = str_par$Psi,
      Theta = Theta,
      deriv = TRUE
    )
    
    str_idx <- 2L * m + seq_len(p_str)
    
    S[, str_idx] <- str$grad
    
    H_str_sum <- apply(
      str$hess,
      MARGIN = c(2, 3),
      FUN = sum
    )
    
    B_sum[str_idx, str_idx] <-
      B_sum[str_idx, str_idx] - H_str_sum
    
    # three terms needed for Louis formula
    ES <- ES + S
    sum_EB <- sum_EB + B_sum
    sum_ESS <- sum_ESS + crossprod(S)
    
    cat("Post-convergence imputation", s, "\n")
    
  }
  
  # Monte Carlo averages
  ES <- ES / M
  sum_EB <- sum_EB / M     # first term
  sum_ESS <- sum_ESS / M   # third term
  
  # Louis formula
  louis_info <- sum_EB + crossprod(ES) - sum_ESS
  louis_info <- (louis_info + t(louis_info)) / 2
  vcov <- solve(louis_info)
  se <- sqrt(diag(vcov))
  
  # parameter indices
  phi_idx <- 2L * m + seq_len(n_phi)
  beta_idx <- 2L * m + n_phi + seq_len(n_beta)
  psi_idx <- 2L * m + n_phi + n_beta + seq_len(n_psi)
  
  list(
    se = se,
    se_Phi_off = se[phi_idx],
    se_Beta = matrix(se[beta_idx], nrow = dy, ncol = dx),
    se_Psi_off = se[psi_idx],
    info = louis_info,
    vcov = vcov,
    observed_score = colSums(ES)
  )
}


#-------------------------------------------------------------------------------
# additional utility functions
#-------------------------------------------------------------------------------
# lower.indx: indices for the lower tri (w/o diagonal), column-major
lower.indx <- function(
  d  # matrix dimension (int)
)
{
  j <- seq_len(d - 1)
  sequence(d - j, from = (j - 1) * d + j + 1)
}


# upper.indx: indices for the upper tri (w/o diagonal), row-major
upper.indx <- function(
  d  # matrix dimension (int)
)
{
  j <- seq_len(d - 1)
  sequence(d - j, from = j * (d + 1), by = d)
}


# sigma2str: recover structural parameters from the full LV covariance matrix
sigma2str <- function(
  Sigma,  # full LV covariance matrix (num[d x d])
  dx,     # number of x-side LVs (int)
  dy      # number of y-side LVs (int)
)
{
  # initialize
  indx.x <- seq_len(dx)  # indices for x-side LVs
  indx.y <- dx + seq_len(dy)  # indices for y-side LVs

  # structural parameters
  Phi <- Sigma[indx.x, indx.x, drop = FALSE]
  Sigma.xy <- Sigma[indx.x, indx.y, drop = FALSE]
  Beta <- t(Sigma.xy) %*% solve(Phi)
  Psi <- Sigma[indx.y, indx.y, drop = FALSE] - Beta %*% Sigma.xy

  list(
    Phi = Phi,    # x-side LV covariance matrix (num[dx x dx])
    Beta = Beta,  # latent regression coefficients (num[dy x dx])
    Psi = Psi     # error covariance matrix (num[dy x dy]) 
  )
}


# #-------------------------------------------------------------------------------
# # test run
# #-------------------------------------------------------------------------------
# # read simulated data
# pattern <- read.csv("rep1.csv")
# 
# # data dimensions
# n <- nrow(pattern)
# m <- ncol(pattern)
# d <- 7
# dx <- 5
# dy <- d - dx
# 
# # starting values
# a_start <- rep(1, m)
# c_start <- rep(0, m)
# Sigma_start <-  matrix(0.2, d, d)
# diag(Sigma_start) <- 1
# 
# Theta_start <- mvrnorm(
#   n = n,
#   mu = rep(0, d),
#   Sigma = Sigma_start
# )
# 
# # tuning constants
# disper <- 0.2
# alpha1 <- 0.5
# alpha2 <- 0.5
# epsilon <- 0.6
# stage1 <- 1000
# stage2 <- 1000
# burn_rm <- 10
# conv <- 1e-4
# M <- 2000
# post_burn <- 100
# 
# # point estimation
# fit <- mhrm(
#   a = a_start,
#   c = c_start,
#   Sigma = Sigma_start,
#   Theta = Theta_start,
#   pattern = pattern,
#   disper,
#   alpha1,
#   alpha2,
#   epsilon,
#   stage1,
#   stage2,
#   conv,
#   burn_rm
# )
# est <- fit$estimates
# est.str <- sigma2str(
#   Sigma = est$Sigma, 
#   dx = dx, 
#   dy = dy
# )
# 
# # SE calculation
# se <- calc.se(
#     a = est$a, 
#     c = est$c, 
#     Sigma = est$Sigma, 
#     Theta = fit$Theta, 
#     pattern = pattern, 
#     disper,
#     dx = dx,
#     dy = dy,
#     M = M,              
#     post_burn = post_burn,
#     thin = burn_rm
# )
