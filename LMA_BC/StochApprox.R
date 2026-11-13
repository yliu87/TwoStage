#--------------------------------------------------------------------------------
# stochastic approximation (SA) algorithms
#
# Author: Yang Liu
#
# Last modified: 02/11/2025
#--------------------------------------------------------------------------------

# robbins.monro: vanilla Robbins-Monro algorithm
robbins.monro <- function(
  x0,      # starting value (num[p])
  ghat,    # unbiased estimate of g (num[p] = function(u, x, ...))
  ...,     # additional arguments passed to ghat
  ugen,    # generating function for u (num[] = function())
  proj,    # projection map (num[p] = function(num[p]))
  niter,   # number of iterations (int)
  gain     # constants defining learning rate (num[2])
)
{
  # initalize
  p <- length(x0)  # number of variates
  x <- matrix(0, niter + 1, p)  # traces of x
  g <- matrix(0, niter, p)  # traces of ghat values
  gamma <- numeric(niter)  # traces of gamma
  x[1, ] <- x0  # starting value

  # main loop
  for ( k in seq_len(niter) )
  {
    gamma[k] <- gain[1] / k^gain[2]  # learning rate
    g[k, ] <- ghat(ugen(), x[k, ], ...)  # evaluate ghat
    x[k + 1, ] <- proj(x[k, ] - gamma[k] * g[k, ])  # RM update
    cat("\riter ", k, ": x = (", paste(round(x[k, ], 4), collapse = ','),
      "), g = (",  paste(round(g[k, ], 4), collapse = ','), 
      "), gamma = ", round(gamma[k], 4), sep = '')  # print info
  }
  cat('\n')

  # return
  list(x = x, g = g, gamma = gamma)
}
