# Summary of simulation results
#
# Author: Yang Liu
#
# Last modified: 09/24/2026

# import simulation results
phi0 <- c( rep(0.3, 10), -0.1575, rep(seq(0.1, 0.3, 0.05), 2) )  # true parameters
nobsn <- c(100, 200, 500, 1000)  # sample size
par <- c(12, 14, 16, 1, 11)  # parameters

# main loop
tab <- NULL
for ( n in seq_along(nobsn) )
{
  # import results
  res <- readRDS( paste0('n', nobsn[n], "-res.rds") )

  # convergence rate
  cr <- c(
    NA,
    mean( !is.na(res$estim.bc[, 1]) ),
    NA
  )

  # time and SE time
  time <- c(
    NA,
    mean(res$time.bc[, 1], na.rm = T),
    NA
  )
  time.se <- c(
    NA,
    mean(res$time.bc[, 2], na.rm = T),
    NA
  )

  tabn <- cbind(cr, time, time.se)

  # loop over parameters
  for ( p in seq_along(par) )
  {
    # relative bias
    rbias <- c(
      (mean(res$estim.naive[, par[p]], na.rm = T) - 
        phi0[par[p]]) / phi0[par[p]],
      (mean(res$estim.bc[, par[p]], na.rm = T) - 
        phi0[par[p]]) / phi0[par[p]],
      NA 
    )

    # empirical SE
    empse <- c(
      sd(res$estim.naive[, par[p]], na.rm = T),
      sd(res$estim.bc[, par[p]], na.rm = T),
      NA 
    )

    # rbias se
    rbse <- c(
      NA,
      (sqrt( mean(res$se.bc[, par[p]]^2, na.rm = T) ) - empse[2]) / empse[2],
      NA 
    )

    # coverage
    cvg <- c(
      NA,
      mean(abs(res$estim.bc[, par[p]] - phi0[par[p]]) <= 
           qnorm(0.975) * res$se.bc[, par[p]], na.rm = T),
      NA 
    )

    tabn <- cbind(tabn, rbias, empse, rbse, cvg)
  }
  tab <- rbind(tab, tabn)
}

n_cond <- rep(c(100, 200, 500, 1000), each = 3)
write.csv(cbind(n_cond, tab), "summary.csv", row.names = FALSE)
