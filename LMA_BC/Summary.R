# Summary of simulation results
#
# Author: Yang Liu
#
# Last modified: 09/20/2026

# import simulation results
theta0 <- c(0.3, 0.4, 0.4, 0.2)  # true parameters
comm <- c("high")  # communality
nobsn <- c(40, 150, 450)  # sample size
par <- c(2, 4, 1)  # parameters

# main loop
tab <- NULL
for ( c in seq_along(comm) )
{
  for ( n in seq_along(nobsn) )
  {
    # import results
    res <- readRDS( paste0('n', nobsn[n], comm[c], "-res.rds") )

    # convergence rate
    cvg <- c(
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

    tabn <- cbind(cvg, time, time.se)

    # loop over parameters
    for ( p in seq_along(par) )
    {
      # relative bias
      rbias <- c(
        (mean(res$estim.naive[, par[p]], na.rm = T) - 
          theta0[par[p]]) / theta0[par[p]],
        (mean(res$estim.bc[, par[p]], na.rm = T) - 
          theta0[par[p]]) / theta0[par[p]],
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
      
      # C95: Coverage of 95% Wald-type confidence interval
      c95 <- c(
        NA,
        mean( abs(res$estim.bc[, par[p]] - theta0[par[p]]) <=
                1.96 * res$se.bc[, par[p]], na.rm = TRUE ),
        NA
      )
      
      tabn <- cbind(tabn, rbias, empse, rbse, c95)
    }
    tab <- rbind(tab, tabn)
  }
}

n_cond <- rep(c(40, 150, 450), each = 3)
write.csv(cbind(n_cond, tab), "summary.csv", row.names = FALSE)
