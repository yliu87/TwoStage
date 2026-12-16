param_names <- c("Phi[2,1]", "Phi[3,1]", "Phi[4,1]", "Phi[5,1]", "Phi[3,2]", 
                 "Phi[4,2]", "Phi[5,2]", "Phi[4,3]", "Phi[5,3]", "Phi[5,4]", 
                 "Beta[1,1]", "Beta[2,1]", "Beta[1,2]", "Beta[2,2]", "Beta[1,3]", 
                 "Beta[2,3]", "Beta[1,4]", "Beta[2,4]", "Beta[1,5]", "Beta[2,5]", 
                 "Psi[2,1]")

combine.res <- function(files, outfile = NULL)
{
  x <- lapply(files, readRDS)

  nk  <- vapply(x, function(z) length(z$res), 0L)
  res <- vector("list", sum(nk))
  off <- 0L
  for ( k in seq_along(x) )
  {
    res[off + seq_len(nk[k])] <- x[[k]]$res
    off <- off + nk[k]
  }
  reps <- unlist(lapply(x, `[[`, "reps"))
  o <- order(reps)

  out <- list(n = x[[1]]$n, reps = reps[o], seed = x[[1]]$seed,
    res = res[o], truth = x[[1]]$truth)
  if ( !is.null(outfile) ) saveRDS(out, outfile)
  out
}

summary.res <- function(x)
{
  # convergence: what the optimizer reports
  cv <- vapply(x$res, function(z) !is.null(z) && isTRUE(z$converged), TRUE)
  # strict convergence: model converged AND all reported SEs finite/positive
  cv_strict <- vapply(x$res, function(z) {
    if (is.null(z) || !isTRUE(z$converged)) return(FALSE)
    s <- z$se
    length(s) > 0 && all(is.finite(s)) && all(s > 0)
  }, TRUE)
  cr1 <- mean(cv)
  cr2 <- mean(cv_strict)
  
  if (!any(cv_strict)) {
    out <- data.frame(n = x$n, param = param_names, cr1 = cr1, cr2 = cr2,
      time = NA_real_, time.se = NA_real_, rbias = NA_real_,
      empse = NA_real_, rbse = NA_real_, c95 = NA_real_)
    return(out)
  }
  
  r  <- x$res[cv_strict]
  tr <- x$truth$phi
  phi <- t(vapply(r, `[[`, numeric(length(tr)), "phi"))
  se  <- t(vapply(r, `[[`, numeric(length(tr)), "se"))
  z95   <- qnorm(1 - (1 - 0.95) / 2)
  tm  <- t(vapply(r, `[[`, numeric(2), "time"))
  est <- colMeans(phi)
  emp <- apply(phi, 2, sd)

  data.frame(
    n       = x$n,
    param   = param_names,
    cr1     = cr1,
    cr2     = cr2,
    time    = mean(tm[, 1]),
    time.se = mean(tm[, 2]),
    rbias   = (est - tr) / tr,
    empse   = emp,
    rbse    = (sqrt(colMeans(se^2)) - emp) / emp,
    c95     = colMeans(abs(phi - rep(tr, each = nrow(phi))) <= z95 * se)
  )
}

tab.res <- function(x, par = param_names[c(11, 15, 19, 1, 21)])
{
  # convergence: what the optimizer reports
  cv <- vapply(x$res, function(z) !is.null(z) && isTRUE(z$converged), TRUE)
  # strict convergence: model converged AND all reported SEs finite/positive
  cv_strict <- vapply(x$res, function(z) {
    if (is.null(z) || !isTRUE(z$converged)) return(FALSE)
    s <- z$se
    length(s) > 0 && all(is.finite(s)) && all(s > 0)
  }, TRUE)
  cr1 <- mean(cv)
  cr2 <- mean(cv_strict)
  
  if (!any(cv_strict)) {
    out <- c(n = x$n, cr1 = cr1, cr2 = cr2, time = NA_real_, time.se = NA_real_)
    for (nm in par)
      out <- c(out, rbias = NA_real_, empse = NA_real_,
               rbse = NA_real_, c95 = NA_real_)
    return(t(out))
  }
  
  r   <- x$res[cv_strict]
  tr  <- x$truth$phi
  phi <- t(vapply(r, `[[`, numeric(length(tr)), "phi"))
  se  <- t(vapply(r, `[[`, numeric(length(tr)), "se"))
  tm  <- t(vapply(r, `[[`, numeric(2), "time"))
  z95   <- qnorm(1 - (1 - 0.95) / 2)
  
  out <- c(n = x$n, cr1 = cr1, cr2 = cr2, 
           time = mean(tm[, 1]), time.se = mean(tm[, 2]))
  for (nm in par)
  {
    p <- match(nm, names(r[[1]]$phi))
    est <- mean(phi[, p])
    emp <- sd(phi[, p])
    out <- c(out,
             rbias = (est - tr[p]) / tr[p],
             empse = emp,
             rbse  = (sqrt(mean(se[, p]^2)) - emp) / emp,
             c95   = mean(abs(phi[, p] - tr[p]) <= z95 * se[, p]))
  }
  t(out)
}

tab <- c()
for ( n in c(100, 200, 500, 1000) )
{
  fs <- list.files("results", pattern = paste0("^n", n, "_"), full.names = TRUE)
  if ( !length(fs) ) { warning("no results for n = ", n); next }

  x <- combine.res(fs, paste0("n", n, "-mhrm-res.rds"))
  write.csv(summary.res(x), paste0("n", n, "-mhrm-summary.csv"), row.names = FALSE)
  tab <- rbind(tab, tab.res(x))
}
write.csv(tab, paste0("mhrm-tab.csv"), row.names = FALSE)
