for (n in c(1000, 500, 200, 100)) {
  fs <- list.files("results", pattern = paste0("^n", n, "_"), full.names = TRUE)
  if (length(fs) == 0) { warning("no files for n = ", n); next }

  r1s <- as.integer(sub(paste0("^n", n, "_(\\d+)_.*$"), "\\1", basename(fs)))
  fs  <- fs[order(r1s)]
  
  parts <- lapply(fs, readRDS)
  res <- lapply(c("estim.naive","estim.bc","se.bc","time.bc"),
                function(k) do.call(rbind, lapply(parts, `[[`, k)))
  names(res) <- c("estim.naive","estim.bc","se.bc","time.bc")
  saveRDS(res, paste0("n", n, "-res.rds"))
  cat("combined n =", n, ":", length(fs), "chunks\n")
}