# Shared functions for the MIRT 5x2 simulation with ML
read_alerts <- function(txt) {
  blocks <- strsplit(paste(txt, collapse = "\n"), "\n[ \t\r]*\n")[[1]]
  blocks <- trimws(gsub("[ \t\r\n]+", " ", blocks))
  hit <- grepl(
    "WARNING:|\\*\\*\\* (WARNING|ERROR)|THE MODEL ESTIMATION DID NOT|STANDARD ERRORS.*COULD NOT|NO CONVERGENCE|ESTIMATES CANNOT BE TRUSTED",
    blocks
  )
  paste(unique(blocks[hit]), collapse = " | ")
}

fatal_alert <- function(x) {
  grepl(
    "DID NOT (CONVERGE|TERMINATE)|NO CONVERGENCE|NOT POSITIVE DEFINITE|COULD NOT BE COMPUTED|NOT CONVERGED|UNTRUSTWORTHY|SINGULAR|NON-POSITIVE|CANNOT BE TRUSTED",
    toupper(x)
  )
}

get_par <- function(pars, header, param) {
  i <- which(trimws(pars$paramHeader) == header & trimws(pars$param) == param)
  if (length(i) != 1L) {
    return(c(est = NA_real_, se = NA_real_))
  }
  c(est = pars$est[i], se = pars$se[i])
}

read_fit2 <- function(path, mode) {
  get_resid_var <- function(pars, factor) {
    i <- which(
      grepl("Residual[.]Variances?", trimws(pars$paramHeader), ignore.case = TRUE) &
        trimws(pars$param) == factor
    )
    if (length(i) != 1L) {
      return(NA_real_)
    }
    pars$est[i]
  }

  ans <- list(
    ok = FALSE, normal = FALSE, admissible = FALSE, se_ok = FALSE,
    warning = "", reason = "", version = "", elapsed = NA_real_,
    estimate = setNames(rep(NA_real_, 4), c("beta11", "beta15", "phi21", "psi21")),
    se = setNames(rep(NA_real_, 4), c("beta11", "beta15", "phi21", "psi21"))
  )

  if (!file.exists(path)) {
    ans$reason <- "Missing Mplus output"
    return(ans)
  }

  txt <- readLines(path, warn = FALSE)
  ans$warning <- read_alerts(txt)

  vline <- grep("^Mplus VERSION", txt)
  if (length(vline)) ans$version <- sub("^Mplus VERSION +", "", txt[vline[1]])

  time.line <- grep("Elapsed Time:", txt, value = TRUE)
  if (length(time.line)) {
    hh <- as.numeric(strsplit(trimws(sub(".*Elapsed Time:", "", tail(time.line, 1))), ":", fixed = TRUE)[[1]])
    if (length(hh) == 3) ans$elapsed <- sum(hh * c(3600, 60, 1))
  }

  fit <- tryCatch(
    suppressWarnings(MplusAutomation::readModels(
      path,
      what = c("parameters", "summaries", "warnings", "errors"),
      quiet = TRUE
    )),
    error = function(e) e
  )
  if (inherits(fit, "error")) {
    ans$reason <- conditionMessage(fit)
    return(ans)
  }

  errors <- paste(unlist(fit$errors), collapse = " | ")
  fatal <- any(fatal_alert(c(ans$warning, errors)))

  if (mode == "point") {
    ans$normal <- any(trimws(txt) == "MODEL RESULTS") &&
      any(grepl("Elapsed Time:", txt))
  } else {
    ans$normal <- any(grepl("^THE MODEL ESTIMATION TERMINATED NORMALLY", trimws(txt)))
  }

  pars <- fit$parameters$unstandardized
  if (is.null(pars)) {
    ans$reason <- "No parameter table"
    return(ans)
  }

  p11 <- get_par(pars, "F6.ON", "F1")
  p15 <- get_par(pars, "F6.ON", "F5")
  p21 <- get_par(pars, "F1.WITH", "F2")
  psi <- get_par(pars, "F6.WITH", "F7")

  ans$estimate[] <- c(p11["est"], p15["est"], p21["est"], psi["est"])
  if (mode == "full") {
    ans$se[] <- c(p11["se"], p15["se"], p21["se"], psi["se"])
  }

  psi6 <- get_resid_var(pars, "F6")
  psi7 <- get_resid_var(pars, "F7")
  psi21 <- unname(psi["est"])
  tol <- 1e-8

  resid_det <- if (all(is.finite(c(psi6, psi7, psi21)))) {
    psi6 * psi7 - psi21^2
  } else {
    NA_real_
  }

  ans$admissible <-
    all(is.finite(ans$estimate)) &&
      abs(ans$estimate["phi21"]) < 1 - tol &&
      is.finite(psi6) && psi6 > tol &&
      is.finite(psi7) && psi7 > tol &&
      is.finite(psi21) &&
      is.finite(resid_det) && resid_det > tol

  ans$se_ok <- mode == "full" &&
    all(is.finite(ans$se)) && all(ans$se > 0) && all(ans$se < 999)

  ans$ok <- ans$normal && ans$admissible && !fatal &&
    (mode == "point" || ans$se_ok)

  if (!is.finite(psi6) || !is.finite(psi7)) {
    ans$reason <- "Residual variances unavailable"
  } else if (psi6 <= tol || psi7 <= tol) {
    ans$reason <- "Heywood case: non-positive residual variance"
  } else if (!is.finite(resid_det) || resid_det <= tol) {
    ans$reason <- "Residual covariance matrix not positive definite"
  } else if (!ans$ok) {
    ans$reason <- paste(c(
      if (!ans$normal) "Not normally converged",
      if (!ans$admissible) "Inadmissible estimate",
      if (fatal) "Estimation warning",
      if (mode == "full" && !ans$se_ok) "SE unavailable"
    ), collapse = "; ")
  }

  ans
}

make_input2 <- function(n, rep, mode, processors) {
  c(
    sprintf("TITLE: MIRT 5x2 ML n=%d replication %d;", n, rep),
    "DATA: FILE = data.dat;",
    "VARIABLE:",
    "  NAMES = x1-x105;",
    "  USEVAR = x1-x105;",
    "  CATEGORICAL = x1-x105;",
    "ANALYSIS:",
    "  ESTIMATOR = ML;",
    "  LINK = LOGIT;",
    sprintf("  PROCESSORS = %d;", processors),
    "  INTEGRATION = MONTECARLO(2000);",
    "  MCSEED = 123;",
    "MODEL:",
    "  ! Fixed-variance identification: LV variances = 1; all loadings free.",
    "  f1 BY x1* x2-x15;",
    "  f2 BY x16* x17-x30;",
    "  f3 BY x31* x32-x45;",
    "  f4 BY x46* x47-x60;",
    "  f5 BY x61* x62-x75;",
    "  f6 BY x76* x77-x90;",
    "  f7 BY x91* x92-x105;",
    "  f1@1; f2@1; f3@1; f4@1; f5@1;",
    "  ! Structural model",
    "  f6 ON f1-f5(b1-b5);",
    "  f7 ON f1-f5(b6-b10);",
    "  ! Predictor-side interfactor correlations",
    "  f1 WITH f2 (p12);",
    "  f1 WITH f3 (p13);",
    "  f1 WITH f4 (p14);",
    "  f1 WITH f5 (p15);",
    "  f2 WITH f3 (p23);",
    "  f2 WITH f4 (p24);",
    "  f2 WITH f5 (p25);",
    "  f3 WITH f4 (p34);",
    "  f3 WITH f5 (p35);",
    "  f4 WITH f5 (p45);",
    "  ! Outcome residual variance",
    "  f6 (psi6);",
    "  f7 (psi7);",
    "  ! Outcome residual covariance psi21",
    "  f6 WITH f7;",
    "MODEL CONSTRAINT:",
    "  NEW(var_f6 var_f7);",
    "  var_f6 = b1**2 + b2**2 + b3**2 + b4**2 + b5**2",
    "         + 2*b1*b2*p12 + 2*b1*b3*p13 + 2*b1*b4*p14 + 2*b1*b5*p15",
    "         + 2*b2*b3*p23 + 2*b2*b4*p24 + 2*b2*b5*p25",
    "         + 2*b3*b4*p34 + 2*b3*b5*p35",
    "         + 2*b4*b5*p45",
    "         + psi6;",
    "  var_f7 = b6**2 + b7**2 + b8**2 + b9**2 + b10**2",
    "         + 2*b6*b7*p12 + 2*b6*b8*p13 + 2*b6*b9*p14 + 2*b6*b10*p15",
    "         + 2*b7*b8*p23 + 2*b7*b9*p24 + 2*b7*b10*p25",
    "         + 2*b8*b9*p34 + 2*b8*b10*p35",
    "         + 2*b9*b10*p45",
    "         + psi7;",
    "  0 = var_f6 - 1;",
    "  0 = var_f7 - 1;",
    if (mode == "point") "OUTPUT: TECH1 NOSERROR;" else "OUTPUT: TECH1;"
  )
}

run_one <- function(folder, mode, mplus) {
  before <- getwd()
  on.exit(setwd(before))
  setwd(folder)
  console <- paste0(mode, ".console.log")
  start <- Sys.time()
  status <- system2(mplus, shQuote(paste0(mode, ".inp")), stdout = console, stderr = console)
  elapsed <- as.numeric(difftime(Sys.time(), start, units = "secs"))
  if (file.exists(paste0(mode, ".out")) && status == 0) unlink(console)
  list(seconds = elapsed, exit = status)
}

run_pair2 <- function(folder, n, rep, mplus) {
  # point: NOSERROR；full: + SE
  point.time <- run_one(folder, "point", mplus)
  full.time <- run_one(folder, "full", mplus)

  point <- read_fit2(file.path(folder, "point.out"), "point")
  full <- read_fit2(file.path(folder, "full.out"), "full")

  gap <- if (all(is.finite(c(point$estimate, full$estimate)))) {
    max(abs(point$estimate - full$estimate))
  } else {
    NA_real_
  }

  paired <- point$ok && full$ok &&
    point.time$exit == 0 && full.time$exit == 0 &&
    is.finite(gap) && gap < 1e-6

  row <- data.frame(
    n = n, rep = rep,
    normal = full$normal,
    admissible = full$admissible,
    se_ok = full$se_ok,
    converged = full$ok && full.time$exit == 0,
    point_ok = point$ok && point.time$exit == 0,
    paired = paired,
    point_seconds = point.time$seconds,
    total_seconds = full.time$seconds,
    se_seconds = full.time$seconds - point.time$seconds,
    point_mplus_seconds = point$elapsed,
    total_mplus_seconds = full$elapsed,
    estimate_gap = gap,
    point_exit = point.time$exit,
    full_exit = full.time$exit,
    reason = full$reason,
    point_reason = point$reason,
    warning = full$warning,
    point_warning = point$warning,
    mplus_version = full$version,
    stringsAsFactors = FALSE
  )

  for (nm in names(full$estimate)) {
    row[[paste0(nm, "_est")]] <- full$estimate[nm]
    row[[paste0(nm, "_se")]] <- full$se[nm]
  }
  row
}

suppressPackageStartupMessages(library(MplusAutomation))

mplus <- Sys.getenv("MPLUS_EXE", "/opt/mplus/8.11/mplus")
stopifnot(file.exists(mplus))
processors <- 1L
manifest <- list()

samples <- c(100L, 200L, 500L, 1000L)
reps <- 1:500

project_root <- normalizePath(getwd())

dir.create("runs", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

for (n in samples) {
  for (r in 1:500) {
    folder <- file.path("runs", paste0("n", n), sprintf("rep%03d", r))
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)

    datfile <- file.path(folder, "data.dat")
    src <- file.path("data", paste0("n", n), paste0("rep", r, ".csv"))

    if (!file.exists(datfile)) {
      dat <- read.csv(src, check.names = FALSE)
      stopifnot(
        nrow(dat) == n,
        ncol(dat) == 105,
        identical(names(dat), paste0("x", 1:105)),
        all(is.finite(as.matrix(dat))),
        all(as.matrix(dat) %in% c(0, 1))
      )
      writeLines(gsub(",", " ", readLines(src, warn = FALSE)[-1], fixed = TRUE), datfile)
    }

    for (mode in c("point", "full")) {
      expected <- make_input2(n, r, mode, processors)
      file <- file.path(folder, paste0(mode, ".inp"))
      if (file.exists(file)) {
        stopifnot(identical(readLines(file, warn = FALSE), expected))
      } else {
        writeLines(expected, file)
      }
    }

    manifest[[length(manifest) + 1L]] <- data.frame(
      n = n,
      rep = r,
      input = datfile,
      input_md5 = unname(tools::md5sum(datfile))
    )
  }
}

write.csv(do.call(rbind, manifest), "results/data_manifest.csv", row.names = FALSE)

# Run replications ------------------------------------------------------------
suppressPackageStartupMessages(library(future.apply))

n_workers <- 50L
plan(multisession, workers = n_workers)
cat(sprintf("Parallel plan: %d multisession workers\n", n_workers))
flush.console()

tasks <- expand.grid(n = samples, rep = reps, stringsAsFactors = FALSE)

future_lapply(seq_len(nrow(tasks)), function(i) {
  suppressPackageStartupMessages(library(MplusAutomation))
  setwd(project_root)

  n <- tasks$n[i]
  r <- tasks$rep[i]
  folder <- file.path("runs", paste0("n", n), sprintf("rep%03d", r))
  record <- file.path(folder, "record.rds")
  if (file.exists(record)) {
    return(NULL)
  }

  result <- run_pair2(folder, n, r, mplus)
  saveRDS(result, record)

  logfile <- file.path("results", sprintf("worker_pid%d.log", Sys.getpid()))
  cat(
    format(Sys.time(), "%H:%M:%S"),
    sprintf(
      "n=%d rep=%d ok=%s point=%.1fs se=%.1fs\n",
      n, r, result$converged, result$point_seconds, result$se_seconds
    ),
    file = logfile, append = TRUE
  )
  NULL
}, future.seed = FALSE, future.scheduling = 1) # [UPDATED] NULL -> FALSE

plan(sequential)

# Summarize -------------------------------------------------------------------
files <- list.files("runs", pattern = "record\\.rds$", recursive = TRUE, full.names = TRUE)
stopifnot(length(files) > 0)
res <- do.call(rbind, lapply(files, readRDS))

num_cols <- c(
  paste0(c("beta11", "beta15", "phi21", "psi21"), "_est"),
  paste0(c("beta11", "beta15", "phi21", "psi21"), "_se"),
  "point_seconds", "total_seconds", "se_seconds",
  "point_mplus_seconds", "total_mplus_seconds", "estimate_gap"
)
for (cc in num_cols) {
  if (cc %in% names(res)) res[[cc]] <- as.numeric(res[[cc]])
}

for (cc in c("normal", "admissible", "se_ok", "converged", "point_ok", "paired")) {
  if (cc %in% names(res)) res[[cc]] <- as.logical(res[[cc]])
}

true <- c(
  beta11 = 0.1,
  beta15 = 0.3,
  phi21  = 0.3,
  psi21  = -0.1575
)

params <- names(true)
out <- list()

for (n in sort(unique(res$n))) {
  d <- res[res$n == n, , drop = FALSE]

  conv_rate <- mean(d$converged %in% TRUE, na.rm = TRUE)
  point_ok_rate <- mean(d$point_ok %in% TRUE, na.rm = TRUE)
  paired_rate <- mean(d$paired %in% TRUE, na.rm = TRUE)

  mean_point_seconds <- mean(d$point_seconds, na.rm = TRUE)
  mean_se_seconds <- mean(d$se_seconds, na.rm = TRUE)
  mean_total_seconds <- mean(d$total_seconds, na.rm = TRUE)

  for (p in params) {
    est <- d[[paste0(p, "_est")]]
    se <- d[[paste0(p, "_se")]]

    use_est <- d$converged %in% TRUE & is.finite(est)
    use_se <- use_est & is.finite(se) & se > 0 & se < 999

    mean_est <- if (sum(use_est) > 0) mean(est[use_est]) else NA_real_
    rb <- if (is.finite(mean_est)) (mean_est - true[p]) / true[p] else NA_real_

    ese <- if (sum(use_est) > 1) sd(est[use_est]) else NA_real_
    mean_se <- if (sum(use_se) > 0) mean(se[use_se]) else NA_real_

    rbse <- if (is.finite(ese) && ese > 0 && is.finite(mean_se)) mean_se / ese - 1 else NA_real_

    c95 <- if (sum(use_se) > 0) {
      mean(abs(est[use_se] - true[p]) <= 1.96 * se[use_se])
    } else {
      NA_real_
    }

    out[[length(out) + 1L]] <- data.frame(
      n = n,
      parameter = p,
      true = true[p],
      n_success = sum(use_est),
      conv_rate = conv_rate,
      point_ok_rate = point_ok_rate,
      paired_rate = paired_rate,
      mean_est = mean_est,
      RB = rb,
      ESE = ese,
      mean_SE = mean_se,
      RBSE = rbse,
      C95 = c95,
      mean_point_seconds = mean_point_seconds,
      mean_se_seconds = mean_se_seconds,
      mean_total_seconds = mean_total_seconds,
      row.names = NULL
    )
  }
}

summary_tab <- do.call(rbind, out)
write.csv(summary_tab, "results/summary_focal.csv", row.names = FALSE)

cat("\n===== Focal parameter summary =====\n")
print(summary_tab, digits = 4)

# Failure reasons -------------------------------------------------------------
fail <- res[!(res$converged %in% TRUE), , drop = FALSE]
if (nrow(fail) > 0) {
  fail_tab <- aggregate(
    rep ~ n + reason,
    data = fail,
    FUN = length
  )
  names(fail_tab)[names(fail_tab) == "rep"] <- "n_fail"
  write.csv(fail_tab, "results/failure_reasons.csv", row.names = FALSE)
  cat("\n===== Failure reasons =====\n")
  print(fail_tab)
}
