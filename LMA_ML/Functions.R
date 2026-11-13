# Shared functions for the Mplus simulation.
alert_blocks <- function(txt) {
  blocks <- strsplit(paste(txt,collapse='\n'),'\n[ \t\r]*\n')[[1]]
  trimws(gsub('[ \t\r\n]+',' ',blocks))
}

read_alerts <- function(txt) {
  blocks <- alert_blocks(txt)
  hit <- grepl('WARNING:|\\*\\*\\* (WARNING|ERROR)|THE MODEL ESTIMATION DID NOT|THE STANDARD ERRORS OF THE MODEL PARAMETER ESTIMATES MAY NOT|STANDARD ERRORS.*COULD NOT|NO CONVERGENCE|ESTIMATES CANNOT BE TRUSTED|NOTE THAT THE NUMBER OF PARAMETERS',blocks)
  paste(unique(blocks[hit]),collapse=' | ')
}

fatal_alert <- function(x, allow_opg=FALSE) {
  blocks <- strsplit(paste(x,collapse=' | '),' | ',fixed=TRUE)[[1]]
  # With ML/observed information and p > n, keep the OPG warning as a separate flag.
  if(allow_opg)blocks <- blocks[!grepl('^THE STANDARD ERRORS.*FIRST-ORDER DERIVATIVE PRODUCT MATRIX',blocks)]
  any(grepl('DID NOT (CONVERGE|TERMINATE)|NO CONVERGENCE|NOT POSITIVE DEFINITE|COULD NOT BE COMPUTED|NOT CONVERGED|UNTRUSTWORTHY|NOT BE TRUSTWORTHY|SINGULAR|NON-POSITIVE|CANNOT BE TRUSTED|\\*\\*\\* ERROR',toupper(blocks)))
}

read_fit <- function(path, mode) {
  ans <- list(ok=FALSE, normal=FALSE, admissible=FALSE, se_ok=FALSE,
              warning='', reason='', version='', loglik=NA_real_, elapsed=NA_real_,
              opg_warning=FALSE, parameters_gt_n=FALSE, other_problem=FALSE,
              estimate=setNames(rep(NA_real_,5),c('beta1','beta2','beta3','phi21','psi')),
              se=setNames(rep(NA_real_,5),c('beta1','beta2','beta3','phi21','psi')))
  if(!file.exists(path)) { ans$reason <- 'Missing Mplus output'; return(ans) }
  txt <- readLines(path,warn=FALSE)
  ans$warning <- read_alerts(txt)
  ans$opg_warning <- any(grepl('FIRST-ORDER DERIVATIVE PRODUCT MATRIX',txt,fixed=TRUE))
  ans$parameters_gt_n <- any(grepl('NOTE THAT THE NUMBER OF PARAMETERS IS GREATER THAN THE SAMPLE SIZE',txt,fixed=TRUE))
  allow.opg <- ans$parameters_gt_n && any(grepl('^Estimator +ML *$',trimws(txt))) &&
               any(grepl('^Information matrix +OBSERVED *$',trimws(txt)))
  ans$other_problem <- fatal_alert(ans$warning,allow.opg)
  ans$version <- sub('^Mplus VERSION +','',txt[grep('^Mplus VERSION',txt)[1]])
  ans$normal <- any(grepl('^THE MODEL ESTIMATION TERMINATED NORMALLY',trimws(txt)))
  time.line <- grep('Elapsed Time:',txt,value=TRUE)
  if(length(time.line)) {
    hh <- as.numeric(strsplit(trimws(sub('.*Elapsed Time:','',tail(time.line,1))),':',fixed=TRUE)[[1]])
    if(length(hh)==3)ans$elapsed <- sum(hh*c(3600,60,1))
  }
  fit <- tryCatch(suppressWarnings(MplusAutomation::readModels(path,
           what=c('parameters','tech1','summaries','warnings','errors'),quiet=TRUE)),
           error=function(e)e)
  if(inherits(fit,'error')) {ans$reason<-conditionMessage(fit);return(ans)}
  errors <- paste(unlist(fit$errors),collapse=' | ')
  saved <- sub('\\.out$','_results.dat',path)
  if(nzchar(errors)||!file.exists(saved)) {
    ans$reason <- if(nzchar(errors))errors else if(ans$other_problem)
                     'Estimation did not terminate normally; see warning' else 'Missing saved parameter results'
    return(ans)
  }
  raw <- tryCatch(scan(saved,what='',quiet=TRUE),error=function(e)character())
  # Fortran may omit E in three-digit exponents, including unused NOSERROR SEs.
  raw <- gsub('^([+-]?[0-9.]+)([+-][0-9]{3})$','\\1E\\2',raw)
  val <- suppressWarnings(as.numeric(raw))
  spec <- fit$tech1$parameterSpecification
  if(length(val)!=104L || is.null(spec$beta) || is.null(spec$psi)) {
    ans$reason <- 'Unexpected saved-result layout'; return(ans)
  }
  # Parameter numbers are read from TECH1, not from printed row positions.
  b <- spec$beta['F3',c('F1','F2','MOD')]
  cv <- max(spec$psi['F1','F2'],spec$psi['F2','F1'],na.rm=TRUE)
  ind <- as.integer(c(b,cv,spec$psi['F3','F3']))
  stopifnot(all(ind>0),val[99]==49,
            spec$lambda['X1','F1']==0,spec$lambda['X6','F2']==0,
            spec$lambda['X11','F3']==0,
            spec$psi['F1','F1']>0,spec$psi['F2','F2']>0)
  ans$estimate[] <- val[ind]
  if(mode=='full')ans$se[] <- val[49+ind]
  ans$loglik <- val[100]
  v1 <- val[spec$psi['F1','F1']];v2 <- val[spec$psi['F2','F2']]
  indicator.var <- val[diag(spec$theta)]
  ans$admissible <- all(is.finite(val[1:49])) &&
    all(indicator.var>0) && v1>0 && v2>0 &&
    v1*v2-ans$estimate['phi21']^2>0 && ans$estimate['psi']>0
  # NOSERROR does not print the normal-termination sentence in Mplus 8.11.
  fatal <- fatal_alert(c(ans$warning,errors),allow.opg)
  point.done <- any(trimws(txt)=='MODEL RESULTS') && is.finite(ans$loglik) &&
                any(grepl('Elapsed Time:',txt)) && !fatal
  if(mode=='point')ans$normal <- point.done
  ans$se_ok <- mode=='full' && all(is.finite(val[50:98])) && all(val[50:98]>0) && all(val[50:98]<999)
  ans$ok <- ans$normal && ans$admissible && !fatal && (mode=='point'||ans$se_ok)
  if(!ans$ok)ans$reason <- paste(c(if(!ans$normal)'Not normally converged',
    if(!ans$admissible)'Inadmissible estimate',if(fatal)'Estimation warning',
    if(mode=='full'&&!ans$se_ok)'SE unavailable'),collapse='; ')
  ans
}

make_input <- function(n,rep,mode) {
  # Retain the loading starting values used for each sample-size condition.
  start <- if(n==40) '1' else ''
  c(sprintf('TITLE: LMA n=%d high reliability, replication %d;',n,rep),
    'DATA: FILE = data.dat;',
    'VARIABLE: NAMES = x1-x15;',
    'ANALYSIS:', '  ESTIMATOR = ML;', '  TYPE = RANDOM;',
    '  ALGORITHM = INTEGRATION;', '  PROCESSORS = 1;',
    'MODEL:',
    '  ! Marker loadings fixed; factor variances freely estimated.',
    sprintf('  f1 BY x1@1 x2-x5*%s;',start),
    sprintf('  f2 BY x6@1 x7-x10*%s;',start),
    sprintf('  f3 BY x11@1 x12-x15*%s;',start), '  f1*; f2*; f3*;',
    '  f1 WITH f2;', '  mod | f1 XWITH f2;', '  f3 ON f1 f2 mod;',
    if(mode=='point')'OUTPUT: TECH1 NOSERROR;' else 'OUTPUT: TECH1;',
    sprintf('SAVEDATA: RESULTS = %s_results.dat;',mode))
}

run_one <- function(folder,mode,mplus) {
  before <- getwd();on.exit(setwd(before));setwd(folder)
  console <- paste0(mode,'.console.log')
  start <- Sys.time()
  status <- system2(mplus,shQuote(paste0(mode,'.inp')),stdout=console,stderr=console)
  elapsed <- as.numeric(difftime(Sys.time(),start,units='secs'))
  if(file.exists(paste0(mode,'.out')) && status==0)unlink(console)
  list(seconds=elapsed,exit=status)
}

run_pair <- function(folder,n,rep,mplus) {
  # The two runs start independently with identical settings except NOSERROR.
  point.time <- run_one(folder,'point',mplus)
  full.time <- run_one(folder,'full',mplus)
  point <- read_fit(file.path(folder,'point.out'),'point')
  full <- read_fit(file.path(folder,'full.out'),'full')
  gap <- if(all(is.finite(c(point$estimate,full$estimate))))
           max(abs(point$estimate-full$estimate)) else NA_real_
  paired <- point$ok && full$ok && point.time$exit==0 && full.time$exit==0 &&
            is.finite(gap) && gap<1e-6
  row <- data.frame(n=n,rep=rep,normal=full$normal,admissible=full$admissible,
       se_ok=full$se_ok,usable=full$ok && full.time$exit==0,
       opg_warning=full$opg_warning,parameters_gt_n=full$parameters_gt_n,
       other_problem=full$other_problem,
       warning_free=full$ok && full.time$exit==0 && !nzchar(full$warning),
       point_ok=point$ok && point.time$exit==0,paired=paired,
       point_seconds=point.time$seconds,total_seconds=full.time$seconds,
       se_seconds=full.time$seconds-point.time$seconds,
       point_mplus_seconds=point$elapsed,total_mplus_seconds=full$elapsed,
       estimate_gap=gap,point_loglik=point$loglik,full_loglik=full$loglik,
       point_exit=point.time$exit,full_exit=full.time$exit,
       reason=full$reason,point_reason=point$reason,
       warning=full$warning,point_warning=point$warning,
       mplus_version=full$version,stringsAsFactors=FALSE)
  for(nm in names(full$estimate)) {
    row[[paste0(nm,'_est')]] <- full$estimate[nm]
    row[[paste0(nm,'_se')]] <- full$se[nm]
  }
  row
}

