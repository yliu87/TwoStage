# LMA: one-stage ML, n = 40, 150, 450.
if(.Platform$OS.type=='windows' && !l10n_info()[['UTF-8']])
  invisible(Sys.setlocale('LC_CTYPE','English_United States.utf8'))
script <- grep('^--file=',commandArgs(),value=TRUE)
if(length(script))setwd(dirname(normalizePath(sub('^--file=','',script[1]))))
suppressPackageStartupMessages(library(MplusAutomation))
source('Functions.R')

# Settings --------------------------------------------------------------------
default.mplus <- if(.Platform$OS.type=='windows') 'D:/Software/Mplus/Mplus.exe' else '/opt/mplus/8.11/mplus'
mplus <- Sys.getenv('MPLUS_EXE',default.mplus)
samples <- c(40L,150L,450L)
pilot <- '--pilot' %in% commandArgs(trailingOnly=TRUE)
reps <- if(pilot)1:3 else 1:500
output <- if(pilot)'pilot' else '.'
runs <- file.path(output,'runs')
results <- file.path(output,'results')
stopifnot(file.exists(mplus))
dir.create(runs,recursive=TRUE,showWarnings=FALSE)
dir.create(results,recursive=TRUE,showWarnings=FALSE)
cpu <- if(file.exists('/proc/cpuinfo'))
  head(grep('^model name',readLines('/proc/cpuinfo',warn=FALSE),value=TRUE),1) else
  Sys.getenv('PROCESSOR_IDENTIFIER')
writeLines(c(capture.output(sessionInfo()),'',capture.output(Sys.info()),
  paste('Mplus:',mplus),paste('CPU:',cpu),paste('Logical processors:',parallel::detectCores()),
  'Each Mplus analysis uses 1 processor; replications run sequentially.',
  'ML; TYPE=RANDOM; ALGORITHM=INTEGRATION; default quadrature and convergence.',
  'Loading starts: n=40 uses 1; n=150 and 450 retain the original default starts.',
  'Timing: elapsed time of each Mplus call; SE time = full time - NOSERROR time.'),
  file.path(results,'session.txt'))

# Input files -----------------------------------------------------------------
manifest <- list()
for(n in samples)for(r in reps) {
  folder <- file.path(runs,paste0('n',n,'high'),sprintf('rep%03d',r))
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  src <- file.path('data',paste0('n',n,'high'),paste0('rep',r,'.csv'))
  dat <- read.csv(src,check.names=FALSE)
  stopifnot(nrow(dat)==n,ncol(dat)==15,
    identical(names(dat),paste0('x',1:15)),all(is.finite(as.matrix(dat))))
  datfile <- file.path(folder,'data.dat')
  expected <- gsub(',',' ',readLines(src,warn=FALSE)[-1],fixed=TRUE)
  if(file.exists(datfile))stopifnot(identical(readLines(datfile,warn=FALSE),expected))
  else writeLines(expected,datfile)
  for(mode in c('point','full')) {
    expected <- make_input(n,r,mode)
    inp <- file.path(folder,paste0(mode,'.inp'))
    if(file.exists(inp))stopifnot(identical(readLines(inp,warn=FALSE),expected))
    else writeLines(expected,inp)
  }
  manifest[[length(manifest)+1]] <- data.frame(n=n,rep=r,source=src,
    source_md5=unname(tools::md5sum(src)),input=datfile,input_md5=unname(tools::md5sum(datfile)))
}
write.csv(do.call(rbind,manifest),file.path(results,'data_manifest.csv'),row.names=FALSE)

# Run and save each pair. Existing records allow an interrupted run to resume. --
for(n in samples)for(r in reps) {
  folder <- file.path(runs,paste0('n',n,'high'),sprintf('rep%03d',r))
  record <- file.path(folder,'record.rds')
  if(file.exists(record))next
  result <- run_pair(folder,n,r,mplus)
  saveRDS(result,record)
  if(r<=3||r%%10==0||!result$usable) {
    cat(sprintf('n=%d rep=%d: usable=%s, point=%.3fs, SE=%.3fs\n',
      n,r,result$usable,result$point_seconds,result$se_seconds))
    flush.console()
  }
}
source('Summarize.R',encoding='UTF-8')
