# Summarize all completed conditions.
if(.Platform$OS.type=='windows' && !l10n_info()[['UTF-8']])
  invisible(Sys.setlocale('LC_CTYPE','English_United States.utf8'))
script <- grep('^--file=',commandArgs(),value=TRUE)
if(length(script))setwd(dirname(normalizePath(sub('^--file=','',script[1]))))
pilot <- '--pilot' %in% commandArgs(trailingOnly=TRUE)
output <- if(pilot)'pilot' else '.'
runs <- file.path(output,'runs')
results <- file.path(output,'results')
files <- list.files(runs,pattern='^record[.]rds$',recursive=TRUE,full.names=TRUE)
if(!length(files))stop('No completed replications')
d <- do.call(rbind,lapply(files,function(file) {
  required <- file.path(dirname(file),c('data.dat','point.inp','full.inp','point.out','full.out'))
  if(!all(file.exists(required)))stop('Missing input or output for: ',file)
  readRDS(file)
}))
d <- d[order(d$n,d$rep),]
stopifnot(all(d$n %in% c(40,150,450)),all(d$rep %in% 1:500),!anyDuplicated(paste(d$n,d$rep)))
write.csv(d,file.path(results,'Replications.csv'),row.names=FALSE,na='')
write.csv(d[!d$usable|nzchar(d$warning)|nzchar(d$point_warning),],
  file.path(results,'Warnings.csv'),row.names=FALSE,na='')
write.csv(d[!d$usable,],file.path(results,'Excluded.csv'),row.names=FALSE,na='')

# Timing uses successful pairs with matching estimates.
tab1 <- do.call(rbind,lapply(sort(unique(d$n)),function(n) {
  x <- d[d$n==n,];t <- x[x$paired,]
  data.frame(n=n,method='ML',attempted=nrow(x),planned=500,normal=sum(x$normal),
    valid=sum(x$usable),CR=if(nrow(x)==500)mean(x$usable) else NA_real_,
    opg_warning=sum(x$opg_warning),timing_pairs=nrow(t),
    Est_Time=mean(t$point_seconds),SE_Time=mean(t$se_seconds),Total_Time=mean(t$total_seconds),
    negative_SE_differences=sum(t$se_seconds<0),
    max_estimate_gap=if(nrow(t))max(t$estimate_gap) else NA_real_)
}))
write.csv(tab1,file.path(results,'Table1.csv'),row.names=FALSE,na='')

truth <- c(beta1=.4,beta2=.4,beta3=.2,phi21=.3,psi=.5404)
tab2 <- do.call(rbind,lapply(sort(unique(d$n)),function(n) {
  x <- d[d$n==n & d$usable,]
  do.call(rbind,lapply(names(truth),function(par) {
    b <- x[[paste0(par,'_est')]];s <- x[[paste0(par,'_se')]]
    ese <- sd(b);rms.se <- sqrt(mean(s^2))
    data.frame(n=n,method='ML',parameter=par,truth=truth[par],valid=length(b),
      Mean=mean(b),RB=(mean(b)-truth[par])/truth[par],ESE=ese,
      RMS_SE=rms.se,RBSE=(rms.se-ese)/ese,
      C95=mean(abs(b-truth[par])<=qnorm(.975)*s))
  }))
}))
rownames(tab2) <- NULL
write.csv(tab2,file.path(results,'Table2.csv'),row.names=FALSE,na='')
cat('\nConvergence and timing\n');print(tab1,row.names=FALSE,digits=4)
cat('\nParameter recovery\n');print(tab2,row.names=FALSE,digits=4)

# Plain report for the three sample sizes.
complete <- nrow(tab1)==3 && all(tab1$attempted==500)
report <- c('# LMA：Mplus 运行结果','',
  if(complete)'三个样本量均已完成 500 次。' else '当前为试跑或未完成结果，不用于正式汇报。','',
  '## 收敛与耗时','',
  '| n | 有效结果 | 有效收敛率 | 点估计时间（秒） | SE 时间（秒） |',
  '|---:|---:|---:|---:|---:|')
for(i in seq_len(nrow(tab1))) {
  x <- tab1[i,];cr <- if(is.na(x$CR))'—' else sprintf('%.1f%%',100*x$CR)
  report <- c(report,sprintf('| %d | %d/%d | %s | %.4f | %.4f |',
    x$n,x$valid,x$attempted,cr,x$Est_Time,x$SE_Time))
}
report <- c(report,'',
  '有效结果要求正常结束、解可接受且 SE 可用。n = 40 的参数数目超过样本量警告单独记录，不仅因这一警告判为失败。耗时按每份数据两次独立调用计算：先用 NOSERROR，再计算 SE；两次耗时之差作为 SE 耗时。','',
  '## 参数估计','',
  '| n | 参数 | RB | ESE | RBSE | C95 |','|---:|---|---:|---:|---:|---:|')
labels <- c(beta1='β₁',beta3='β₃',phi21='φ₂₁')
for(i in which(tab2$parameter %in% names(labels))) {
  x <- tab2[i,];cov <- sprintf('%.4f',x$C95)
  if(is.finite(x$C95)&&x$C95<.93)cov <- paste0('**',cov,'**')
  report <- c(report,sprintf('| %d | %s | %.4f | %.4f | %.4f | %s |',
    x$n,labels[x$parameter],x$RB,x$ESE,x$RBSE,cov))
}
report <- c(report,'',
  'RB 和 RBSE 为相对偏差；C95 低于 .93 时加粗。完整五个参数见 [Table2.csv](Table2.csv)。', '',
  '[Table1.csv](Table1.csv) 保存完整耗时和有效次数；[Replications.csv](Replications.csv) 保存逐次结果；[Warnings.csv](Warnings.csv) 和 [Excluded.csv](Excluded.csv) 保存警告与无效运行；运行环境见 [session.txt](session.txt)。')
writeLines(enc2utf8(report),file.path(results,'结果总结.md'),useBytes=TRUE)
