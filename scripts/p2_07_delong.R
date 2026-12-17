suppressMessages(library(pROC))
d <- read.csv(file.path(Sys.getenv('PROJECT_ROOT','.'), '审稿_20261027/analysis/v6/previews/diag_multi_rds.csv'))
out <- data.frame()
for (co in c('GSE25097','GSE63898')) {
  g <- d[d$cohort==co & d$contrast=='HCC vs cirrhosis',]
  y <- g$label
  for (comp in c('GPC3','AFP')) {
    keep <- complete.cases(g$QARS1, g[[comp]])
    yy <- y[keep]; q1 <- g$QARS1[keep]; q2 <- g[[comp]][keep]
    r1 <- roc(yy, q1, direction='<', quiet=TRUE); r2 <- roc(yy, q2, direction='<', quiet=TRUE)
    tt <- roc.test(r1, r2, method='delong', paired=TRUE)
    out <- rbind(out, data.frame(cohort=co, comparison=paste0('QARS1 vs ',comp), n_case=sum(yy==1), n_ctrl=sum(yy==0), n=length(yy),
      AUC_QARS1=round(auc(r1),3), AUC_comp=round(auc(r2),3), delta=round(auc(r1)-auc(r2),3),
      delta_lo=round(tt$conf.int[1],3), delta_hi=round(tt$conf.int[2],3), P=signif(tt$p.value,3)))
  }
}
write.csv(out,'outputs/p2_07_delong_comparisons.csv',row.names=FALSE); print(out)
