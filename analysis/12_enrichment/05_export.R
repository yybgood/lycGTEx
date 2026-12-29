# Pooled expression, splicing, APA summary tables and output CSV (one method per run).
a <- commandArgs(TRUE)
types <- c("PCGsAndLncRNAalleqtl","leafcutterSqtl","3utr")
out <- lapply(seq_along(types),function(i) {
  x <- read.delim(a[i],row.names=1)
  tissue <- rownames(x)
  tissue[tissue=="overall"] <- "All"
  data.frame(QTL_type=types[i],Tissue=tissue,mean_OR=x$estimate,se_OR=x$se,
             Lower_CI=x$estimate-1.96*x$se,Upper_CI=x$estimate+1.96*x$se)
})
write.csv(do.call(rbind,out),a[4],row.names=FALSE)
