# Local and distal signals across tissues. Each row represents a tested pair.
a <- commandArgs(TRUE)
x <- read.delim(a[1])
x <- subset(x,cis_fdr<0.05 & trans_fdr<0.05 & cis_chr==variant_chr & abs(tss-pos)<=1e6)
x$shared <- x$pp4>=0.8
x$class <- ifelse(x$cis_type==x$trans_type,"same","cross")
write.table(x,a[2],sep="\t",quote=FALSE,row.names=FALSE)
print(length(unique(x$trans_id[which(x$shared)])))
