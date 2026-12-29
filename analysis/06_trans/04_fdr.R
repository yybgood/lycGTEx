# Pooled independent hits (feature, SNP, P) and GEC counts (feature, k) for all tests.
a <- commandArgs(TRUE)
x <- read.delim(a[1])
m <- read.delim(a[2])
stopifnot(!anyDuplicated(m$feature),all(m$k>=1),all(x$feature %in% m$feature))
x$adjusted <- pmin(1,x$P*m$k[match(x$feature,m$feature)])
top <- tapply(x$adjusted,x$feature,min)
q <- p.adjust(top,"BH",n=nrow(m))
x$feature_fdr <- q[match(x$feature,names(top))]
write.table(x,a[3],sep="\t",quote=FALSE,row.names=FALSE)
