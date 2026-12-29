# One permutation winner per gene in a tissue and modality.
a <- commandArgs(TRUE)
x <- read.delim(a[1],check.names=FALSE)
stopifnot(nrow(x)>0,all(is.finite(x$pval_beta)),all(x$beta_shape1>0),all(x$beta_shape2>0))
x$qval <- p.adjust(x$pval_beta,"BH")
x$significant <- x$qval<0.05
pt <- max(c(0,x$pval_beta[x$significant]))
x$pval_nominal_threshold <- qbeta(pt,x$beta_shape1,x$beta_shape2)
out <- gzfile(a[2],"wt")
write.table(x,out,quote=FALSE,row.names=FALSE,sep="\t")
close(out)
