# One conditional signal per file. Match the LD-first normalization in the analysis code.
a <- commandArgs(TRUE)
x <- read.delim(a[1])
x <- subset(x,is.finite(z) & r2>=0.3)
stopifnot(nrow(x)>0,!anyDuplicated(x$variant_id))
w <- x$z^2/2
x$PP <- exp(w-max(w))/sum(exp(w-max(w)))
x <- x[order(-x$PP,x$variant_id),]
x$cumPP <- cumsum(x$PP)
x$credible <- seq_len(nrow(x))<=which(x$cumPP>=0.95)[1]
write.table(x,a[2],sep="\t",row.names=FALSE,quote=FALSE)
