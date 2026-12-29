# Independent hits (variant, beta) and ALT dosage matrix with variant row names.
a <- commandArgs(TRUE)
x <- read.delim(a[1])
d <- as.matrix(read.delim(a[2],row.names=1,check.names=FALSE))
stopifnot(all(x$variant %in% rownames(d)))
x$contribution <- x$beta^2*apply(d[x$variant,,drop=FALSE],1,var,na.rm=TRUE)
write.table(x,a[3],sep="\t",quote=FALSE,row.names=FALSE)
