# Matched dosage matrices, rows = variants, columns = validation samples.
a <- commandArgs(TRUE)
read <- function(p) as.matrix(read.delim(p, row.names=1, check.names=FALSE))
x <- read(a[1])
y <- read(a[2])
id <- intersect(rownames(x), rownames(y))
stopifnot(length(id)>0, setequal(colnames(x), colnames(y)))
x <- x[id,,drop=FALSE]
y <- y[id,colnames(x),drop=FALSE]
r <- vapply(seq_along(id), function(i) {
  ok <- complete.cases(x[i,],y[i,])
  if (sum(ok)<3 || sd(x[i,ok])==0 || sd(y[i,ok])==0) return(NA_real_)
  cor(x[i,ok],y[i,ok])
}, 0.0)
print(c(variants=sum(is.finite(r)), median=median(r,na.rm=TRUE)))
