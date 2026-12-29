# expression|psi|pdui, input, output prefix, [sample|gene]
a <- commandArgs(TRUE)
save_matrix <- function(x, suffix) {
  write.table(x,paste0(a[3],suffix),sep="\t",quote=FALSE,col.names=NA)
}
if (a[1]=="expression") {
  library(edgeR)
  f <- read.delim(a[2],comment.char="#",check.names=FALSE,row.names=1)
  x <- as.matrix(f[,6:ncol(f),drop=FALSE])
  colnames(x) <- sub("\\.bam$","",basename(colnames(x)))
  stopifnot(all(f$Length>0),all(colSums(x)>0))
  rate <- x/f$Length
  tpm <- sweep(rate,2,colSums(rate),"/")*1e6
  stopifnot(a[4] %in% c("sample","gene"))
  if (a[4]=="sample") {
    keep <- colMeans(x<6 & tpm<0.1)<=0.2
    x <- x[,keep,drop=FALSE]
    tpm <- tpm[,keep,drop=FALSE]
  } else {
    keep <- rowMeans(tpm>=0.1)>=0.2 & rowMeans(x>=6)>=0.2
    x <- cpm(calcNormFactors(DGEList(x),method="TMM"))[keep,,drop=FALSE]
    tpm <- tpm[keep,,drop=FALSE]
  }
  stopifnot(ncol(x)>1,nrow(x)>0)
  save_matrix(tpm,".tpm.tsv")
  if (a[4]=="sample") x <- cpm(calcNormFactors(DGEList(x),method="TMM"))
} else if (a[1]=="psi") {
  x <- as.matrix(read.table(a[2],header=TRUE,row.names=1,check.names=FALSE))
  den <- matrix(as.numeric(sub(".*/","",x)),nrow(x))
  x[] <- sub("/.*","",x)
  storage.mode(x) <- "numeric"
  x <- x/pmax(den,1)
  n <- ncol(x)
  z <- abs(t(scale(t(x))))
  diverse <- apply(x,1,function(v) length(unique(v)))>=max(10,floor(n/10))
  flat <- rowSums(z<0.25)>=n-3 & rowSums(z>6)<=3
  x <- x[which(rowMeans(x==0)<=0.5 & diverse & !flat),,drop=FALSE]
} else {
  stopifnot(a[1]=="pdui")
  x <- as.matrix(read.delim(a[2],row.names=1,check.names=FALSE))
  x <- x[,colMeans(is.na(x))<=0.8,drop=FALSE]
  x <- x[rowMeans(is.na(x))<=0.5,,drop=FALSE]
  if (anyNA(x)) x <- impute::impute.knn(x)$data
}
stopifnot(!anyDuplicated(colnames(x)),ncol(x)>1,all(is.finite(x)))
x <- x[apply(x,1,sd)>0,,drop=FALSE]
stopifnot(nrow(x)>0)
save_matrix(x,".values.tsv")
rank_norm <- function(v) qnorm((rank(v,ties.method="average")-3/8)/(length(v)+1/4))
y <- t(apply(x,1,rank_norm))
dimnames(y) <- dimnames(x)
save_matrix(y,".int.tsv")
