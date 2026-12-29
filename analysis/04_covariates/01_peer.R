# INT matrix, retained factor count, output prefix, optional sample/sex TSV
library(peer)
a <- commandArgs(TRUE)
y <- t(as.matrix(read.delim(a[1],row.names=1,check.names=FALSE)))
k <- as.integer(a[2])
stopifnot(k>0,k<=60,k<nrow(y))
set.seed(1)
m <- PEER()
PEER_setPhenoMean(m,y)
PEER_setNk(m,min(60,nrow(y)-1))
PEER_setNmax_iterations(m,10000)
PEER_update(m)
x <- PEER_getX(m)[,seq_len(k),drop=FALSE]
dimnames(x) <- list(rownames(y),paste0("PEER",seq_len(k)))
if (length(a)==4) {
  sex <- read.delim(a[4],row.names=1)[rownames(y),1]
  stopifnot(all(sex %in% 0:1))
  x <- cbind(x,sex)
}
write.table(t(x),paste0(a[3],".cov.tsv"),sep="\t",quote=FALSE,col.names=NA)
write.table(cbind(rownames(x),rownames(x),x),paste0(a[3],".qcovar"),sep="\t",
            quote=FALSE,row.names=FALSE,col.names=FALSE)
