# tpm|psi|pdui, combined complete matrix, scores.tsv
a <- commandArgs(TRUE)
x <- as.matrix(read.delim(a[2],row.names=1,check.names=FALSE))
if (a[1]=="tpm") x <- log2(1+x)
pc <- prcomp(t(x[apply(x,1,sd)>0,,drop=FALSE]),center=TRUE,scale.=TRUE)
write.table(pc$x,a[3],sep="\t",quote=FALSE,col.names=NA)
