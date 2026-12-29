# INT matrix, feature ID, output phenotype file. PLINK FID and IID both equal the sample ID.
a <- commandArgs(TRUE)
x <- read.delim(a[1],row.names=1,check.names=FALSE)
stopifnot(a[2] %in% rownames(x))
p <- data.frame(fid=names(x),iid=names(x),value=as.numeric(unlist(x[a[2],])))
write.table(p,a[3],col.names=FALSE,row.names=FALSE,quote=FALSE,sep="\t")
