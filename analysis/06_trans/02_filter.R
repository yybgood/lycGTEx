# One feature. Aligned chromosome names. crossmap = 1 for a local cross-mapping gene.
a <- commandArgs(TRUE)
x <- read.delim(a[1])
m <- read.delim(a[2])
stopifnot(!anyDuplicated(m$SNP),all(x$SNP %in% m$SNP))
x <- merge(x,m,by="SNP")
y <- subset(x,CHR!=a[3] & P<1e-5 & map75>=0.9 & gene_map>=0.8 & crossmap==0)
write.table(y,a[4],sep="\t",quote=FALSE,row.names=FALSE)
