# Tissue matrix, candidate gene, BP term-to-gene TSV, output table.
a <- commandArgs(TRUE)
x <- as.matrix(read.delim(a[1],row.names=1,check.names=FALSE))
term <- read.delim(a[3])
r <- drop(cor(t(x),x[a[2],],use="pairwise.complete.obs"))
genes <- rownames(x)[which(is.finite(r) & abs(r)>0.3)]
res <- clusterProfiler::enricher(setdiff(genes,a[2]),universe=rownames(x),TERM2GENE=term)
write.table(as.data.frame(res),a[4],sep="\t",quote=FALSE,row.names=FALSE)
