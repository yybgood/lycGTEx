# Full set of eligible leads, long-form test results. Association key matches the figure.
a <- commandArgs(TRUE)
key <- c("chr","pos","p")
leads <- read.delim(a[1])
x <- read.delim(a[2])
keep <- ifelse(x$method=="ecaviar",x$clpp>0.01,x$pp4>0.5)
hits <- unique(x[which(keep),key,drop=FALSE])
hits$supported <- rep(TRUE,nrow(hits))
out <- merge(unique(leads[leads$p<1e-6,key]),hits,by=key,all.x=TRUE)
out$supported[is.na(out$supported)] <- FALSE
write.table(out,a[3],sep="\t",row.names=FALSE,quote=FALSE)
