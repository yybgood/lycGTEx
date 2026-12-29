# A table of top cis pairs with one row per pair and independent validation tests.
a <- commandArgs(TRUE)
x <- read.delim(a[1])
x$afc_supported <- x$afc_low*x$afc_high>0
x$ase_validated <- x$het_depth8>=10 & x$ase_low*x$ase_high>0
write.table(x,a[2],sep="\t",quote=FALSE,row.names=FALSE)
if ("replication_p" %in% names(x)) {
  p <- na.omit(x$replication_p)
  print(c(pi1=1-qvalue::pi0est(p)$pi0))
}
