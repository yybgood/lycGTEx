# Harmonized variant-feature pairs, one row per pair.
a <- commandArgs(TRUE)
x <- read.delim(a[1])
print(c(p=cor(-log10(x$fast_p),-log10(x$cis_p),use="complete.obs"),
        beta=cor(x$fast_beta,x$cis_beta,use="complete.obs")))
