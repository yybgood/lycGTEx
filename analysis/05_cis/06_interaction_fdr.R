# Observed and permuted best interaction P per gene. Columns gene, replicate, p (0 = observed).
a <- commandArgs(TRUE)
x <- read.delim(a[1])
stopifnot(!anyDuplicated(x[c("gene","replicate")]),all(x$p>=0 & x$p<=1))
fit <- function(d) {
  obs <- d$p[d$replicate==0]
  v <- d$p[d$replicate!=0]
  stopifnot(length(obs)==1,length(v)>1,all(v>0 & v<1),var(v)>0)
  loss <- function(b) -sum(dbeta(v,exp(b[1]),exp(b[2]),log=TRUE))
  m <- optim(c(0,0),loss)
  stopifnot(m$convergence==0)
  pbeta(obs,exp(m$par[1]),exp(m$par[2]))
}
p <- vapply(split(x,x$gene),fit,0.0)
write.table(data.frame(gene=names(p),p_beta=p,fdr=p.adjust(p,"BH")),a[2],
            row.names=FALSE,sep="\t",quote=FALSE)
