# Test universe (chr,pos,p,qtl) and chromosome lengths (chr,length), one trait and tissue.
a <- commandArgs(TRUE)
x <- read.delim(a[1])
g <- read.delim(a[2],colClasses=c("character","numeric"))
i <- match(x$chr,g$chr)
stopifnot(!anyNA(i),!anyDuplicated(g$chr),all(x$pos>=1 & x$pos<=g$length[i]),
          all(x$qtl %in% 0:1),all(is.finite(x$p)))
b <- 200
position <- (cumsum(g$length)-g$length)[i]+x$pos-1
block <- floor(position*b/sum(g$length))+1
sig <- x$p<1e-6
count <- function(use) sum(use)-tabulate(block[use],nbins=b)
fc <- count(sig & x$qtl==1)/count(sig)/(count(x$qtl==1)/count(rep(TRUE,nrow(x))))
if (!all(is.finite(fc))) stop("Undefined leave-one-block-out enrichment")
se <- sqrt((b-1)/b*sum((fc-mean(fc))^2))
write.table(data.frame(estimate=mean(fc),se=se),a[3],sep="\t",quote=FALSE,row.names=FALSE)
