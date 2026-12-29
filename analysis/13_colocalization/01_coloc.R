# abf|independent|susie|mediation, aligned locus, output, [LD1, LD2]
library(coloc)
a <- commandArgs(TRUE)
x <- read.delim(a[2],colClasses=c(snp="character"))
stopifnot(a[1] %in% c("abf","independent","susie","mediation"),!anyDuplicated(x$snp))
dataset <- function(i) {
  field <- function(k) x[[paste0(k,i)]]
  n <- unique(field("n"))
  stopifnot(length(n)==1,n>1,all(field("se")>0),all(field("maf")>0 & field("maf")<=0.5))
  d <- list(snp=x$snp,type="quant",N=n,MAF=field("maf"),position=x$pos,
            beta=field("beta"),varbeta=field("se")^2)
  if (a[1]=="susie") {
    ld <- as.matrix(read.delim(a[3+i],row.names=1,check.names=FALSE))
    d$LD <- ld[x$snp,x$snp,drop=FALSE]
    stopifnot(isSymmetric(d$LD),max(abs(diag(d$LD)-1))<1e-5)
    names(d$beta) <- names(d$varbeta) <- x$snp
  }
  d
}
d1 <- dataset(1)
d2 <- dataset(2)
if (a[1]=="susie") {
  result <- coloc.susie(d1,d2)$summary
  if (is.null(result)) stop("No paired credible sets")
  pp <- result[["PP.H4.abf"]]
} else {
  pp <- unname(coloc.abf(d1,d2)$summary["PP.H4.abf"])
}
stopifnot(length(pp)>0)
hit <- if (a[1]=="mediation") pp>=0.8 else pp>0.5
write.table(data.frame(method=a[1],pair=seq_along(pp),pp4=pp,hit=hit),a[3],
            quote=FALSE,sep="\t",row.names=FALSE)
