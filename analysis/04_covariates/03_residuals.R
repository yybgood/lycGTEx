# INT matrix, feature map, cov.tsv, chromosome-specific GRM prefix, chromosome, output
# Profile REML in the eigenbasis of the leave-one-chromosome-out GRM.
a <- commandArgs(TRUE)
mat <- function(path) as.matrix(read.delim(path,row.names=1,check.names=FALSE))
y <- mat(a[1])
map <- read.delim(a[2],colClasses="character")
map <- map[map$chr==a[5] & map$id %in% rownames(y),]
map <- map[order(as.numeric(map$tss)),]
ids <- read.table(paste0(a[4],".grm.id"),colClasses="character")[[2]]
n <- length(ids)
stopifnot(nrow(map)>0,!anyDuplicated(ids),setequal(ids,colnames(y)),!anyDuplicated(map$id))
x <- cbind(1,t(mat(a[3])[,ids,drop=FALSE]))
stopifnot(qr(x)$rank==ncol(x),n>ncol(x))
g <- matrix(0,n,n)
v <- readBin(paste0(a[4],".grm.bin"),"numeric",n*(n+1)/2,size=4,endian="little")
stopifnot(length(v)==n*(n+1)/2)
g[upper.tri(g,diag=TRUE)] <- v
g[lower.tri(g)] <- t(g)[lower.tri(g)]
e <- eigen(g,symmetric=TRUE)
d <- pmax(e$values,0)
u <- crossprod(e$vectors,x)
residual <- function(z) {
  b <- crossprod(e$vectors,z)
  fit <- function(log_ratio,return_residual=FALSE) {
    w <- 1/(1+exp(log_ratio)*d)
    h <- crossprod(u,w*u)
    r <- b-u%*%solve(h,crossprod(u,w*b))
    if (return_residual) return(drop(e$vectors%*%(w*r)))
    -sum(log(w))+as.numeric(determinant(h)$modulus)+(n-ncol(x))*log(sum(w*r^2))
  }
  fit(optimize(fit,c(-16,16))$minimum,TRUE)
}
r <- t(vapply(map$id,function(id) residual(y[id,ids]),numeric(n)))
colnames(r) <- ids
bed <- data.frame("#chr"=map$chr,start=as.integer(map$tss)-1,end=as.integer(map$tss),
                  phenotype_id=map$id,r,check.names=FALSE)
write.table(bed,a[6],sep="\t",quote=FALSE,row.names=FALSE)
write.table(map[c("id","gene")],paste0(a[6],".groups"),sep="\t",quote=FALSE,
            row.names=FALSE,col.names=FALSE)
