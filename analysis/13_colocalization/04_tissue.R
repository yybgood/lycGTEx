# One record per detected event and tissue, with category and tissue columns.
a <- commandArgs(TRUE)
set.seed(1)
x <- read.delim(a[1])
levels6 <- c("brain","muscle","liver","intestine","spleen","kidney")
x$tissue[x$tissue=="splenic"] <- "spleen"
x <- x[x$tissue %in% levels6,]
stopifnot(nrow(x)>0)
one <- function(z) {
  count <- table(factor(z$tissue,levels6))
  p <- as.numeric(count)/sum(count)
  boot <- rmultinom(1000,nrow(z),p)/nrow(z)
  se <- apply(boot,1,function(v) diff(quantile(v,c(.025,.975)))/3.92)
  data.frame(category=z$category[1],tissue=levels6,proportion=p,se)
}
s <- do.call(rbind,lapply(split(x,x$category),one))
write.table(s,a[2],quote=FALSE,row.names=FALSE,sep="\t")
z <- merge(s,s,by="tissue")
z <- subset(z,category.x<category.y)
den <- sqrt(z$se.x^2+z$se.y^2)
z$p <- ifelse(den>0,2*pnorm(-abs(z$proportion.x-z$proportion.y)/den),NA_real_)
write.table(z,paste0(a[2],".tests"),quote=FALSE,row.names=FALSE,sep="\t")
