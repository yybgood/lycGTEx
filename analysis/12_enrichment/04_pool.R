# One method and QTL class per table. Columns tissue, trait, estimate, se.
a <- commandArgs(TRUE)
x <- read.delim(a[1])
stopifnot(all(is.finite(x$estimate)),all(is.finite(x$se) & x$se>0))
summarize <- function(m) unname(coef(summary(m))[1,1:2])
by_tissue <- lapply(split(x,x$tissue),function(z) {
  summarize(lm(estimate~1,data=z,weights=1/se^2))
})
overall <- lme4::lmer(estimate~1+(1|tissue)+(1|trait),data=x,weights=1/se^2)
y <- rbind(do.call(rbind,by_tissue),overall=summarize(overall))
colnames(y) <- c("estimate","se")
write.table(y,a[2],col.names=NA,quote=FALSE,sep="\t")
