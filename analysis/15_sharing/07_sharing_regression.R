#!/usr/bin/env Rscript
library(data.table)
args <- commandArgs(TRUE)
if (length(args) != 3) stop("Usage: 07_sharing_regression.R activity.tsv features.tsv out")
activity <- fread(args[1])
features <- fread(args[2])
keys <- c("gene", "snp")
tissues <- c("liver", "muscle", "splenic", "intestine", "kidney", "brain", "skin", "gill")
stopifnot(!anyDuplicated(activity, by = keys), !anyDuplicated(features, by = keys),
          all(as.matrix(activity[, ..tissues]) %in% c(0, 1, NA)))
activity[, shared := rowSums(.SD), .SDcols = tissues]
x <- merge(activity[, .(gene, snp, shared)], features, by = keys)
x <- x[shared > 0 & is.finite(afc) & is.finite(distance) & between(maf, 0, 0.5)]
x[, `:=`(effect = abs(afc), distance_kb = abs(distance) / 1000)]
stopifnot(nrow(x) >= 5, uniqueN(x$shared) > 1)
dir.create(args[3], recursive = TRUE, showWarnings = FALSE)
report <- function(fit) {
  tab <- coef(summary(fit))
  data.table(term = rownames(tab), estimate = tab[, 1], se = tab[, 2], t = tab[, 3],
             log10_p = (log(2) + pt(-abs(tab[, 3]), fit$df.residual, log.p = TRUE)) / log(10))
}
joint <- report(lm(shared ~ effect + maf + distance_kb, x))
trend <- rbindlist(lapply(c("effect", "maf", "distance_kb"), function(name) {
  y <- x[[name]]
  ans <- report(lm(y ~ shared, x))[term == "shared"]
  ans[, .(feature = name, n = nrow(x), r = cor(y, x$shared), estimate, se, t, log10_p)]
}))
fwrite(joint, file.path(args[3], "joint_model.tsv"), sep = "\t")
fwrite(trend, file.path(args[3], "marginal_trends.tsv"), sep = "\t")
