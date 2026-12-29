#!/usr/bin/env Rscript
args <- commandArgs(TRUE)
if (length(args) != 3) stop("Usage: 03_similarity.R features.tsv activity.tsv|- output.tsv")

read_matrix <- function(file) {
  m <- as.matrix(read.delim(file, row.names = 1, check.names = FALSE, quote = ""))
  stopifnot(is.numeric(m), ncol(m) > 1, !anyDuplicated(colnames(m)))
  m
}
x <- read_matrix(args[1])
if (args[2] == "-") {
  active <- x != 0
} else {
  active <- read_matrix(args[2])
  stopifnot(all(active %in% c(0, 1, NA)), setequal(rownames(active), rownames(x)),
            setequal(colnames(active), colnames(x)))
  active <- active[rownames(x), colnames(x), drop = FALSE] == 1
}
rho <- matrix(NA_real_, ncol(x), ncol(x), dimnames = rep(list(colnames(x)), 2))
for (i in seq_len(ncol(x))) for (j in seq_len(i)) {
  keep <- which((active[, i] | active[, j]) & is.finite(x[, i]) & is.finite(x[, j]))
  if (length(keep) > 1) rho[i, j] <- rho[j, i] <- cor(x[keep, i], x[keep, j], method = "spearman")
}
write.table(rho, args[3], sep = "\t", col.names = NA, quote = FALSE)
