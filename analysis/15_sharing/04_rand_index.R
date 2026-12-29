#!/usr/bin/env Rscript
args <- commandArgs(TRUE)
if (length(args) != 2) stop("Usage: 04_rand_index.R matrix_manifest.tsv output.tsv")
files <- read.delim(args[1], quote = "", stringsAsFactors = FALSE)
stopifnot(all(c("name", "file") %in% names(files)), !anyDuplicated(files$name))
x <- lapply(setNames(files$file, files$name), function(file) {
  as.matrix(read.delim(file, row.names = 1, quote = "", check.names = FALSE))
})
ids <- rownames(x[[1]])
stopifnot(length(ids) >= 3, length(x) >= 2)
x <- lapply(x, function(m) {
  stopifnot(setequal(rownames(m), ids), all(is.finite(m)))
  m[ids, , drop = FALSE]
})
# Compare co-membership indicators for all unordered pairs of tissues.
set.seed(9823)
k_max <- min(20L, length(ids) - 1L, vapply(x, function(m) nrow(unique(m)), 0L))
stopifnot(k_max >= 2)
scores <- lapply(2:k_max, function(k) {
  groups <- lapply(x, function(m) {
    z <- kmeans(m, k, iter.max = 1000000)$cluster
    p <- outer(z, z, "==")
    as.numeric(p[lower.tri(p)])
  })
  g <- do.call(rbind, groups)
  1 - as.matrix(dist(g, method = "manhattan")) / ncol(g)
})
med <- apply(simplify2array(scores), 1:2, median)
write.table(med, args[2], sep = "\t", col.names = NA, quote = FALSE)
