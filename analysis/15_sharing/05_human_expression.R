#!/usr/bin/env Rscript
library(data.table)
args <- commandArgs(TRUE)
if (length(args) != 6) stop("Usage: 05_human_expression.R orthologs.tsv fish.tsv fish_map.tsv human.tsv human_map.tsv out")
out <- args[6]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
# Input contains reciprocal top hits with identity and coverage in percent.
orth <- fread(args[1])[identity_pct >= 70 & coverage_pct >= 80, .(LYC, Human)]
stopifnot(nrow(orth) > 1, !anyDuplicated(orth$LYC), !anyDuplicated(orth$Human))

profile <- function(tpm, samples, genes) {
  x <- fread(tpm)
  meta <- fread(samples)
  stopifnot(!anyDuplicated(x[[1]]), !anyDuplicated(meta$sample),
            all(genes %in% x[[1]]), all(meta$sample %in% names(x)), !anyNA(meta$tissue))
  x <- x[match(genes, x[[1]])]
  groups <- split(meta$sample, meta$tissue)
  vapply(groups, function(cols) {
    values <- as.matrix(x[, ..cols])
    stopifnot(all(is.finite(values)), all(values >= 0))
    apply(log2(values + 1), 1, median)
  }, numeric(nrow(x)))
}
fish <- profile(args[2], args[3], orth$LYC)
human <- profile(args[4], args[5], orth$Human)
if (ncol(fish) != 12 || ncol(human) != 49) stop("Supply 12 croaker and 49 human tissues")
fwrite(cbind(orth, fish), file.path(out, "1.human_lyc_heatmap_lyc.txt"), sep = "\t")
fwrite(cbind(orth, human), file.path(out, "1.human_lyc_heatmap_human.txt"), sep = "\t")
r <- cor(fish, human, method = "pearson")
write.table(r, file.path(out, "correlation.tsv"), sep = "\t", quote = FALSE, col.names = NA)
if (all(is.finite(r)) && min(dim(r)) > 1) {
  order_names <- function(z) rownames(z)[hclust(dist(z), method = "ward.D2")$order]
  writeLines(order_names(r), file.path(out, "lyc_order.txt"))
  writeLines(order_names(t(r)), file.path(out, "human_order.txt"))
}
