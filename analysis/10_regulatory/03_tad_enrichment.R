#!/usr/bin/env Rscript
library(data.table)
args <- commandArgs(TRUE)
if (length(args) != 3) stop("Usage: 03_tad_enrichment.R domains.bed pairs.tsv out")
dir.create(args[3], recursive = TRUE, showWarnings = FALSE)
set.seed(123)
bed <- fread(args[1], header = FALSE, select = 1:3, col.names = c("chr", "start", "end"))
setorder(bed, chr, start)
stopifnot(all(bed$start >= 0 & bed$end > bed$start),
          !any(bed[, start < shift(end), by = chr]$V1, na.rm = TRUE))

x <- fread(args[2])
stopifnot(all(c("gene", "chr", "pos", "tss", "status") %in% names(x)),
          all(x$status %in% 0:1), all(x$pos >= 1 & x$tss >= 1),
          !anyDuplicated(x, by = c("gene", "chr", "pos")))
x <- x[abs(pos - tss) <= 1e6]
x[, distance := pos - tss]
x[, same := {
  domain <- bed[chr == .BY$chr]
  first <- pmin(pos, tss) - 1
  last <- pmax(pos, tss) - 1
  i <- findInterval(first, domain$start)
  i > 0 & last < domain$end[pmax(1L, i)]
}, by = chr]
panel <- x[same == TRUE, .(gene, snp = paste(chr, pos, sep = "_"), chr, pos,
                            distance, tss, same = 1L, status, abs_dist = abs(distance),
                            sig_dist = status * abs(distance))]
fwrite(panel, file.path(args[3], "5.TADbootstarp_plot_sametad_all.txt"), sep = "\t")

# The control pool for each case is restricted to its own gene and distance bin.
x[, bin := pmin(9L, floor((distance + 1e6) / 2e5))]
freq <- x[status == 0, .(prob = mean(same)), by = .(gene, chr, bin)]
cases <- merge(x[status == 1], freq, by = c("gene", "chr", "bin"), all.x = TRUE)
message("Cases without matched controls: ", sum(is.na(cases$prob)))
stopifnot(any(!is.na(cases$prob)))
summary <- cases[!is.na(prob), {
  n <- .N
  controls <- rbinom(n, 1, prob)
  test <- prop.test(c(sum(same), sum(controls)), c(n, n))
  boot <- replicate(1000, {
    i <- sample.int(n, replace = TRUE)
    c(mean(same[i]), mean(rbinom(n, 1, prob[i])))
  })
  ci <- apply(boot, 1, quantile, c(0.025, 0.975))
  .(pairs = n, eqtl = mean(same), control = mean(controls), p = test$p.value,
    eqtl_lo = ci[1, 1], eqtl_hi = ci[2, 1], control_lo = ci[1, 2], control_hi = ci[2, 2])
}, by = bin]
summary[, start := bin * 2e5 - 1e6]
fwrite(summary[order(bin)], file.path(args[3], "tad_enrichment.tsv"), sep = "\t")
