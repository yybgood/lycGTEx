args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
input_dir <- args[1]
output_dir <- args[2]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Fig. 6 and Supplementary Fig. 8 use matched permutation P-values.
pi1 <- function(p) {
  stopifnot(length(p) > 0, all(p >= 0 & p <= 1))
  1 - qvalue::pi0est(p, lambda = seq(.05, .95, .05), pi0.method = "smoother",
                     smooth.df = 3, smooth.log.pi0 = FALSE)$pi0
}

results <- list()
valid_id <- function(x) !is.na(x) & !trimws(x) %in% c("", "NA", ".")
for (tissue in c("liver", "muscle")) {
  for (code in c("polyactis", "YD", "OM", "SAAL")) {
    name <- sprintf("LYC_%s.%s.pval_beta.union.txt", code, tissue)
    raw <- read.delim(file.path(input_dir, name), quote = "", check.names = FALSE)
    stopifnot(all(c("LYC_gene", "target_gene", "LYC_pval_beta", "target_pval_beta") %in% names(raw)))
    matched <- with(raw, valid_id(LYC_gene) & valid_id(target_gene) &
                    is.finite(LYC_pval_beta) & is.finite(target_pval_beta))
    pairs <- raw[matched, ]
    stopifnot(!anyDuplicated(pairs$LYC_gene), !anyDuplicated(pairs$target_gene))
    results[[name]] <- data.frame(tissue, code, pairs = nrow(pairs),
      marginal_LYC = pi1(pairs$LYC_pval_beta), marginal_other = pi1(pairs$target_pval_beta))
  }
}
write.table(do.call(rbind, results), file.path(output_dir, "pi1.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
