#!/usr/bin/env Rscript
library(data.table)
args <- commandArgs(TRUE)
if (length(args) != 2) stop("Usage: 06_effect_correlations.R effects_long.tsv out")
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
x <- fread(args[1])
tissues <- c("liver", "muscle", "splenic", "intestine", "kidney", "brain", "skin", "gill")
stopifnot(all(x$tissue %in% tissues), !anyDuplicated(x, by = c("gene", "snp", "tissue")),
          all(is.na(x$lfsr) | between(x$lfsr, 0, 1)))
x <- x[is.finite(afc) & is.finite(phenotype)]
x <- x[, if (.N == 8 && !anyNA(lfsr) && any(lfsr < .05)) {
  valid <- uniqueN(afc) > 1 && uniqueN(phenotype) > 1
  test <- if (valid) cor.test(afc, phenotype, method = "spearman", exact = FALSE)
  .(Group = paste0("group_", sum(lfsr < .05)), Method = "Spearman",
    Rho = if (valid) unname(test$estimate) else NA_real_,
    P_value = if (valid) test$p.value else NA_real_, Mean_aFC = mean(afc),
    Mean_TPM = mean(phenotype), Valid_Tissues = paste(tissues, collapse = ";"))
}, by = .(Gene = gene, Variant = snp)]
if (!nrow(x)) stop("No complete eight-tissue pairs with an active cis effect")
x[, class := fcase(is.na(Rho), "undefined", Rho > .3, "positive", Rho < -.3, "negative", default = "weak")]
fwrite(x, file.path(out, "Total_Raw_aFC_Mean_Correlation_Summary.txt"), sep = "\t", na = "NA")
fwrite(x[, .N, by = .(Group, class)], file.path(out, "classes.tsv"), sep = "\t")
