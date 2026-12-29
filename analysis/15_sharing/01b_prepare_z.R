#!/usr/bin/env Rscript
library(data.table)
args <- commandArgs(TRUE)
if (length(args) != 3) stop("Usage: 01b_prepare_z.R ids.tsv summary_manifest.tsv z.tsv")
ids <- fread(args[1])$pair_id
files <- fread(args[2])
tissues <- c("liver", "muscle", "splenic", "intestine", "kidney", "brain", "skin", "gill")
stopifnot(length(ids) > 0, !anyDuplicated(ids), !anyNA(ids),
          setequal(files$tissue, tissues), !anyDuplicated(files$tissue))
z <- data.table(pair_id = ids)
for (i in seq_len(nrow(files))) {
  tab <- fread(files$file[i], select = c("phenotype_id", "variant_id", "slope", "slope_se"))
  tab[, pair_id := paste(phenotype_id, variant_id, sep = "_")]
  tab <- tab[pair_id %chin% ids]
  stopifnot(!anyDuplicated(tab$pair_id), all(tab$slope_se > 0, na.rm = TRUE))
  z[, (files$tissue[i]) := (tab$slope / tab$slope_se)[match(ids, tab$pair_id)]]
}
fwrite(z, args[3], sep = "\t", na = "NA")
