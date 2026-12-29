#!/usr/bin/env Rscript
# Usage: Rscript export_mash_lfsr_binary_matrix.R lfsr_m.s.RDS output.tsv [original_file_strong dropna] [--match-effects effects.tsv]
# For numbered rows, use the exact first argument of the original mashR run and its dropna (0 or 1).
# The optional effect table has a header and gene and SNP IDs in its first two columns.
args <- commandArgs(trailingOnly = TRUE)
effect_path <- NULL
if (length(args) >= 4L && args[length(args) - 1L] == "--match-effects") {
  effect_path <- args[length(args)]
  args <- head(args, -2L)
}
if (!length(args) %in% c(2L, 4L) || "--match-effects" %in% args) {
  stop("Usage: Rscript export_mash_lfsr_binary_matrix.R lfsr_m.s.RDS output.tsv [original_file_strong dropna] [--match-effects effects.tsv]",
       call. = FALSE)
}

tissues <- c("liver", "muscle", "splenic", "intestine", "kidney", "brain", "skin", "gill")
canonical_tissues <- function(names) {
  names <- tolower(trimws(names))
  names[names == "spleen"] <- "splenic"
  names
}
lfsr <- readRDS(args[1L])
if (!is.matrix(lfsr) || !is.numeric(lfsr) || nrow(lfsr) == 0L) {
  stop("The RDS must contain a nonempty numeric LFSR matrix.", call. = FALSE)
}
tissue_names <- canonical_tissues(colnames(lfsr))
if (length(tissue_names) != length(tissues) || !setequal(tissue_names, tissues)) {
  stop("Expected these eight tissue columns: ", paste(tissues, collapse = ", "), call. = FALSE)
}
colnames(lfsr) <- tissue_names
lfsr <- lfsr[, tissues, drop = FALSE]
if (any(!is.na(lfsr) & (!is.finite(lfsr) | lfsr < 0 | lfsr > 1))) {
  stop("Observed LFSR values must be finite and between 0 and 1.", call. = FALSE)
}

pair_ids <- rownames(lfsr)
if (is.null(pair_ids) || identical(pair_ids, as.character(seq_len(nrow(lfsr))))) {
  if (length(args) != 4L || !args[4L] %in% c("0", "1")) {
    stop("The RDS lacks gene–SNP row names. Supply the original file_strong and its dropna value (0 or 1).",
         call. = FALSE)
  }
  strong_path <- args[3L]
  strong <- if (grepl("\\.rds$", strong_path, ignore.case = TRUE)) {
    as.data.frame(readRDS(strong_path))
  } else {
    read.delim(strong_path, check.names = FALSE, stringsAsFactors = FALSE)
  }
  names(strong) <- canonical_tissues(names(strong))
  id_column <- intersect(c("id", "pair_id"), names(strong))
  if (length(id_column) != 1L || ncol(strong) != 9L ||
      !setequal(names(strong), c(id_column, tissues))) {
    stop("Original file_strong must have one 'id' or 'pair_id' column and the eight tissue Z-score columns.",
         call. = FALSE)
  }
  z_scores <- strong[, tissues, drop = FALSE]
  if (!all(vapply(z_scores, function(column) is.numeric(column) || all(is.na(column)), logical(1)))) {
    stop("The original file_strong tissue columns must contain numeric Z-scores or missing values.",
         call. = FALSE)
  }
  # Match the original input row filter. dropna=0 replaced missing Z-scores with 0 and kept all rows.
  keep <- if (args[4L] == "1") complete.cases(z_scores) else rep(TRUE, nrow(strong))
  pair_ids <- as.character(strong[[id_column]][keep])
  if (length(pair_ids) != nrow(lfsr)) {
    stop("After applying dropna, file_strong has ", length(pair_ids), " rows but the RDS has ",
         nrow(lfsr), ". Check the exact input file and dropna value used in the original mashR run.",
         call. = FALSE)
  }
  message("Restored row IDs from the supplied original file_strong with dropna=", args[4L], ".")
}

# Split at the trailing chromosome-position suffix, preserving underscores in phenotype IDs.
pair_pattern <- "^(.+)_(chr[^_[:space:]]+_[0-9]+)$"
valid_ids <- !is.na(pair_ids) & grepl(pair_pattern, pair_ids) & !grepl("[[:space:]]", pair_ids)
if (any(!valid_ids) || anyDuplicated(pair_ids)) {
  stop("Expected unique gene–SNP IDs such as LYC00001_chr1_145781.", call. = FALSE)
}
result <- data.frame(gene = sub(pair_pattern, "\\1", pair_ids),
                     snp = sub(pair_pattern, "\\2", pair_ids), stringsAsFactors = FALSE)

if (!is.null(effect_path)) {
  effects <- read.delim(effect_path, check.names = FALSE, colClasses = "character",
                        stringsAsFactors = FALSE)
  if (ncol(effects) < 2L || nrow(effects) == 0L) {
    stop("The effect table must have a header and gene and SNP IDs in the first two columns.",
         call. = FALSE)
  }
  ref_gene <- effects[[1L]]
  ref_snp <- effects[[2L]]
  valid <- !is.na(ref_gene) & nzchar(ref_gene) & !is.na(ref_snp) & nzchar(ref_snp)
  effect_keys <- paste(ref_gene[valid], ref_snp[valid], sep = "\t")
  matched <- paste(result$gene, result$snp, sep = "\t") %in% effect_keys
  message("Matched ", sum(matched), " of ", length(matched),
          " gene–SNP pairs. Excluded unmatched pairs: ", sum(!matched), ".")
  if (!any(matched)) {
    stop("No gene–SNP pairs matched. Check the chosen effect table and its ID format.", call. = FALSE)
  }
  result <- result[matched, , drop = FALSE]
  lfsr <- lfsr[matched, , drop = FALSE]
}

for (tissue in tissues) {
  values <- lfsr[, tissue]
  result[[tissue]] <- as.integer(!is.na(values) & values < 0.05)
}

write.table(result, args[2L], sep = "\t", row.names = FALSE, quote = FALSE)
message("Wrote ", nrow(result), " gene–SNP pairs to ", args[2L],
        ". Missing LFSR entries encoded as 0: ", sum(is.na(lfsr)), ".")
