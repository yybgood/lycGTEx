args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
input_dir <- args[1]
output_dir <- args[2]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

comparisons <- data.frame(
  code = c("polyactis", "YD", "SO", "OM", "SAAL"),
  species = c("Larimichthys polyactis", "Nibea albiflora", "Sciaenops ocellatus",
              "Oncorhynchus mykiss", "Salmo salar"),
  divergence_rank = c(1L, 2L, 3L, 4L, 4L),
  bootstrap_seed = 20261203:20261207,
  stringsAsFactors = FALSE
)
max_mean <- 15
bootstrap_replicates <- 10000L
confidence_level <- 0.95
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

read_pairs <- function(path, code, columns) {
  tab <- read.delim(path, check.names = FALSE, quote = "", comment.char = "",
                    fileEncoding = "UTF-8-BOM", na.strings = c("NA", "NaN", ""))
  ids <- c("LYC_gene", paste0(code, "_gene"))
  required <- c(ids, columns)
  if (!all(required %in% names(tab))) {
    stop("Missing required fields in ", path, call. = FALSE)
  }
  for (column in ids) {
    values <- tab[[column]]
    if (anyNA(values) || any(values == "") || anyDuplicated(values)) {
      stop("Invalid or repeated one-to-one orthologue IDs in ", path, call. = FALSE)
    }
  }
  tab
}

calculate_correlation <- function(comparison, tissue, metric) {
  code <- comparison$code
  if (metric == "mean_expression") {
    path <- file.path(input_dir, "mean", sprintf("LYC_%s.one_to_one.mean_TPM_log2.tsv", code))
    columns <- paste0(c("LYC", code), "_", tissue)
    tab <- read_pairs(path, code, columns)
    all_x <- tab[[columns[1L]]]
    all_y <- tab[[columns[2L]]]
    complete <- is.finite(all_x) & is.finite(all_y)
    keep <- complete & all_x <= max_mean & all_y <= max_mean
  } else {
    path <- file.path(input_dir, "variance", tissue,
                      sprintf("LYC_%s.%s.one_to_one.PEER.tsv", code, tissue))
    columns <- paste0(c("LYC", code), "_variance_adjusted")
    mean_columns <- paste0(c("LYC", code), "_mean_raw")
    tab <- read_pairs(path, code, c(columns, mean_columns, "included_in_correlation"))
    all_x <- tab[[columns[1L]]]
    all_y <- tab[[columns[2L]]]
    lyc_mean <- tab[[mean_columns[1L]]]
    target_mean <- tab[[mean_columns[2L]]]
    complete <- is.finite(all_x) & is.finite(all_y) & is.finite(lyc_mean) & is.finite(target_mean)
    keep <- tab$included_in_correlation == 1L
    if (!all(tab$included_in_correlation %in% 0:1) ||
        !identical(keep, complete & lyc_mean <= max_mean & target_mean <= max_mean)) {
      stop("Inclusion flags disagree with the expression filter in ", path, call. = FALSE)
    }
  }

  x <- all_x[keep]
  y <- all_y[keep]
  n <- length(x)
  if (!is.numeric(x) || !is.numeric(y) || n < 3L ||
      any(!is.finite(x) | x < 0) || any(!is.finite(y) | y < 0) ||
      diff(range(x)) == 0 || diff(range(y)) == 0) {
    stop("Invalid or insufficient retained data in ", path, call. = FALSE)
  }

  correlation <- cor(x, y, method = "pearson")
  set.seed(comparison$bootstrap_seed)
  bootstrap_r <- numeric(bootstrap_replicates)
  for (b in seq_len(bootstrap_replicates)) {
    index <- sample.int(n, size = n, replace = TRUE)
    bootstrap_r[b] <- cor(x[index], y[index], method = "pearson")
  }
  if (any(!is.finite(bootstrap_r))) {
    stop("Nonfinite bootstrap correlation in ", path, call. = FALSE)
  }
  tail_probability <- (1 - confidence_level) / 2
  limits <- quantile(bootstrap_r, c(tail_probability, 1 - tail_probability),
                     type = 7L, names = FALSE)
  data.frame(
    tissue = tissue, metric = metric, code = code, species = comparison$species,
    divergence_rank = comparison$divergence_rank, method = "pearson",
    n_input = nrow(tab), n_nonfinite = sum(!complete),
    n_excluded_mean_gt15 = sum(complete & !keep), n_retained = n,
    correlation = correlation, ci_lower = limits[1L], ci_upper = limits[2L],
    confidence_level = confidence_level, ci_method = "percentile",
    bootstrap_unit = "ortholog_gene_pair", bootstrap_replicates = bootstrap_replicates,
    bootstrap_seed = comparison$bootstrap_seed
  )
}

results_by_plot <- list()
for (tissue in c("liver", "muscle")) {
  tissue_comparisons <- if (tissue == "liver") comparisons else comparisons[comparisons$code != "SO", ]
  for (metric in c("mean_expression", "peer_adjusted_variance")) {
    block <- do.call(rbind, lapply(seq_len(nrow(tissue_comparisons)), function(i) {
      calculate_correlation(tissue_comparisons[i, ], tissue, metric)
    }))
    results_by_plot[[paste(tissue, metric)]] <- block
    message("Completed ", tissue, " ", metric, " for ", nrow(block), " comparisons.")
  }
}
results <- do.call(rbind, results_by_plot)
write.table(results, file.path(output_dir, "correlations.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
