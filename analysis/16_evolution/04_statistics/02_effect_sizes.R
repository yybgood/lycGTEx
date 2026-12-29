args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
input_dir <- args[1]
output_dir <- args[2]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

comparisons <- data.frame(
  code = c("polyactis", "YD", "OM", "SAAL"),
  species = c("Larimichthys polyactis", "Nibea albiflora",
              "Oncorhynchus mykiss", "Salmo salar"),
  divergence_rank = c(1L, 2L, 3L, 3L),
  bed = c("pairwise_high_similarity", "pairwise_high_similarity", "dual_anchor", "dual_anchor"),
  seed = 20261209:20261212,
  stringsAsFactors = FALSE
)
confidence <- 0.95
bootstrap_reps <- 10000L
conserved_seed <- 20261202L
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

read_comparison <- function(comparison, tissue, site_scope, scope) {
  code <- comparison$code
  conserved <- site_scope == "conserved_cis_qtl"
  both_egenes <- scope == "both_egenes"
  ids <- c("LYC_gene", paste0(code, "_gene"))
  means <- paste0(c("LYC", code), "_mean_abs_log2_aFC")
  sites <- paste0(c("LYC", code), "_valid_sites")
  flags <- paste0(c("LYC", code), "_is_eGene")

  if (conserved) {
    suffix <- if (both_egenes) ".both_egenes" else ""
    name <- sprintf("LYC_%s.liver.%s.gene_body.both_conserved.conserved_sites%s.mean_abs_log2_aFC.tsv",
                    code, comparison$bed, suffix)
    path <- file.path(input_dir, "conserved_liver", scope, name)
    tab <- read.delim(path, header = FALSE, colClasses = c("character", "character", "numeric", "numeric"),
                      na.strings = c("NA", "NaN", ""), quote = "", comment.char = "")
    names(tab) <- c(ids, means)
  } else {
    tag <- if (tissue == "liver" && both_egenes) "both_egenes" else "one_to_one"
    name <- sprintf("LYC_%s.%s.%s.mean_abs_log2_aFC.tsv", code, tissue, tag)
    path <- if (tissue == "muscle") {
      file.path(input_dir, "muscle", name)
    } else {
      file.path(input_dir, tissue, scope, name)
    }
    tab <- read.delim(path, check.names = FALSE, quote = "", comment.char = "",
                      na.strings = c("NA", "NaN", ""))
    required <- if (tissue == "muscle") c(ids, means, flags, sites) else c(ids, means, sites)
    if (!identical(names(tab), required)) {
      stop("Unexpected aFC fields in ", path, call. = FALSE)
    }
  }
  for (id in ids) {
    if (anyNA(tab[[id]]) || any(tab[[id]] == "") || anyDuplicated(tab[[id]])) {
      stop("Invalid or repeated orthologue IDs in ", path, call. = FALSE)
    }
  }
  x <- tab[[means[1L]]]
  y <- tab[[means[2L]]]
  if (!is.numeric(x) || !is.numeric(y) || any(x < 0 | y < 0, na.rm = TRUE)) {
    stop("Expected nonnegative mean absolute aFC in ", path, call. = FALSE)
  }
  eligible <- rep(TRUE, nrow(tab))
  if (tissue == "muscle") {
    if (!all(tab[[flags[1L]]] %in% 0:1) || !all(tab[[flags[2L]]] %in% 0:1)) {
      stop("Invalid eGene flags in ", path, call. = FALSE)
    }
    if (both_egenes) eligible <- tab[[flags[1L]]] == 1L & tab[[flags[2L]]] == 1L
  }
  keep <- eligible & is.finite(x) & is.finite(y)
  list(x = x[keep], y = y[keep], n_input = nrow(tab), n_eligible = sum(eligible))
}

calculate <- function(comparison, tissue, site_scope, scope) {
  input <- read_comparison(comparison, tissue, site_scope, scope)
  x <- input$x
  y <- input$y
  n <- length(x)
  estimate <- NA_real_
  limits <- rep(NA_real_, 2L)
  valid_reps <- 0L
  conserved <- site_scope == "conserved_cis_qtl"
  seed <- if (conserved) conserved_seed else comparison$seed
  minimum_pairs <- if (conserved) 2L else 3L
  if (n >= minimum_pairs && diff(range(x)) > 0 && diff(range(y)) > 0) {
    estimate <- cor(x, y, method = "pearson")
    if (!conserved) set.seed(seed)
    bootstrap <- numeric(bootstrap_reps)
    for (b in seq_len(bootstrap_reps)) {
      index <- sample.int(n, size = n, replace = TRUE)
      bootstrap[b] <- suppressWarnings(cor(x[index], y[index], method = "pearson"))
    }
    bootstrap <- bootstrap[is.finite(bootstrap)]
    valid_reps <- length(bootstrap)
    if (valid_reps >= 2L) {
      tail_probability <- (1 - confidence) / 2
      limits <- quantile(bootstrap, c(tail_probability, 1 - tail_probability),
                         type = 7L, names = FALSE)
    }
  }
  data.frame(
    tissue = tissue, site_scope = site_scope, scope = scope, code = comparison$code,
    species = comparison$species, divergence_rank = comparison$divergence_rank,
    n_input = input$n_input, n_eligible = input$n_eligible, n_retained = n,
    pearson_r = estimate, ci_lower = limits[1L], ci_upper = limits[2L],
    confidence_level = confidence, ci_method = "percentile",
    bootstrap_unit = "ortholog_gene_pair", bootstrap_replicates = bootstrap_reps,
    bootstrap_valid_replicates = valid_reps, bootstrap_seed = seed,
    seed_scope = if (conserved) "per_plot" else "per_comparison"
  )
}

analyses <- data.frame(
  tissue = c("liver", "liver", "muscle", "muscle", "liver", "liver"),
  site_scope = c(rep("all_cis_qtl", 4L), rep("conserved_cis_qtl", 2L)),
  scope = rep(c("all_one_to_one", "both_egenes"), 3L),
  stringsAsFactors = FALSE
)
results <- lapply(seq_len(nrow(analyses)), function(i) {
  case <- analyses[i, ]
  if (case$site_scope == "conserved_cis_qtl") set.seed(conserved_seed)
  block <- do.call(rbind, lapply(seq_len(nrow(comparisons)), function(j) {
    calculate(comparisons[j, ], case$tissue, case$site_scope, case$scope)
  }))
  message("Completed ", case$tissue, " ", case$site_scope, " ", case$scope, ".")
  block
})
summary <- do.call(rbind, results)
write.table(summary, file.path(output_dir, "afc_correlations.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
