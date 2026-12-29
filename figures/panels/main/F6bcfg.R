source("figures/common/Fig6_common.R",
       local = TRUE, encoding = "UTF-8")

bundle <- file.path(ROOT, "data", "evolution", "cross_species")

input_dir <- function(pattern) {
  dirs <- list.dirs(bundle, full.names = TRUE, recursive = FALSE)
  found <- dirs[grepl(pattern, basename(dirs), fixed = TRUE)]
  if (length(found) != 1L) stop("Expected exactly one input directory for ", pattern)
  file.path(found, "inputs")
}

expression_input <- input_dir("expression")
afc_input <- input_dir("aFC")
lead_input <- input_dir("lead_logp")
expression_stats <- fig6_summary("correlations.tsv")
afc_stats <- fig6_read_afc_all()
lead_stats <- fig6_summary("LYC.lead_neglog10p.correlation_bars.liver_muscle.summary.tsv")
species_names <- setNames(species$label, species$code)
suffix <- c(polyactis = "small_yellow_croaker", YD = "yellow_drum", SO = "red_drum",
            OM = "rainbow_trout", SAAL = "atlantic_salmon")

read_pair_data <- function(metric, code, tissue) {
  if (metric == "mean_expression") {
    path <- file.path(expression_input, "mean", sprintf("LYC_%s.one_to_one.mean_TPM_log2.tsv", code))
    cols <- paste0(c("LYC", code), "_", tissue)
  } else if (metric == "expression_variance") {
    path <- file.path(expression_input, "variance", tissue, sprintf("LYC_%s.%s.one_to_one.PEER.tsv", code, tissue))
    cols <- paste0(c("LYC", code), "_variance_adjusted")
  } else if (metric == "aFC") {
    directory <- if (tissue == "liver") file.path(afc_input, "liver", "all_one_to_one") else file.path(afc_input, "muscle")
    path <- file.path(directory, sprintf("LYC_%s.%s.one_to_one.mean_abs_log2_aFC.tsv", code, tissue))
    cols <- paste0(c("LYC", code), "_mean_abs_log2_aFC")
  } else {
    stopifnot(metric == "lead_SNP_logP")
    path <- file.path(lead_input, sprintf("LYC_%s.all_one_to_one.lead_neglog10p.tsv", code))
    cols <- paste0(c("LYC", code), "_", tissue, "_logp")
  }

  tab <- read_tsv(path, fileEncoding = "UTF-8-BOM")
  stopifnot(all(cols %in% names(tab)))
  x <- tab[[cols[1L]]]
  y <- tab[[cols[2L]]]
  ok <- is.finite(x) & is.finite(y)
  if (metric == "mean_expression") ok <- ok & x <= 15 & y <= 15
  if (metric == "expression_variance") ok <- ok & tab$included_in_correlation == 1L
  stopifnot(!anyNA(ok), sum(ok) >= 3L)
  points <- data.frame(x = x[ok], y = y[ok], Tissue = tissue_factor(rep(tissue, sum(ok))))
  list(points = points, path = path)
}

stored_correlation <- function(metric_name, species_code, tissue_name) {
  if (metric_name %in% c("mean_expression", "expression_variance")) {
    key <- if (metric_name == "mean_expression") "mean_expression" else "peer_adjusted_variance"
    d <- subset(expression_stats, code == species_code & tissue == tissue_name & metric == key)
    stopifnot(nrow(d) == 1L)
    return(c(r = d$correlation, n = d$n_retained))
  }
  if (metric_name == "aFC") {
    d <- subset(afc_stats, code == species_code & tissue == tissue_name)
    stopifnot(nrow(d) == 1L)
    return(c(r = d$pearson_r, n = d$n_retained))
  }
  d <- lead_stats[lead_stats$species_code == species_code & lead_stats$tissue == tissue_name, ]
  stopifnot(nrow(d) == 1L)
  c(r = d$pearson_r, n = d$n_pairs)
}

log_probability <- function(test) {
  log_p <- log(2) + pt(-abs(unname(test$statistic)), df = unname(test$parameter), log.p = TRUE)
  if (!is.finite(log_p)) stop("Non-finite log P value for a Pearson correlation.")
  log10_p <- log_p / log(10)
  exponent <- floor(log10_p)
  mantissa <- signif(10^(log10_p - exponent), 3)
  if (mantissa >= 10) {
    mantissa <- 1
    exponent <- exponent + 1
  }
  list(log10_p = log10_p, mantissa = mantissa, exponent = exponent,
       display = sprintf("%.3ge%+d", mantissa, exponent))
}

measure <- list(mean_expression = quote("Mean PEER-adjusted log"[2]*"(TPM + 1)"),
                expression_variance = quote("PEER-adj. var. of log"[2]*"(TPM + 1)"),
                aFC = quote("mean |"*log[2]*"(aFC)|"),
                lead_SNP_logP = quote("lead SNP "*-log[10]*"("*italic(P)*")"))

audit <- list()
for (metric in names(measure)) {
  codes <- if (metric %in% c("mean_expression", "expression_variance")) species$code else setdiff(species$code, "SO")
  for (code in "YD") {
    tissues <- if (code == "SO") "liver" else c("liver", "muscle")
    stem <- paste("scatter", metric, suffix[[code]], sep = "_")
    inputs <- lapply(tissues, function(tissue) read_pair_data(metric, code, tissue))
    points <- do.call(rbind, lapply(inputs, `[[`, "points"))

    stats <- do.call(rbind, lapply(seq_along(tissues), function(i) {
      d <- inputs[[i]]$points
      test <- cor.test(d$x, d$y, method = "pearson", alternative = "two.sided")
      r <- unname(test$estimate)
      n <- nrow(d)
      expected <- stored_correlation(metric, code, tissues[[i]])
      stopifnot(n == expected[["n"]], abs(r - expected[["r"]]) < 1e-10)
      probability <- log_probability(test)
      exponent <- sub("^-", "\u2212", sprintf("%.0f", probability$exponent))
      label <- sprintf('atop(italic(r) == %.3f * "," ~ italic(n) == %d, italic(P) == %.3g %%*%% 10^bold("%s"))',
                       r, n, probability$mantissa, exponent)
      data.frame(figure = stem, metric = metric, target_code = code, tissue = tissues[[i]],
                 Tissue = d$Tissue[[1L]], n = n, pearson_r = r, log10_p = probability$log10_p,
                 p_scientific = probability$display, data_path = inputs[[i]]$path, label = label)
    }))
    audit[[stem]] <- stats
    axis_metric <- measure[[metric]]
    plot <- ggplot(points, aes(x, y)) +
      geom_point(aes(colour = Tissue), size = .40, alpha = .20, shape = 16) +
      geom_text(data = stats, aes(label = label), x = -Inf, y = Inf, parse = TRUE,
                inherit.aes = FALSE, hjust = -.11, vjust = 1.19, size = 2.16) +
      facet_wrap(~Tissue) + scale_colour_manual(values = tissue_colors) +
      scale_x_continuous(breaks = scales::breaks_pretty(n = 4)) +
      scale_y_continuous(breaks = scales::breaks_pretty(n = 4), expand = expansion(mult = c(.035, .23))) +
      labs(x = bquote(italic("L. crocea") ~ .(axis_metric)),
           y = if(metric=="mean_expression") bquote(atop(italic(.(species_names[[code]])),atop("Mean PEER-adjusted","log"[2]*"(TPM + 1)"))) else bquote(atop(italic(.(species_names[[code]])), .(axis_metric)))) +
      basic + theme(axis.title = element_text(size = 6.8), axis.text = element_text(size = 6.4),
                    strip.text = element_blank(), strip.background = element_blank(),
                    panel.spacing.x = grid::unit(3.5, "mm"), plot.margin = margin(5, 3, 3, 11))

    tag <- c(mean_expression="b",expression_variance="c",aFC="f",lead_SNP_logP="g")[[metric]]
    key <- paste0("p_fig6",tag)
    assign(key,plot)
    save(list=key,file=file.path(OBJECT_DIR,paste0("Fig6",tag,".RData")))
  }
}
