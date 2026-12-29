ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig2_common.R"))

DIR_IJKL_QTL <- file.path(ROOT, "data", "lycgtexplot", "independent_qtl", "re")
DIR_IJKL_H2 <- file.path(ROOT, "data", "lycgtexplot", "13.indh2")

filter_outliers_ijkl <- function(df, var) {
  vals <- df[[var]]
  q1 <- quantile(vals, 0.25, na.rm = TRUE)
  q3 <- quantile(vals, 0.75, na.rm = TRUE)
  iqr <- q3 - q1
  lower <- q1 - 1.5 * iqr
  upper <- q3 + 1.5 * iqr
  df %>% filter(.data[[var]] >= lower & .data[[var]] <= upper)
}

calc_pvals_mpfr_ijkl <- function(data, yvar, comparisons) {
  sapply(comparisons, function(comp) {
    group1 <- data %>%
      filter(level == comp[1]) %>%
      pull(!!sym(yvar)) %>%
      na.omit()

    group2 <- data %>%
      filter(level == comp[2]) %>%
      pull(!!sym(yvar)) %>%
      na.omit()

    n1 <- as.double(length(group1))
    n2 <- as.double(length(group2))

    if (n1 < 2 || n2 < 2 || is.na(n1 * n2) || is.infinite(n1 * n2)) {
      return(NA_character_)
    }

    T_val <- tryCatch(
      as.numeric(
        wilcox.test(
          group1,
          group2,
          exact = FALSE,
          correct = FALSE
        )$statistic
      ),
      error = function(e) NA_real_
    )

    if (is.na(T_val)) return(NA_character_)

    mu <- n1 * n2 / 2
    sigma <- sqrt(n1 * n2 * (n1 + n2 + 1) / 12)
    if (is.na(mu) || is.na(sigma) || sigma == 0) return(NA_character_)

    z <- (T_val - mu) / sigma
    z_mpfr <- mpfr(z, precBits = 200)
    pval_mpfr <- 2 * pnorm(-abs(z_mpfr))
    pval_num <- asNumeric(pval_mpfr)

    if (is.na(pval_num)) {
      NA_character_
    } else if (pval_num >= 0.001) {
      sprintf("%.3f", pval_num)
    } else {
      as.character(
        formatMpfr(
          pval_mpfr,
          scientific = TRUE,
          digits = 2
        )
      )
    }
  })
}

calc_spearman_mpfr_ijkl <- function(x, y) {
  keep <- complete.cases(x, y)
  x <- x[keep]
  y <- y[keep]

  if (
    length(x) < 3 ||
      length(unique(x)) < 2 ||
      length(unique(y)) < 2
  ) {
    return(list(rho = NA_real_, p = "NA"))
  }

  rho <- suppressWarnings(cor(x, y, method = "spearman"))
  n <- length(x)

  if (abs(rho) >= 1) {
    return(list(rho = rho, p = "<1e-10000"))
  }

  t_stat <- rho * sqrt((n - 2) / (1 - rho^2))
  t_mpfr <- mpfr(abs(t_stat), precBits = 500)

  p_mpfr <- 2 * pnorm(-t_mpfr)
  p_num <- suppressWarnings(asNumeric(p_mpfr))

  if (p_num >= 0.001) {
    p_txt <- sprintf("%.3f", p_num)
  } else {
    p_txt <- as.character(
      formatMpfr(
        p_mpfr,
        scientific = TRUE,
        digits = 3
      )
    )
  }

  log10_ref <- (log(2) + stats::pnorm(-abs(t_stat), log.p = TRUE)) / log(10)
  stopifnot(abs(asNumeric(log10(p_mpfr)) - log10_ref) < 1e-7)
  message(sprintf("rank test: n=%d, rho=%.10f, log10(P)=%.9f, P=%s", n, rho, log10_ref, p_txt))
  list(rho = rho, p = p_txt)
}
label_km_ijkl <- function(x) {

  vapply(
    x,
    function(v) {

      if (is.na(v)) {
        return(NA_character_)
      }

      if (abs(v) >= 1e6) {

        paste0(
          scales::number(
            v / 1e6,
            accuracy = 0.1
          ),
          "M"
        )

      } else if (abs(v) >= 1e3) {

        paste0(
          scales::number(
            v / 1e3,
            accuracy = 1
          ),
          "K"
        )

      } else {

        as.character(v)
      }
    },
    character(1)
  )
}
maf_colors_ijkl <- c(
  "#4E79A7", "#59A14F", "#76B7B2",
  "#A0CBE8", "#8CD17D", "#B6992D"
)

afc_colors_ijkl <- c(
  "#E15759", "#F28E2B", "#FF9DA7",
  "#B07AA1", "#D37295", "#FFBE7D"
)

tss_colors_ijkl <- c(
  "#79706E", "#BAB0AC", "#9C755F",
  "#D4A6C8", "#6B6ECF", "#B5CF6B"
)

h2_colors_ijkl <- c(
  "#B6992D", "#D4A64A", "#C2A878",
  "#E3C565", "#A67C52", "#8C6D31"
)

ijkl_list <- vector("list", length(TISSUES_FILE))

for (ii in seq_along(TISSUES_FILE)) {
  tissue <- TISSUES_FILE[ii]

  df1 <- fread(
    file.path(
      DIR_IJKL_QTL,
      paste0("PCGsAndLncRNAalleqtl.", tissue, ".log2aFC.txt.gz")
    )
  )

  df2 <- fread(
    file.path(
      DIR_IJKL_H2,
      "h2",
      "PCGsAndLncRNAalleqtl",
      tissue,
      "ind.snp.dosage_h2.txt"
    )
  )

  join_cols1 <- c("phenotype_id", "variant_id")
  if ("group_id" %in% names(df1)) {
    join_cols1 <- c(join_cols1, "group_id")
  }

  df1 <- df1 %>%
    select(
      all_of(join_cols1),
      rank,
      af,
      log2_aFC,
      start_distance,
      slope
    ) %>%
    mutate(
      maf = ifelse(af > 0.5, 1 - af, af),
      abs_log2_aFC = abs(log2_aFC),
      TSS = start_distance,
      abs_TSS = abs(start_distance),
      level = factor(pmin(rank, 6), levels = 1:6)
    )

  join_cols2 <- c("phenotype_id", "variant_id")
  if ("group_id" %in% names(df2)) {
    join_cols2 <- c(join_cols2, "group_id")
  }

  df2 <- df2 %>%
    select(all_of(join_cols2), h2) %>%
    filter(is.na(h2) | h2 <= 1)

  merge_cols <- c("phenotype_id", "variant_id")
  if (
    "group_id" %in% names(df1) &&
      "group_id" %in% names(df2)
  ) {
    merge_cols <- c(merge_cols, "group_id")
  }

  ijkl_list[[ii]] <- left_join(df1, df2, by = merge_cols) %>%
    mutate(
      tissue = tissue,
      tissue_label = TISSUE_MAP[tissue]
    )
}

dat_ijkl <- bind_rows(ijkl_list) %>%
  filter(rank <= 6)

pairwise_comparisons_ijkl <- list(
  c("1", "2"),
  c("2", "3"),
  c("3", "4"),
  c("4", "5"),
  c("5", "6")
)

build_ijkl_plot <- function(
    data,
    yvar,
    ylab,
    fill_colors,
    remove_outliers = FALSE,
    y_labels = scales::comma
) {
  dat <- data

  if (remove_outliers) {
    dat <- filter_outliers_ijkl(dat, yvar)
  }

  dat <- dat %>%
    filter(!is.na(.data[[yvar]])) %>%
    mutate(
      level = factor(level, levels = as.character(1:6)),
      rank_num = as.numeric(as.character(level))
    )

  ymax <- max(dat[[yvar]], na.rm = TRUE)

  annotations <- calc_pvals_mpfr_ijkl(
    dat,
    yvar,
    pairwise_comparisons_ijkl
  )

  base_y <- ymax * 0.91
  offset_step <- ymax * 0.214
  y_positions <- base_y +
    offset_step * seq_along(pairwise_comparisons_ijkl)

  cor_all <- calc_spearman_mpfr_ijkl(
    dat$rank_num,
    dat[[yvar]]
  )

  rho_txt <- ifelse(
    is.na(cor_all$rho),
    "NA",
    sprintf("%.2f", cor_all$rho)
  )

  cor_label <- paste0(
    "ρ = ",
    rho_txt,
    ", P = ",
    cor_all$p
  )

  ggplot(
    dat,
    aes(x = level, y = .data[[yvar]])
  ) +
    geom_violin(
      aes(fill = level),
      trim = FALSE,
      alpha = 0.70,
      colour = NA
    ) +
    geom_boxplot(
      width = 0.18,
      outlier.shape = NA,
      fill = "white",
      colour = "black",
      linewidth = 0.25
    ) +
    geom_signif(
      comparisons = pairwise_comparisons_ijkl,
      annotations = annotations,
      y_position = y_positions,
      map_signif_level = FALSE,
      tip_length = 0.009,
      textsize = FS_ANNOT / ggplot2::.pt,
      vjust = -0.12,
      size = 0.25
    ) +
    geom_smooth(
      data = dat,
      aes(x = rank_num, y = .data[[yvar]]),
      method = "lm",
      se = FALSE,
      colour = "#E15759",
      linewidth = LINE_DATA,
      inherit.aes = FALSE
    ) +
    annotate(
      "text",
      x = 0.64,
      y = max(y_positions) + ymax * 0.29,
      hjust = 0,
      label = cor_label,
      colour = "#E15759",
      family = FONT_FAMILY,
      size = FS_ANNOT / ggplot2::.pt
    ) +
    scale_fill_manual(values = fill_colors, drop = FALSE) +
    scale_y_continuous(
  labels = y_labels,
  expand = expansion(mult = c(0, 0.08))
)+
    scale_x_discrete(
      expand = expansion(mult = c(0.08, 0.08))
    ) +
    labs(
      x = "Independent cis-eQTL signal rank",
      y = ylab
    ) +
    theme_ng() +
    theme(
      legend.position = "none",
      plot.margin = margin(2, 3, 2, 2, unit = "pt")
    )
}

p_i <- build_ijkl_plot(
  dat_ijkl,
  yvar = "h2",
  ylab = "Variance explained",
  fill_colors = h2_colors_ijkl,
  remove_outliers = TRUE
)

p_j <- build_ijkl_plot(
  dat_ijkl,
  yvar = "abs_TSS",
  ylab = "|TSS|",
  fill_colors = tss_colors_ijkl,
  remove_outliers = FALSE,
  y_labels = label_km_ijkl
)

p_k <- build_ijkl_plot(
  dat_ijkl,
  yvar = "maf",
  ylab = "MAF",
  fill_colors = maf_colors_ijkl,
  remove_outliers = FALSE
)

p_l <- build_ijkl_plot(
  dat_ijkl,
  yvar = "abs_log2_aFC",
  ylab = expression("|aFC (" * log[2] * ")|"),
  fill_colors = afc_colors_ijkl,
  remove_outliers = TRUE
)

p_fig2i <- p_i
p_fig2j <- p_j
p_fig2k <- p_k
p_fig2l <- p_l

save(
  p_fig2i,
  p_fig2j,
  p_fig2k,
  p_fig2l,
  file = file.path(OBJECT_DIR, "Fig2ijkl.RData")
)
