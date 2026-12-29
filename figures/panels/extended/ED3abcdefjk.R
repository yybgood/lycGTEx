options(scipen = 999)

library(ggplot2)
library(dplyr)
library(tidyr)
library(data.table)
library(scales)
library(grid)
library(cowplot)
library(ggpubr)
library(qvalue)
library(ggpointdensity)
library(ggsignif)
library(Rmpfr)
library(ragg)

ROOT <- "."

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
dir.create(OBJECT_DIR, recursive = TRUE, showWarnings = FALSE)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_LEGEND     <- 6
FS_ANNOT      <- 6
FS_PANEL      <- 9

LINE_AXIS <- 0.35
LINE_DATA <- 0.45

TISSUE_ORDER <- c(
  "Spleen", "Muscle", "Liver", "Brain",
  "Intestine", "Kidney", "Gill", "Skin"
)

TISSUES_FILE <- c(
  "splenic", "muscle", "liver", "brain",
  "intestine", "kidney", "gill", "skin"
)

TISSUE_MAP <- c(
  "splenic" = "Spleen",
  "muscle" = "Muscle",
  "liver" = "Liver",
  "brain" = "Brain",
  "intestine" = "Intestine",
  "kidney" = "Kidney",
  "gill" = "Gill",
  "skin" = "Skin"
)

TISSUE_COLORS <- c(
  "Spleen"    = "#8D7451",
  "Muscle"    = "#7E227E",
  "Liver"     = "#374E5A",
  "Brain"     = "#45BA74",
  "Intestine" = "#EA7E11",
  "Kidney"    = "#EF5142",
  "Gill"      = "#E2758C",
  "Skin"      = "#F29B80"
)

theme_ng <- function() {
  theme_classic(base_family = FONT_FAMILY, base_size = FS_AXIS_TEXT) +
    theme(
      axis.title = element_text(
        family = FONT_FAMILY, size = FS_AXIS_TITLE,
        colour = "black", face = "plain"
      ),
      axis.text = element_text(
        family = FONT_FAMILY, size = FS_AXIS_TEXT,
        colour = "black", face = "plain"
      ),
      legend.title = element_text(
        family = FONT_FAMILY, size = FS_LEGEND,
        colour = "black", face = "plain"
      ),
      legend.text = element_text(
        family = FONT_FAMILY, size = FS_LEGEND,
        colour = "black", face = "plain"
      ),
      plot.title = element_text(
        family = FONT_FAMILY, size = FS_AXIS_TITLE,
        colour = "black", face = "plain"
      ),
      axis.line = element_line(linewidth = LINE_AXIS, colour = "black"),
      axis.ticks = element_line(linewidth = LINE_AXIS, colour = "black"),
      panel.grid = element_blank(),
      plot.margin = margin(2, 2, 2, 2, unit = "pt")
    )
}

DIR_IJKL_QTL <- file.path(ROOT, "data", "lycgtexplot", "independent_qtl", "re")

DIR_IJKL_H2 <- file.path(ROOT, "data", "lycgtexplot", "13.indh2")

QTL_PREFIX <- c(
  "Cis-eQTL"   = "PCGsAndLncRNAalleqtl",
  "Cis-sQTL"   = "leafcutterSqtl",
  "Cis-3'aQTL" = "3utr"
)

QTL_LEVELS <- c(
  "Cis-eQTL",
  "Cis-sQTL",
  "Cis-3'aQTL"
)

filter_outliers_metric <- function(df, var) {
  vals <- df[[var]]

  q1 <- quantile(
    vals,
    0.25,
    na.rm = TRUE
  )

  q3 <- quantile(
    vals,
    0.75,
    na.rm = TRUE
  )

  iqr <- q3 - q1

  lower <- q1 - 1.5 * iqr
  upper <- q3 + 1.5 * iqr

  df %>%
    filter(
      .data[[var]] >= lower &
        .data[[var]] <= upper
    )
}

calc_pvals_mpfr_rank <- function(
    data,
    yvar,
    comparisons
) {
  sapply(
    comparisons,
    function(comp) {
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

      if (
        n1 < 2 ||
          n2 < 2 ||
          is.na(n1 * n2) ||
          is.infinite(n1 * n2)
      ) {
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

      if (is.na(T_val)) {
        return(NA_character_)
      }

      mu <- n1 * n2 / 2
      sigma <- sqrt(
        n1 * n2 *
          (n1 + n2 + 1) / 12
      )

      if (
        is.na(mu) ||
          is.na(sigma) ||
          sigma == 0
      ) {
        return(NA_character_)
      }

      z <- (T_val - mu) / sigma
      z_mpfr <- mpfr(z, precBits = 200)

      pval_mpfr <- 2 * pnorm(
        -abs(z_mpfr)
      )

      pval_num <- asNumeric(
        pval_mpfr
      )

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
    }
  )
}

calc_spearman_mpfr_rank <- function(x, y) {
  keep <- complete.cases(x, y)
  x <- x[keep]
  y <- y[keep]

  if (
    length(x) < 3 ||
      length(unique(x)) < 2 ||
      length(unique(y)) < 2
  ) {
    return(
      list(
        rho = NA_real_,
        p = "NA"
      )
    )
  }

  rho <- suppressWarnings(
    cor(
      x,
      y,
      method = "spearman"
    )
  )

  n <- length(x)

  if (abs(rho) >= 1) {
    return(
      list(
        rho = rho,
        p = "<1e-10000"
      )
    )
  }

  t_stat <- rho *
    sqrt(
      (n - 2) /
        (1 - rho^2)
    )

  t_mpfr <- mpfr(
    abs(t_stat),
    precBits = 500
  )

  p_mpfr <- 2 * pnorm(-t_mpfr)
  p_num <- suppressWarnings(
    asNumeric(p_mpfr)
  )

  if (p_num == 0) {
    lg10p <- asNumeric(
      log10(p_mpfr)
    )
    p_txt <- paste0(
      "1e",
      round(lg10p)
    )
  } else if (p_num >= 0.001) {
    p_txt <- sprintf(
      "%.3f",
      p_num
    )
  } else {
    p_txt <- as.character(
      formatMpfr(
        p_mpfr,
        scientific = TRUE,
        digits = 3
      )
    )
  }

  list(
    rho = rho,
    p = p_txt
  )
}

maf_colors_rank <- c(
  "#4E79A7", "#59A14F", "#76B7B2",
  "#A0CBE8", "#8CD17D", "#B6992D"
)

afc_colors_rank <- c(
  "#E15759", "#F28E2B", "#FF9DA7",
  "#B07AA1", "#D37295", "#FFBE7D"
)

tss_colors_rank <- c(
  "#79706E", "#BAB0AC", "#9C755F",
  "#D4A6C8", "#6B6ECF", "#B5CF6B"
)

h2_colors_rank <- c(
  "#B6992D", "#D4A64A", "#C2A878",
  "#E3C565", "#A67C52", "#8C6D31"
)

read_rank_metric_data <- function(qtl_label) {
  prefix <- unname(
    QTL_PREFIX[qtl_label]
  )

  dat_list <- vector(
    "list",
    length(TISSUES_FILE)
  )

  for (ii in seq_along(TISSUES_FILE)) {
    tissue <- TISSUES_FILE[ii]

    df1 <- fread(
      file.path(
        DIR_IJKL_QTL,
        paste0(
          prefix,
          ".",
          tissue,
          ".log2aFC.txt.gz"
        )
      )
    )

    df2 <- fread(
      file.path(
        DIR_IJKL_H2,
        "h2",
        prefix,
        tissue,
        "ind.snp.dosage_h2.txt"
      )
    )

    join_cols1 <- c(
      "phenotype_id",
      "variant_id"
    )

    if (
      "group_id" %in% names(df1)
    ) {
      join_cols1 <- c(
        join_cols1,
        "group_id"
      )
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
        maf = ifelse(
          af > 0.5,
          1 - af,
          af
        ),
        abs_log2_aFC = abs(
          log2_aFC
        ),
        TSS = start_distance,
        abs_TSS = abs(
          start_distance
        ),
        level = factor(
          pmin(rank, 6),
          levels = 1:6
        )
      )

    join_cols2 <- c(
      "phenotype_id",
      "variant_id"
    )

    if (
      "group_id" %in% names(df2)
    ) {
      join_cols2 <- c(
        join_cols2,
        "group_id"
      )
    }

    df2 <- df2 %>%
      select(
        all_of(join_cols2),
        h2
      ) %>%
      filter(
        is.na(h2) |
          h2 <= 1
      )

    merge_cols <- c(
      "phenotype_id",
      "variant_id"
    )

    if (
      "group_id" %in% names(df1) &&
        "group_id" %in% names(df2)
    ) {
      merge_cols <- c(
        merge_cols,
        "group_id"
      )
    }

    dat_list[[ii]] <- left_join(
      df1,
      df2,
      by = merge_cols
    ) %>%
      mutate(
        tissue = tissue,
        tissue_label = TISSUE_MAP[tissue],
        qtl = factor(
          qtl_label,
          levels = QTL_LEVELS
        )
      )
  }

  bind_rows(dat_list) %>%
    filter(rank <= 6)
}

pairwise_rank_comparisons <- list(
  c("1", "2"),
  c("2", "3"),
  c("3", "4"),
  c("4", "5"),
  c("5", "6")
)

build_rank_metric_plot <- function(
    data,
    qtl_label,
    yvar,
    ylab,
    fill_colors,
    remove_outliers = FALSE
) {
  dat <- data

  if (remove_outliers) {
    dat <- filter_outliers_metric(
      dat,
      yvar
    )
  }

  dat <- dat %>%
    filter(
      !is.na(.data[[yvar]])
    ) %>%
    mutate(
      level = factor(
        level,
        levels = as.character(1:6)
      ),
      rank_num = as.numeric(
        as.character(level)
      )
    )

  ymax <- max(
    dat[[yvar]],
    na.rm = TRUE
  )

  annotations <- calc_pvals_mpfr_rank(
    dat,
    yvar,
    pairwise_rank_comparisons
  )

  TOP_PAD <- ymax * 0.16

  base_y <- ymax * 1.08
  offset_step <- ymax * 0.10

  y_positions <- base_y +
    offset_step *
    seq_along(
      pairwise_rank_comparisons
    )

  cor_all <- calc_spearman_mpfr_rank(
    dat$rank_num,
    dat[[yvar]]
  )

  rho_txt <- ifelse(
    is.na(cor_all$rho),
    "NA",
    sprintf(
      "%.2f",
      cor_all$rho
    )
  )

  cor_label <- paste0(
    "All: ρ=",
    rho_txt,
    " P=",
    cor_all$p
  )

  ggplot(
    dat,
    aes(
      x = level,
      y = .data[[yvar]]
    )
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
      comparisons = pairwise_rank_comparisons,
      annotations = annotations,
      y_position = y_positions,
      map_signif_level = FALSE,
      tip_length = 0.010,
      textsize = FS_ANNOT / ggplot2::.pt,

      vjust = -0.35,

      size = 0.25
    ) +
    geom_smooth(
      data = dat,
      aes(
        x = rank_num,
        y = .data[[yvar]]
      ),
      method = "lm",
      se = FALSE,
      colour = "#E15759",
      linewidth = LINE_DATA,
      inherit.aes = FALSE
    ) +
    annotate(
      "text",
      x = 0.55,
      y = max(y_positions),
      hjust = 0,
      label = cor_label,

      vjust = -0.35,
      colour = "#E15759",
      family = FONT_FAMILY,
      size = FS_ANNOT / ggplot2::.pt
    ) +
    scale_fill_manual(
      values = fill_colors,
      drop = FALSE
    ) +
    scale_y_continuous(
      labels = scales::comma,
      expand = expansion(
        add = c(0, TOP_PAD)
      )
    ) +
    scale_x_discrete(
      expand = expansion(
        mult = c(0.08, 0.08)
      )
    ) +
    labs(
      x = paste0(
        "Independent ",
        qtl_label,
        " signal rank"
      ),
      y = ylab
    ) +
    theme_ng() +
    theme(
      legend.position = "none",
      plot.margin = margin(
        2, 3, 2, 2,
        unit = "pt"
      )
    )
}

dat_eqtl <- read_rank_metric_data(
  "Cis-eQTL"
)

dat_sqtl <- read_rank_metric_data(
  "Cis-sQTL"
)

dat_3aqtl <- read_rank_metric_data(
  "Cis-3'aQTL"
)

p_extfig3a <- build_rank_metric_plot(
  dat_sqtl,
  "cis-sQTL",
  yvar = "h2",
  ylab = "Variance explained",
  fill_colors = h2_colors_rank,
  remove_outliers = TRUE
)

p_extfig3b <- build_rank_metric_plot(
  dat_sqtl,
  "cis-sQTL",
  yvar = "maf",
  ylab = "MAF",
  fill_colors = maf_colors_rank,
  remove_outliers = FALSE
)

p_extfig3c <- build_rank_metric_plot(
  dat_sqtl,
  "cis-sQTL",
  yvar = "abs_log2_aFC",
  ylab = expression("|aFC (" * log[2] * ")|"),
  fill_colors = afc_colors_rank,
  remove_outliers = TRUE
)

p_extfig3d <- build_rank_metric_plot(
  dat_3aqtl,
  "cis-3'aQTL",
  yvar = "h2",
  ylab = "Variance explained",
  fill_colors = h2_colors_rank,
  remove_outliers = TRUE
)

p_extfig3e <- build_rank_metric_plot(
  dat_3aqtl,
  "cis-3'aQTL",
  yvar = "maf",
  ylab = "MAF",
  fill_colors = maf_colors_rank,
  remove_outliers = FALSE
)

p_extfig3f <- build_rank_metric_plot(
  dat_3aqtl,
  "cis-3'aQTL",
  yvar = "abs_log2_aFC",
  ylab = expression("|aFC (" * log[2] * ")|"),
  fill_colors = afc_colors_rank,
  remove_outliers = TRUE
)

save(
  p_extfig3a,
  file = file.path(OBJECT_DIR, "ExtendedDataFig3a.RData")
)
save(
  p_extfig3b,
  file = file.path(OBJECT_DIR, "ExtendedDataFig3b.RData")
)
save(
  p_extfig3c,
  file = file.path(OBJECT_DIR, "ExtendedDataFig3c.RData")
)
save(
  p_extfig3d,
  file = file.path(OBJECT_DIR, "ExtendedDataFig3d.RData")
)
save(
  p_extfig3e,
  file = file.path(OBJECT_DIR, "ExtendedDataFig3e.RData")
)
save(
  p_extfig3f,
  file = file.path(OBJECT_DIR, "ExtendedDataFig3f.RData")
)

final_df <- bind_rows(
  dat_eqtl,
  dat_sqtl,
  dat_3aqtl
) %>%
  mutate(
    qtl = factor(
      qtl,
      levels = QTL_LEVELS
    ),
    rank_group = pmin(rank, 6)
  )

qtl_cols <- c(
  "Cis-eQTL"   = "#E64B35",
  "Cis-sQTL"   = "#4DBBD5",
  "Cis-3'aQTL" = "#00A087"
)

qtl_comparisons <- list(
  c("Cis-eQTL", "Cis-sQTL"),
  c("Cis-sQTL", "Cis-3'aQTL"),
  c("Cis-eQTL", "Cis-3'aQTL")
)
label_km <- function(x) {

  ifelse(
    abs(x) >= 1e6,
    paste0(
      scales::number(
        x / 1e6,
        accuracy = 0.1
      ),
      "M"
    ),
    ifelse(
      abs(x) >= 1e3,
      paste0(
        scales::number(
          x / 1e3,
          accuracy = 1
        ),
        "K"
      ),
      scales::number(x)
    )
  )
}
build_rank_qtl_comparison <- function(
    data,
    yvar,
    ylab,
    rank_id,
    remove_outliers = FALSE
) {
  dat <- data

  if (remove_outliers) {
    dat <- filter_outliers_metric(
      dat,
      yvar
    )
  }

  dat2 <- dat %>%
    mutate(
      level = factor(
        qtl,
        levels = QTL_LEVELS
      )
    )

  pvals <- calc_pvals_mpfr_rank(
    dat2,
    yvar,
    qtl_comparisons
  )

  ymax <- max(
    dat[[yvar]],
    na.rm = TRUE
  )

  step <- ymax * 0.18

  y_positions <- ymax +
    seq(
      step,
      by = step,
      length.out = length(
        qtl_comparisons
      )
    )

  ggplot(
    dat,
    aes(
      x = qtl,
      y = .data[[yvar]],
      fill = qtl
    )
  ) +
    geom_violin(
      trim = FALSE,
      alpha = 0.70,
      colour = NA
    ) +
    geom_boxplot(
      width = 0.15,
      outlier.shape = NA,
      fill = "white",
      colour = "black",
      linewidth = 0.25
    ) +
    geom_signif(
      comparisons = qtl_comparisons,
      annotations = pvals,
      y_position = y_positions,
      map_signif_level = FALSE,
      tip_length = 0.008,
      textsize = FS_ANNOT / ggplot2::.pt,

      vjust = -0.35,

      size = 0.25
    ) +
   scale_fill_manual(
  values = qtl_cols
) +

scale_y_continuous(
  labels = if (yvar == "abs_TSS") {
    label_km
  } else {
    waiver()
  },
  expand = expansion(
    mult = c(0.02, 0.20)
  )
) +

labs(
  title = paste0(
    "Rank ",
    rank_id
  ),
  y = ylab,
  x = NULL
) +
    theme_ng() +
    theme(
      legend.position = "none",

      axis.text.x = element_text(size=5.5, angle=25, hjust=1),
      axis.ticks.x = element_line(linewidth=LINE_AXIS),

      plot.title = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TITLE,
        hjust = 0.5,
        face = "plain"
      ),
      plot.margin = margin(
        2, 3, 2, 2,
        unit = "pt"
      )
    )
}

rank1_df <- final_df %>%
  filter(rank_group == 1)

p_extfig3j <- build_rank_qtl_comparison(
  rank1_df,
  yvar = "abs_log2_aFC",
  ylab = expression("|aFC (" * log[2] * ")|"),
  rank_id = 1,
  remove_outliers = TRUE
)

p_extfig3k <- build_rank_qtl_comparison(
  rank1_df,
  yvar = "abs_TSS",
  ylab = "|TSS|",
  rank_id = 1,
  remove_outliers = FALSE
)

save(
  p_extfig3j,
  file = file.path(OBJECT_DIR, "ExtendedDataFig3j.RData")
)

save(
  p_extfig3k,
  file = file.path(OBJECT_DIR, "ExtendedDataFig3k.RData")
)
