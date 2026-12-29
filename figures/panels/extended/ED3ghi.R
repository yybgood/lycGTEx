options(scipen = 999)

library(ggplot2)
library(data.table)
library(dplyr)
library(ggsignif)
library(scales)
library(cowplot)

ROOT <- "."

DATA_DIR <- file.path(ROOT, "data", "lycgtexplot", "independent_qtl", "re")

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")

dir.create(
  OBJECT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_LEGEND     <- 6
FS_ANNOT      <- 6

LINE_AXIS <- 0.35
LINE_DATA <- 0.45

theme_ng <- function() {
  theme_classic(
    base_family = FONT_FAMILY,
    base_size = FS_AXIS_TEXT
  ) +
    theme(
      axis.title = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TITLE,
        colour = "black",
        face = "plain"
      ),
      axis.text = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TEXT,
        colour = "black",
        face = "plain"
      ),
      axis.line = element_line(
        linewidth = LINE_AXIS,
        colour = "black"
      ),
      axis.ticks = element_line(
        linewidth = LINE_AXIS,
        colour = "black"
      ),
      panel.grid = element_blank(),
      plot.margin = margin(
        2, 3, 2, 2,
        unit = "pt"
      )
    )
}

tissues <- c(
  "brain",
  "liver",
  "gill",
  "skin",
  "intestine",
  "kidney",
  "muscle",
  "splenic"
)

t_map <- c(
  "splenic"   = "Spleen",
  "muscle"    = "Muscle",
  "liver"     = "Liver",
  "brain"     = "Brain",
  "intestine" = "Intestine",
  "kidney"    = "Kidney",
  "gill"      = "Gill",
  "skin"      = "Skin"
)

ts_list <- c(
  "3utr",
  "leafcutterSqtl",
  "PCGsAndLncRNAalleqtl"
)

type_map <- c(
  "3utr"                 = "Cis-3'aQTL",
  "leafcutterSqtl"       = "Cis-sQTL",
  "PCGsAndLncRNAalleqtl" = "Cis-eQTL"
)

pairwise_comparisons <- list(
  c("1", "2"),
  c("2", "3"),
  c("3", "4"),
  c("4", "5"),
  c("5", "6")
)

calc_pvals_mpfr <- function(data, yvar, comparisons) {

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

      n1 <- length(group1)
      n2 <- length(group2)

      if (n1 < 2 || n2 < 2) {
        return(NA)
      }

      p <- wilcox.test(
        group1,
        group2,
        exact = FALSE
      )$p.value

      if (p < 0.001) {
        formatC(
          p,
          format = "e",
          digits = 2
        )
      } else {
        sprintf(
          "%.3f",
          p
        )
      }
    }
  )
}

calc_spearman <- function(x, y) {

  keep <- complete.cases(
    x,
    y
  )

  x <- x[keep]
  y <- y[keep]

  if (length(x) < 3) {
    return(
      list(
        r = NA,
        p = "NA"
      )
    )
  }

  res <- cor.test(
    x,
    y,
    method = "spearman",
    exact = FALSE
  )

  p <- res$p.value

  if (p < 0.001) {
    ptxt <- format(
      p,
      scientific = TRUE
    )
  } else {
    ptxt <- sprintf(
      "%.3f",
      p
    )
  }

  list(
    r = unname(res$estimate),
    p = ptxt
  )
}

build_tss_rank_plot <- function(
    data,
    yvar = "abs_TSS",
    ylab = "|TSS|",
    title_prefix
) {

  data <- data %>%
    filter(
      as.numeric(
        as.character(level)
      ) <= 6
    )

  if (length(unique(data$level)) < 2) {
    return(NULL)
  }

  annotations <- calc_pvals_mpfr(
    data,
    yvar,
    pairwise_comparisons
  )

  ymax <- max(
    data[[yvar]],
    na.rm = TRUE
  )

  y_positions <- ymax +
    seq(
      ymax * 0.10,
      by = ymax * 0.15,
      length.out = length(pairwise_comparisons)
    )

  data <- data %>%
    mutate(
      rank_num = as.numeric(
        as.character(level)
      )
    )

  lm_all <- lm(
    as.formula(
      paste0(
        yvar,
        "~rank_num"
      )
    ),
    data = data
  )

  beta_all <- coef(lm_all)[2]

  p_all <- summary(lm_all)$coefficients[2, 4]

  cor_all <- calc_spearman(
    data$rank_num,
    data[[yvar]]
  )

  data_2_6 <- data %>%
    filter(
      rank_num >= 2
    )

  lm_2_6 <- lm(
    as.formula(
      paste0(
        yvar,
        "~rank_num"
      )
    ),
    data = data_2_6
  )

  beta_2_6 <- coef(lm_2_6)[2]

  p_2_6 <- summary(lm_2_6)$coefficients[2, 4]

  cor_2_6 <- calc_spearman(
    data_2_6$rank_num,
    data_2_6[[yvar]]
  )

  label_all <- paste0(
    "Rank 1-6: ",
    "\u03b2=",
    sprintf(
      "%.3f",
      beta_all
    ),
    "  \u03c1=",
    sprintf(
      "%.2f",
      cor_all$r
    ),
    "  P=",
    cor_all$p
  )

  label_2_6 <- paste0(
    "Rank 2-6: ",
    "\u03b2=",
    sprintf(
      "%.3f",
      beta_2_6
    ),
    "  \u03c1=",
    sprintf(
      "%.2f",
      cor_2_6$r
    ),
    "  P=",
    cor_2_6$p
  )

  ggplot(
    data,
    aes(
      x = factor(level),
      y = .data[[yvar]]
    )
  ) +

    geom_violin(
      aes(
        fill = factor(level)
      ),
      trim = FALSE,
      alpha = 0.7,
      colour = NA
    ) +

    geom_boxplot(
      width = 0.18,
      fill = "white",
      colour = "black",
      outlier.shape = NA,
      linewidth = 0.25
    ) +

    geom_signif(
      comparisons = pairwise_comparisons,
      annotations = annotations,
      y_position = y_positions,
      tip_length = 0.010,
      vjust = -0.35,
      textsize = FS_ANNOT / ggplot2::.pt
    ) +

    geom_smooth(
      data = data_2_6,
      aes(
        x = rank_num,
        y = .data[[yvar]]
      ),
      method = "lm",
      se = FALSE,
      colour = "#4E79A7",
      linewidth = LINE_DATA,
      inherit.aes = FALSE
    ) +

    scale_y_continuous(
  labels = function(x) {
    dplyr::case_when(
      abs(x) >= 1e6 ~ paste0(
        scales::number(
          x / 1e6,
          accuracy = 0.1
        ),
        "M"
      ),
      abs(x) >= 1e3 ~ paste0(
        scales::number(
          x / 1e3,
          accuracy = 1
        ),
        "K"
      ),
      TRUE ~ scales::number(x)
    )
  },
  expand = expansion(
    add = c(0, ymax * 0.06)
  )
) +

    labs(
      x = paste0(
        title_prefix,
        " Independent signal rank"
      ),
      y = ylab
    ) +

    theme_ng() +

    theme(
      legend.position = "none"
    ) +

    annotate(
      "text",
      x = 0.5,
      y = max(y_positions) + ymax * 0.50,
      hjust = 0,
      family = FONT_FAMILY,
      size = FS_ANNOT / ggplot2::.pt,
      colour = "#E15759",
      label = label_all
    ) +

    annotate(
      "text",
      x = 0.5,
      y = max(y_positions) + ymax * 0.36,
      hjust = 0,
      family = FONT_FAMILY,
      size = FS_ANNOT / ggplot2::.pt,
      colour = "#4E79A7",
      label = label_2_6
    )
}

all_qtl_merge <- list()

for (t in ts_list) {

  tt <- type_map[t]

  df_list <- list()

  for (tissue in tissues) {

    message(
      "Processing ",
      tt,
      " ",
      tissue
    )

    infile <- file.path(
      DATA_DIR,
      paste0(
        t,
        ".",
        tissue,
        ".log2aFC.txt.gz"
      )
    )

    if (!file.exists(infile)) {
      stop(
        "Input file not found: ",
        infile
      )
    }

    df <- fread(
      infile
    )

    join_cols <- c(
      "phenotype_id",
      "variant_id"
    )

    if ("group_id" %in% names(df)) {
      join_cols <- c(
        join_cols,
        "group_id"
      )
    }

    df <- df %>%
      select(
        all_of(join_cols),
        rank,
        start_distance
      ) %>%
      mutate(
        abs_TSS = abs(start_distance),
        level = factor(
          pmin(
            rank,
            6
          ),
          levels = 1:6
        )
      )

    df_list[[tissue]] <- df
  }

  combined_df <- bind_rows(
    df_list
  ) %>%
    mutate(
      qtl = tt
    )

  all_qtl_merge[[tt]] <- combined_df
}

p_extfig3g <- build_tss_rank_plot(
  all_qtl_merge[["Cis-eQTL"]],
  title_prefix = "Cis-eQTL"
)

p_extfig3h <- build_tss_rank_plot(
  all_qtl_merge[["Cis-sQTL"]],
  title_prefix = "Cis-sQTL"
)

p_extfig3i <- build_tss_rank_plot(
  all_qtl_merge[["Cis-3'aQTL"]],
  title_prefix = "Cis-3'aQTL"
)

save(
  p_extfig3g,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig3g.RData"
  )
)

save(
  p_extfig3h,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig3h.RData"
  )
)

save(
  p_extfig3i,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig3i.RData"
  )
)

final_TSS <- bind_rows(
  all_qtl_merge
)

save(
  final_TSS,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig3ghi_sourceData.RData"
  )
)
