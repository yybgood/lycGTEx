options(scipen = 999)

library(ggplot2)
library(dplyr)
library(tidyr)
library(data.table)
library(scales)
library(grid)
library(cowplot)
library(ggbreak)
library(ggpubr)
library(readr)
library(ragg)

ROOT <- "."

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
FS_PANEL      <- 9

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
      legend.title = element_text(
        family = FONT_FAMILY,
        size = FS_LEGEND,
        colour = "black",
        face = "plain"
      ),
      legend.text = element_text(
        family = FONT_FAMILY,
        size = FS_LEGEND,
        colour = "black",
        face = "plain"
      ),
      plot.title = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TITLE,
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
        2, 2, 2, 2,
        unit = "pt"
      )
    )
}

T_MAP_6 <- c(
  "splenic"   = "Spleen",
  "muscle"    = "Muscle",
  "liver"     = "Liver",
  "brain"     = "Brain",
  "intestine" = "Intestine",
  "kidney"    = "Kidney"
)

TISSUE_COLORS_6 <- c(
  "Muscle"    = "#7E227E",
  "Spleen"    = "#8D7451",
  "Liver"     = "#374E5A",
  "Kidney"    = "#EF5142",
  "Brain"     = "#458A74",
  "Intestine" = "#EA7E11"
)

VIOLIN_DIR <- "data/figures/coregulated_clusters"

VIOLIN_FILES <- c(
  "ExtendedDataFig5b" = "3.gene_cluster_violin_psi.all.tissue.txt",
  "ExtendedDataFig5c" = "3.gene_cluster_violin_3utr.alltissue.txt"
)

VIOLIN_YLABS <- list(
  "ExtendedDataFig5b" = expression("|aFC (" * log[2] * ")|"),
  "ExtendedDataFig5c" = expression("|aFC (" * log[2] * ")|")
)

format_p_sci <- function(p) {
  if (is.na(p)) {
    return("NA")
  }

  if (p == 0) {
    return("< 1e-300")
  }

  formatC(
    p,
    format = "e",
    digits = 1
  )
}

get_pairwise_p <- function(
    pw_matrix,
    group1,
    group2
) {
  if (
    group1 %in% rownames(pw_matrix) &&
      group2 %in% colnames(pw_matrix)
  ) {
    return(
      pw_matrix[
        group1,
        group2
      ]
    )
  }

  if (
    group2 %in% rownames(pw_matrix) &&
      group1 %in% colnames(pw_matrix)
  ) {
    return(
      pw_matrix[
        group2,
        group1
      ]
    )
  }

  NA_real_
}

build_cluster_violin_plot <- function(
    file_path,
    ylab
) {

  data <- read.table(
    file_path,
    header = FALSE
  )

  colnames(data) <- c(
    "Sample",
    "Group",
    "Value"
  )

  data$Group <- as.numeric(
    data$Group
  )

  data$Group3 <- ifelse(
    data$Group == 1,
    "1",
    ifelse(
      data$Group == 2,
      "2",
      ">2"
    )
  )

  data$Group3 <- factor(
    data$Group3,
    levels = c(
      "1",
      "2",
      ">2"
    )
  )

  pairwise_res <- pairwise.wilcox.test(
    data$Value,
    data$Group3,
    p.adjust.method = "BH"
  )

  trend_res <- cor.test(
    data$Group,
    data$Value,
    method = "spearman"
  )

  p12 <- get_pairwise_p(
    pairwise_res$p.value,
    "1",
    "2"
  )

  p2gt <- get_pairwise_p(
    pairwise_res$p.value,
    "2",
    ">2"
  )

  p1gt <- get_pairwise_p(
    pairwise_res$p.value,
    "1",
    ">2"
  )

  ymax <- max(
    data$Value,
    na.rm = TRUE
  )

  yrange <- diff(
    range(
      data$Value,
      na.rm = TRUE
    )
  )

  if (
    !is.finite(yrange) ||
      yrange == 0
  ) {
    yrange <- 1
  }

  kw_y <- ymax +
    0.05 * yrange

  pair_y <- c(
    ymax + 0.06 * yrange,
    ymax + 0.16 * yrange,
    ymax + 0.26 * yrange
  )

  pair_annotations <- c(
    paste0(
      "P = ",
      format_p_sci(p12)
    ),
    paste0(
      "P = ",
      format_p_sci(p2gt)
    ),
    paste0(
      "P = ",
      format_p_sci(p1gt)
    )
  )

  ggplot(
    data,
    aes(
      x = Group3,
      y = Value,
      fill = Group3
    )
  ) +

    geom_violin(
      trim = FALSE,
      linewidth = 0.25
    ) +

    geom_boxplot(
      width = 0.10,
      outlier.shape = NA,
      colour = "black",
      fill = "white",
      linewidth = 0.25
    ) +

    scale_fill_manual(
      values = c(
        "1" = "#A3DAC9",
        "2" = "#FDBBA1",
        ">2" = "#BBC6E0"
      )
    ) +

    labs(
      x = "Number of co-regulated genes",
      y = ylab
    ) +

    ggpubr::stat_pvalue_manual(
      data.frame(
        group1 = c(
          "1",
          "2",
          "1"
        ),
        group2 = c(
          "2",
          ">2",
          ">2"
        ),
        y.position = pair_y,
        label = pair_annotations
      ),
      label = "label",
      xmin = "group1",
      xmax = "group2",
      y.position = "y.position",
      tip.length = 0.01,
      bracket.size = 0.30,
      size = FS_ANNOT / ggplot2::.pt,
      family = FONT_FAMILY
    ) +

    coord_cartesian(
      ylim = c(
        NA,
        ymax + 0.40 * yrange
      ),
      clip = "off"
    ) +

    theme_ng() +

    theme(
      legend.position = "none",
      plot.margin = margin(
        3, 3, 2, 2,
        unit = "pt"
      )
    )
}

p_extfig5b <- build_cluster_violin_plot(
  file.path(
    VIOLIN_DIR,
    VIOLIN_FILES["ExtendedDataFig5b"]
  ),
  VIOLIN_YLABS[["ExtendedDataFig5b"]]
)

p_extfig5c <- build_cluster_violin_plot(
  file.path(
    VIOLIN_DIR,
    VIOLIN_FILES["ExtendedDataFig5c"]
  ),
  VIOLIN_YLABS[["ExtendedDataFig5c"]]
)

save(
  p_extfig5b,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig5b.RData"
  )
)

save(
  p_extfig5c,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig5c.RData"
  )
)
