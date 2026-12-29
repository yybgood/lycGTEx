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

COREG_DIR <- "data/figures/coregulated_rate"

COREG_FILES <- c(
  "ExtendedDataFig5d" = "6.co-regulated_rate_plot_psi.txt",
  "ExtendedDataFig5e" = "6.co-regulated_rate_plot_3utr.txt"
)

COREG_YLABS <- c(
  "ExtendedDataFig5d" = "cis-sGene",
  "ExtendedDataFig5e" = "cis-3'aGene"
)

build_coreg_rate_plot <- function(file_path, ylab) {

  df <- fread(file_path)
  df <- as.data.frame(df)

  plot_data <- df %>%
    pivot_longer(
      cols = everything(),
      names_to = "tissue",
      values_to = "val"
    ) %>%
    filter(!is.na(val)) %>%
    mutate(
      tissue = T_MAP_6[tissue],
      category = ifelse(
        val >= 2,
        ">= 2",
        "< 2"
      )
    ) %>%
    group_by(
      tissue,
      category
    ) %>%
    summarise(
      sum_value = sum(val),
      .groups = "drop"
    ) %>%
    group_by(tissue) %>%
    mutate(
      percentage = sum_value / sum(sum_value)
    ) %>%
    ungroup()

  unique_tissues <- intersect(
    unname(T_MAP_6),
    unique(plot_data$tissue)
  )

  plot_data$tissue <- factor(
    plot_data$tissue,
    levels = unique_tissues
  )

  plot_data$category <- factor(
    plot_data$category,
    levels = c(
      ">= 2",
      "< 2"
    )
  )

  axis_text_colors <- TISSUE_COLORS_6[
    unique_tissues
  ]

  dot_labels <- setNames(
    rep(
      "●",
      length(unique_tissues)
    ),
    unique_tissues
  )

  p <- ggplot(
    plot_data,
    aes(
      x = tissue,
      y = percentage,
      fill = category
    )
  ) +

    geom_col(
      aes(alpha = category),
      position = "fill",
      width = 0.70
    ) +

    geom_text(
      aes(
        label = ifelse(
          category == ">= 2",
          scales::number(
            percentage * 100,
            accuracy = 0.1
          ),
          ""
        )
      ),
      position = position_stack(
        vjust = 0.5
      ),
      colour = "black",
      family = FONT_FAMILY,
      size = FS_ANNOT / ggplot2::.pt
    ) +

    geom_hline(
      yintercept = 0,
      colour = "skyblue",
      linewidth = LINE_DATA
    ) +

    scale_alpha_manual(
      values = c(
        ">= 2" = 1,
        "< 2" = 0.3
      ),
      guide = "none"
    ) +

    scale_fill_manual(
      values = c(
        ">= 2" = "skyblue",
        "< 2" = "grey60"
      ),
      name = NULL
    ) +

    scale_x_discrete(
      labels = dot_labels
    ) +

    scale_y_continuous(
      breaks = c(
        0,
        0.05,
        0.10,
        0.95,
        0.98,
        1.00
      ),
      labels = scales::percent_format(
        accuracy = 1
      )
    ) +

    scale_y_break(
      breaks = c(
        0.12,
        0.94
      ),
      space = 0.15,
      scales = 2
    ) +

    labs(
      y = "Proportion",
      x = NULL,
      title = ylab
    ) +

    theme_minimal(
      base_family = FONT_FAMILY,
      base_size = FS_AXIS_TEXT
    ) +

    theme(
      panel.grid = element_blank(),

      axis.line.x = element_blank(),
      axis.line.x.bottom = element_blank(),
      axis.line.x.top = element_blank(),

      axis.line.y.left = element_line(
        colour = "black",
        linewidth = LINE_AXIS
      ),
      axis.line.y.right = element_blank(),

      axis.ticks.y.left = element_line(
        colour = "black",
        linewidth = LINE_AXIS
      ),
      axis.ticks.y.right = element_blank(),

      axis.text.y.right = element_blank(),

      axis.text.x = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TEXT + 2,
        colour = axis_text_colors,
        margin = margin(t = 2)
      ),

      axis.text.y = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TEXT,
        colour = "black"
      ),

      axis.title.y = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TITLE,
        colour = "black"
      ),

      plot.title = element_text(family = FONT_FAMILY, size = FS_AXIS_TITLE, face = "plain", hjust = 0.5),
      legend.title = element_blank(),
      legend.position = "top",
      legend.direction = "horizontal",
      legend.justification = "center",

      legend.text = element_text(
        family = FONT_FAMILY,
        size = FS_LEGEND,
        colour = "black"
      ),

      legend.key.height = unit(
        1.8,
        "mm"
      ),

      legend.key.width = unit(
        2.2,
        "mm"
      ),

      legend.spacing.x = unit(
        0.5,
        "mm"
      ),

      legend.box.spacing = unit(
        0,
        "pt"
      ),

      legend.margin = margin(
        0, 0, -3, 0,
        unit = "pt"
      ),

      plot.margin = margin(
        0, 2, 2, 2,
        unit = "pt"
      )
    )

  p
}

p_extfig5d_raw <- build_coreg_rate_plot(
  file.path(
    COREG_DIR,
    COREG_FILES["ExtendedDataFig5d"]
  ),
  COREG_YLABS["ExtendedDataFig5d"]
)

p_extfig5e_raw <- build_coreg_rate_plot(
  file.path(
    COREG_DIR,
    COREG_FILES["ExtendedDataFig5e"]
  ),
  COREG_YLABS["ExtendedDataFig5e"]
)

freeze_ggbreak_plot <- function(p) {

  p_grob <- grid::grid.grabExpr(
    print(p)
  )

  cowplot::ggdraw() +
    cowplot::draw_grob(
      p_grob,
      x = 0,
      y = 0,
      width = 1,
      height = 1
    )
}

p_extfig5d <- freeze_ggbreak_plot(
  p_extfig5d_raw
)

p_extfig5e <- freeze_ggbreak_plot(
  p_extfig5e_raw
)

save(
  p_extfig5d,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig5d.RData"
  )
)

save(
  p_extfig5e,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig5e.RData"
  )
)
