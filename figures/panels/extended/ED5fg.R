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
  "Brain"     = "#45BA74",
  "Intestine" = "#EA7E11"
)

DIRECTION_DIR <- "data/figures/coregulated_direction"

DIRECTION_FILES <- c(
  "ExtendedDataFig5f" = "PSI.direction.txt",
  "ExtendedDataFig5g" = "3utr.direction.txt"
)

build_direction_plot <- function(file_path, qtl_title) {

  df <- read_table(
    file_path,
    col_names = FALSE,
    show_col_types = FALSE
  )

  colnames(df) <- c(
    "cluster_id",
    "gene_count",
    "regulation"
  )

  df2 <- df %>%
    mutate(
      group = case_when(
        gene_count == 2 ~ "2",
        gene_count == 3 ~ "3",
        gene_count == 4 ~ "4",
        gene_count == 5 ~ "5",
        gene_count == 6 ~ "6",
        gene_count == 7 ~ "7",
        gene_count >= 8 ~ ">=8",
        TRUE ~ NA_character_
      )
    ) %>%
    filter(!is.na(group)) %>%
    mutate(
      regulation = factor(
        regulation,
        levels = c(
          "different",
          "same"
        )
      ),
      group = factor(
        group,
        levels = c(
          "2",
          "3",
          "4",
          "5",
          "6",
          "7",
          ">=8"
        )
      )
    )

  df_sum <- df2 %>%
    group_by(
      group,
      regulation
    ) %>%
    summarise(
      n = n(),
      .groups = "drop"
    ) %>%
    group_by(group) %>%
    mutate(
      total = sum(n),
      proportion = n / total
    ) %>%
    ungroup()

  df_plot <- df_sum %>%
    group_by(group) %>%
    arrange(
      match(
        regulation,
        c(
          "same",
          "different"
        )
      ),
      .by_group = TRUE
    ) %>%
    mutate(
      cum = cumsum(n),
      ymin_stack = cum - n,
      ymax_stack = cum
    ) %>%
    ungroup()

  ymax_all <- max(
    df_plot$ymax_stack,
    na.rm = TRUE
  )

  y_limit <- ymax_all * 1.15

  ggplot(
    df_plot,
    aes(
      x = group,
      y = n,
      fill = regulation
    )
  ) +

    geom_col(
      position = "stack",
      width = 0.75
    ) +

    geom_text(
      data = df_plot %>%
        filter(
          regulation == "same"
        ),
      aes(label = n),
      position = position_stack(
        vjust = 0.5,
        reverse = TRUE
      ),
      colour = "white",
      family = FONT_FAMILY,
      size = FS_ANNOT / ggplot2::.pt
    ) +

    scale_fill_manual(
      values = c(
        "different" = "steelblue",
        "same" = "tomato"
      ),
      labels = c(
        "Discordant",
        "Concordant"
      )
    ) +

    scale_y_continuous(
      limits = c(
        0,
        y_limit
      ),
      expand = expansion(
        mult = c(
          0,
          0.02
        )
      )
    ) +

    labs(
      x = if (qtl_title == "Cis-sQTL") "Number of co-regulated sGenes" else "Number of co-regulated 3′aGenes",
      y = "Count",
      title = qtl_title,
      fill = "Regulatory direction"
    ) +

    theme_ng() +

    theme(
      plot.title = element_text(family = FONT_FAMILY, size = FS_AXIS_TITLE, face = "plain", hjust = 0.5),
      legend.position = "inside",
      legend.position.inside = c(
        0.97,
        0.96
      ),
      legend.justification = c(
        1,
        1
      ),
      legend.direction = "vertical",

      legend.title = element_text(
        family = FONT_FAMILY,
        size = FS_LEGEND,
        colour = "black",
        hjust = 0
      ),

      legend.text = element_text(
        family = FONT_FAMILY,
        size = FS_LEGEND,
        colour = "black"
      ),

      legend.background = element_rect(
        fill = NA,
        colour = NA
      ),

      legend.box.background = element_blank(),

      legend.margin = margin(
        0, 0, 0, 0
      ),

      legend.key.height = unit(
        2.0,
        "mm"
      ),

      legend.key.width = unit(
        2.6,
        "mm"
      ),

      legend.spacing.y = unit(
        0.1,
        "mm"
      )
    )
}

p_extfig5f <- build_direction_plot(
  file.path(
    DIRECTION_DIR,
    DIRECTION_FILES["ExtendedDataFig5f"]
  ),
  qtl_title = "Cis-sQTL"
)

p_extfig5g <- build_direction_plot(
  file.path(
    DIRECTION_DIR,
    DIRECTION_FILES["ExtendedDataFig5g"]
  ),
  qtl_title = "Cis-3'aQTL"
)

save(
  p_extfig5f,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig5f.RData"
  )
)

save(
  p_extfig5g,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig5g.RData"
  )
)
