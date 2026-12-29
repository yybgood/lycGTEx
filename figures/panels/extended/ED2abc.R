options(scipen = 999)

library(data.table)
library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)
library(grid)
library(cowplot)

ROOT <- "."

PEER_DIR <- file.path(ROOT, "data", "lycgtexplot", "7.peer")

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

TISSUE_ORDER <- c(
  "Spleen",
  "Muscle",
  "Liver",
  "Brain",
  "Intestine",
  "Kidney",
  "Gill",
  "Skin"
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

PEER_FILES <- c(
  "Cis-eQTL" =
    "PCGsAndLncRNAalleqtlall.peer.precision.nosex.tsv",

  "Cis-sQTL" =
    "leafcutterSqtlall.peer.precision.nosex.tsv",

  "Cis-3'aQTL" =
    "3utrall.peer.precision.nosex.tsv"
)

PANEL_MAP <- c(
  "Cis-eQTL"   = "a",
  "Cis-sQTL"   = "b",
  "Cis-3'aQTL" = "c"
)

build_peer_panel <- function(
    qtl_label,
    file_name
) {

  a <- fread(
    file.path(
      PEER_DIR,
      file_name
    )
  )

  a[[1]] <- c(
    "Brain",
    "Gill",
    "Intestine",
    "Kidney",
    "Liver",
    "Muscle",
    "Skin",
    "Spleen"
  )

  df <- as.data.frame(a)

  rownames(df) <- df[[1]]
  df <- df[, -1, drop = FALSE]

  df <- df[
    TISSUE_ORDER,
    ,
    drop = FALSE
  ]

  sub_data <- df[, 1:40, drop = FALSE]

  plot_data <- data.frame(
    Tissue = rownames(sub_data),
    sub_data,
    check.names = FALSE
  )

  long_data <- plot_data %>%
    pivot_longer(
      cols = -Tissue,
      names_to = "Variable",
      values_to = "Value"
    ) %>%
    mutate(
      Index = as.numeric(
        sub("V", "", Variable)
      ),
      Tissue = factor(
        Tissue,
        levels = TISSUE_ORDER
      )
    )

  ggplot(
    long_data,
    aes(
      x = Index,
      y = 1 / Value,
      colour = Tissue,
      group = Tissue
    )
  ) +
    geom_line(
      linewidth = LINE_DATA,
      alpha = 0.9
    ) +
    scale_colour_manual(
      values = TISSUE_COLORS,
      breaks = TISSUE_ORDER,
      drop = FALSE
    ) +
    scale_x_continuous(
      breaks = seq(
        0,
        40,
        by = 5
      ),
      expand = expansion(
        mult = c(
          0.01,
          0.01
        )
      )
    ) +
    scale_y_continuous(
      breaks = seq(
        0,
        150,
        by = 50
      ),
      expand = expansion(
        mult = c(
          0.01,
          0.01
        )
      )
    ) +
    labs(
      x = paste0(
        qtl_label,
        " PEER factor"
      ),
      y = "Factor weight variance"
    ) +
    theme_ng() +
    theme(
      legend.position = "none",
      axis.ticks.length = unit(
        1.0,
        "mm"
      ),
      plot.margin = margin(
        2, 3, 2, 2,
        unit = "pt"
      )
    )
}

p_extfig2a <- build_peer_panel(
  "Cis-eQTL",
  PEER_FILES["Cis-eQTL"]
)

p_extfig2b <- build_peer_panel(
  "Cis-sQTL",
  PEER_FILES["Cis-sQTL"]
)

p_extfig2c <- build_peer_panel(
  "Cis-3'aQTL",
  PEER_FILES["Cis-3'aQTL"]
)

save(
  p_extfig2a,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig2a.RData"
  )
)

save(
  p_extfig2b,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig2b.RData"
  )
)

save(
  p_extfig2c,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig2c.RData"
  )
)
