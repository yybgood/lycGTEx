library(ggplot2)
library(dplyr)
library(tidyr)
library(data.table)
library(scales)
library(grid)
library(cowplot)
library(patchwork)
library(ggbreak)
library(ggh4x)
library(ggpubr)
library(readr)
library(ragg)

options(scipen = 999)

ROOT <- "."
OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
dir.create(OBJECT_DIR,recursive=TRUE,showWarnings=FALSE)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_LEGEND     <- 6
FS_ANNOT      <- 6
FS_PANEL      <- 9

LINE_AXIS <- 0.35
LINE_DATA <- 0.45

QTL_COLORS <- c(
  "Cis-eQTL"   = "#0072B2",
  "Cis-sQTL"   = "#CC79A7",
  "Cis-3'aQTL" = "#999933"
)

QTL_LEVELS <- c(
  "Cis-eQTL",
  "Cis-sQTL",
  "Cis-3'aQTL"
)

TISSUE_COLORS_6 <- c(
  "Spleen"    = "#8D7451",
  "Muscle"    = "#7E227E",
  "Liver"     = "#374E5A",
  "Brain"     = "#45BA74",
  "Intestine" = "#EA7E11",
  "Kidney"    = "#EF5142"
)

TISSUE_COLORS_8 <- c(TISSUE_COLORS_6, Gill="#E2758C", Skin="#F29B80")
TISSUE_COLORS_8["Brain"] <- "#458A74" # Match Fig3e exactly.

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
