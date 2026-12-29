library(ggplot2)
library(dplyr)
library(tidyr)
library(readxl)
library(Hmisc)
library(GGally)
library(scales)
library(cowplot)
library(gridExtra)
library(grid)
library(RColorBrewer)
library(pheatmap)
library(Rmpfr)
library(ggplotify)
library(ragg)

if (!requireNamespace("ggh4x", quietly = TRUE)) {
  stop("Package 'ggh4x' is required for panel e. Please run install.packages('ggh4x').")
}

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

LINE_AXIS   <- 0.18
LINE_DATA   <- 0.26
LINE_BORDER <- 0.12
LINE_FINE   <- 0.06

tissue_colors <- c(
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
        linewidth = 0.16,
        colour = "black"
      ),
      axis.ticks = element_line(
        linewidth = 0.16,
        colour = "black"
      ),
      panel.grid = element_blank(),
      plot.margin = margin(3, 3, 3, 3, unit = "pt")
    )
}
