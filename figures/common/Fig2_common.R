library(ggplot2)
library(dplyr)
library(data.table)
library(scales)
library(grid)
library(cowplot)
library(patchwork)
library(ggpubr)
library(qvalue)
library(ggpointdensity)
library(ggsignif)
library(Rmpfr)
library(sysfonts)
library(showtext)
options(scipen = 999)

ROOT <- "."
OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
dir.create(OBJECT_DIR,recursive=TRUE,showWarnings=FALSE)

library(ragg)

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
