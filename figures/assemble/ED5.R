options(scipen = 999)

library(ggplot2)
library(cowplot)
library(grid)
library(ragg)
library(magick)
FONT_FAMILY <- "Arial"
FS_PANEL <- 9

cowplot::set_null_device("agg")

ROOT <- "."

FIGURE_PANEL_DIR <- file.path(ROOT, "figures/panels/extended")

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")

OUT_DIR <- file.path(ROOT, "fig", "extfig")

dir.create(
  OBJECT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

if (getOption("figures.panels", TRUE)) {
  source(
    file.path(
      FIGURE_PANEL_DIR,
      "ED5a.R"
    )
  )
  source(file.path(FIGURE_PANEL_DIR, "ED5bc.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED5de.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED5fg.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED5h.R"))
}

load(file.path(OBJECT_DIR, "ExtendedDataFig5a.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig5b.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig5c.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig5d.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig5e.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig5f.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig5g.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig5h.RData"))

add_panel_label <- function(
    plot,
    label,
    x = 0.005,
    y = 0.995,
    hjust = 0,
    vjust = 1
) {

  ggdraw(plot) +
    draw_label(
      label,
      x = x,
      y = y,
      hjust = hjust,
      vjust = vjust,
      fontfamily = FONT_FAMILY,
      fontface = "bold",
      size = FS_PANEL
    )
}

pa <- add_panel_label(p_extfig5a, "a")
pb <- add_panel_label(p_extfig5b, "b")
pc <- add_panel_label(p_extfig5c, "c")
pd <- add_panel_label(p_extfig5d, "d")
pe <- add_panel_label(p_extfig5e, "e")
pf <- add_panel_label(p_extfig5f, "f")
pg <- add_panel_label(p_extfig5g, "g")
ph <- add_panel_label(p_extfig5h, "h")

PANEL_GAP <- 0.005
COLUMN_GAP <- 0.08

LEFT_A_HEIGHT <- 1.35
LEFT_LOWER_ROW_HEIGHT <- 0.55

RIGHT_BC_HEIGHT <- 0.6
RIGHT_H_HEIGHT <- 1.4

left_row1 <- plot_grid(
  pa,
  ncol = 1
)

left_row2 <- plot_grid(
  pd,
  NULL,
  pe,
  nrow = 1,
  rel_widths = c(1.00, COLUMN_GAP, 1.00),
  align = "hv",
  axis = "tblr"
)

left_row3 <- plot_grid(
  pf,
  NULL,
  pg,
  nrow = 1,
  rel_widths = c(1.00, COLUMN_GAP, 1.00),
  align = "hv",
  axis = "tblr"
)

left_column <- plot_grid(
  left_row1,
  NULL,
  left_row2,
  NULL,
  left_row3,
  ncol = 1,
  rel_heights = c(
    LEFT_A_HEIGHT,
    PANEL_GAP,
    LEFT_LOWER_ROW_HEIGHT,
    PANEL_GAP,
    LEFT_LOWER_ROW_HEIGHT
  ),
  align = "v"
)

right_row1 <- plot_grid(
  pb,
  NULL,
  pc,
  nrow = 1,
  rel_widths = c(1.00, COLUMN_GAP, 1.00),
  align = "hv",
  axis = "tblr"
)

right_column <- plot_grid(
  right_row1,
  NULL,
  ph,
  ncol = 1,
  rel_heights = c(
    RIGHT_BC_HEIGHT,
    PANEL_GAP,
    RIGHT_H_HEIGHT
  ),
  align = "v"
)

ExtendedDataFig5 <- plot_grid(
  left_column,
  NULL,
  right_column,
  nrow = 1,
  rel_widths = c(1.00, COLUMN_GAP, 1.00),
  align = "hv",
  axis = "tblr"
)

FIG_WIDTH_CM  <- 18.3
FIG_HEIGHT_CM <- 18

source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig5_NG.pdf"
  ),
  plot = ExtendedDataFig5,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  device = cairo_pdf,
  bg = "white"
)

ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig5_NG.png"
  ),
  plot = ExtendedDataFig5,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_png,
  bg = "white"
)

ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig5_NG.tiff"
  ),
  plot = ExtendedDataFig5,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw",
  bg = "white"
)

save(
  ExtendedDataFig5,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig5_assembled.RData"
  )
)

ExtendedDataFig5
