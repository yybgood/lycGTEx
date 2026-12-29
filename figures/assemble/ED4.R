options(scipen = 999)

library(ggplot2)
library(cowplot)
library(grid)
library(ragg)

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
      "ED4abcde.R"
    )
  )

  source(
    file.path(
      FIGURE_PANEL_DIR,
      "ED4fgh.R"
    )
  )
}

load(
  file.path(
    OBJECT_DIR,
    "ExtendedDataFig4abcde.RData"
  )
)

load(
  file.path(
    OBJECT_DIR,
    "ExtendedDataFig4fgh.RData"
  )
)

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

pa <- add_panel_label(
  p_extfig4a,
  "a"
)

pb <- add_panel_label(
  p_extfig4b,
  "b"
)

pc <- add_panel_label(
  p_extfig4c,
  "c"
)

pd <- add_panel_label(
  p_extfig4d,
  "d"
)

pe <- add_panel_label(
  p_extfig4e,
  "e"
)

pf <- add_panel_label(
  p_extfig4f,
  "f"
)

pg <- add_panel_label(
  p_extfig4g,
  "g"
)

ph <- add_panel_label(
  p_extfig4h,
  "h"
)

ROW1_GAP <- 0.035

row1 <- plot_grid(
  pa,
  NULL,
  pb,
  NULL,
  pc,
  NULL,
  pd,
  nrow = 1,
  rel_widths = c(
    1.00,
    ROW1_GAP,
    1.00,
    ROW1_GAP,
    1.00,
    ROW1_GAP,
    1.00
  ),
  align = "hv",
  axis = "tblr"
)

ROW2_GAP <- 0.055

row2 <- plot_grid(
  pe,
  NULL,
  pf,
  nrow = 1,
  rel_widths = c(
    0.90,
    ROW2_GAP,
    1.35
  ),
  align = "hv",
  axis = "tblr"
)

ROW3_GAP <- 0.055

row3 <- plot_grid(
  pg,
  NULL,
  ph,
  nrow = 1,
  rel_widths = c(
    1.25,
    ROW3_GAP,
    1.00
  ),
  align = "hv",
  axis = "tblr"
)

ExtendedDataFig4 <- plot_grid(
  row1,
  NULL,
  row2,
  NULL,
  row3,
  ncol = 1,
  rel_heights = c(
    0.68,
    0.055,
    0.75,
    0.055,
    0.75
  ),
  align = "v"
)

FIG_WIDTH_CM  <- 18.3
FIG_HEIGHT_CM <- 17

source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig4_NG.pdf"
  ),
  plot = ExtendedDataFig4,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  device = cairo_pdf,
  bg = "white"
)

ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig4_NG.png"
  ),
  plot = ExtendedDataFig4,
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
    "ExtendedDataFig4_NG.tiff"
  ),
  plot = ExtendedDataFig4,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw",
  bg = "white"
)

save(
  ExtendedDataFig4,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig4_assembled.RData"
  )
)
