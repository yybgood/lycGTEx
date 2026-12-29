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
      "ED8abc.R"
    )
  )

  source(
    file.path(
      FIGURE_PANEL_DIR,
      "ED8d.R"
    )
  )

  source(
    file.path(
      FIGURE_PANEL_DIR,
      "ED8ef.R"
    )
  )

  source(
    file.path(
      FIGURE_PANEL_DIR,
      "ED8g.R"
    )
  )
}

load(file.path(OBJECT_DIR, "ExtendedDataFig8a.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig8b.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig8c.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig8d.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig8e.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig8f.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig8g.RData"))

load(
  file.path(
    OBJECT_DIR,
    "TransMashr_8tissue_legend.RData"
  )
)

p_tissue_legend <- p_trans_mashr_tissue_legend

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

pa <- add_panel_label(p_extfig8a, "a")
pb <- add_panel_label(p_extfig8b, "b")
pc <- add_panel_label(p_extfig8c, "c")
pd <- add_panel_label(p_extfig8g, "d")
pe <- add_panel_label(p_extfig8d, "e")
pf <- add_panel_label(p_extfig8e, "f")
pg <- add_panel_label(p_extfig8f, "g")

row1 <- plot_grid(
  pa,
  NULL,
  pb,
  NULL,
  pc,
  NULL,
  p_tissue_legend,
  nrow = 1,
  rel_widths = c(
    1.00,
    0.035,
    1.00,
    0.035,
    1.00,
    0.012,
    0.43
  ),
  align = "h"
)

row2 <- plot_grid(
  pd,
  NULL,
  pe,
  NULL,
  pf,
  NULL,
  pg,
  nrow = 1,
  rel_widths = c(
    0.70,
    0.035,
    1.10,
    0.035,
    1.10,
    0.035,
    1.10
  ),
  align = "h",
  axis = "tb"
)

ExtendedDataFig8_core <- plot_grid(
  row1,
  NULL,
  row2,
  ncol = 1,
  rel_heights = c(
    1.00,
    0.055,
    0.95
  )
)

ExtendedDataFig8 <- ggdraw() +
  draw_plot(
    ExtendedDataFig8_core,
    x = 0.018,
    y = 0.018,
    width = 0.964,
    height = 0.964
  )

FIG_WIDTH_CM  <- 18.3
FIG_HEIGHT_CM <- 10

source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig8_NG.pdf"
  ),
  plot = ExtendedDataFig8,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  device = cairo_pdf,
  bg = "white"
)

ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig8_NG.png"
  ),
  plot = ExtendedDataFig8,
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
    "ExtendedDataFig8_NG.tiff"
  ),
  plot = ExtendedDataFig8,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw",
  bg = "white"
)

save(
  ExtendedDataFig8,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig8_assembled.RData"
  )
)
