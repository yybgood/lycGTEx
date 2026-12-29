options(scipen = 999)

library(ggplot2)
library(cowplot)
library(grid)
library(ragg)

library(ggtree)
library(ggtreeExtra)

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
  source(file.path(FIGURE_PANEL_DIR, "ED1_legend.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED1a.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED1b.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED1c.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED1d.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED1e.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED1f.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED1g.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED1h.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED1i.R"))
}

load(file.path(OBJECT_DIR, "ExtendedDataFig1a.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig1b.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig1c.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig1d.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig1e.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig1f.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig1g.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig1h.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig1i.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig1_tissue_legend.RData"))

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

pa <- add_panel_label(p_extfig1a, "a")
pb <- add_panel_label(p_extfig1b, "b")
pc <- add_panel_label(p_extfig1c, "c")
pd <- add_panel_label(p_extfig1d, "d")
pe <- add_panel_label(p_extfig1e, "e")
pf <- add_panel_label(p_extfig1f, "f")
pg <- add_panel_label(p_extfig1g, "g")
ph <- add_panel_label(p_extfig1h, "h")
pi <- add_panel_label(p_extfig1i, "i")

row1 <- plot_grid(
  pa,
  NULL,
  pb,
  NULL,
  pc,
  NULL,
  p_extfig1_tissue_legend,
  nrow = 1,
  rel_widths = c(
    1.00, 0.06,
    1.00, 0.06,
    1.18, 0.05,
    0.30
  ),
  align = "h",
  axis = "tb"
)

row2 <- plot_grid(
  pd,
  NULL,
  pe,
  NULL,
  pf,
  nrow = 1,
  rel_widths = c(
    1.00, 0.07,
    1.00, 0.07,
    1.00
  ),
  align = "hv",
  axis = "tblr"
)

row3 <- plot_grid(
  pg,
  NULL,
  ph,
  nrow = 1,
  rel_widths = c(
    1.00,
    0.08,
    1.00
  ),
  align = "hv",
  axis = "tblr"
)

row4 <- plot_grid(
  pi,
  ncol = 1
)

row_gap_0 <- ggdraw()
row_gap_1 <- ggdraw()
row_gap_2 <- ggdraw()
row_gap_3 <- ggdraw()

ExtendedDataFig1 <- plot_grid(
  row_gap_0,
  row1,
  row_gap_1,
  row2,
  row_gap_2,
  row3,
  row_gap_3,
  row4,
  ncol = 1,
  rel_heights = c(
    0.045,
    1.00,
    0.045,
    0.9,
    0.050,
    1,
    0.055,
    0.9
  ),
  align = "v"
)

FIG_WIDTH_CM <- 18.3
FIG_HEIGHT_CM <- 23.5

source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig1_NG.pdf"
  ),
  plot = ExtendedDataFig1,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  device = cairo_pdf,
  bg = "white"
)

ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig1_NG.png"
  ),
  plot = ExtendedDataFig1,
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
    "ExtendedDataFig1_NG.tiff"
  ),
  plot = ExtendedDataFig1,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw",
  bg = "white"
)

save(
  ExtendedDataFig1,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig1_assembled.RData"
  )
)

ExtendedDataFig1
