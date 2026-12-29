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
  python <- Sys.getenv("PYTHON", if (.Platform$OS.type == "windows") "python" else "python3")
  if (system2(python, file.path(FIGURE_PANEL_DIR, "ED9a.py")) != 0L) stop("ED9a rendering failed")
  source(file.path(FIGURE_PANEL_DIR, "ED9a.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED9b.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED9c.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED9d.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED9e.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED9f.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED9g.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED9h.R"))
}

load(file.path(OBJECT_DIR, "ExtendedDataFig9a.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig9b.RData"))

load(file.path(OBJECT_DIR, "ExtendedDataFig9c.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig9d.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig9e.RData"))

load(file.path(OBJECT_DIR, "ExtendedDataFig9f.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig9g.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig9h.RData"))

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

pa <- add_panel_label(p_extfig9a, "a")
pb <- add_panel_label(p_extfig9b, "b")

pc <- add_panel_label(p_extfig9c, "c")
pd <- add_panel_label(p_extfig9d, "d")
pe <- add_panel_label(p_extfig9e, "e")

pf <- add_panel_label(p_extfig9f, "f")
pg <- add_panel_label(p_extfig9g, "g")
ph <- add_panel_label(p_extfig9h, "h")

row1 <- plot_grid(
  pa,
  NULL,
  pb,
  nrow = 1,
  rel_widths = c(
    1.00,
    0.08,
    1.00
  ),
  align = "hv",
  axis = "tblr"
)

row2 <- plot_grid(
  pc,
  NULL,
  pd,
  NULL,
  pe,
  nrow = 1,
  rel_widths = c(
    1.00,
    0.06,
    1.00,
    0.06,
    1.00
  ),
  align = "hv",
  axis = "tblr"
)

row3 <- plot_grid(
  pf,
  NULL,
  pg,
  NULL,
  ph,
  nrow = 1,
  rel_widths = c(
    1.00,
    0.06,
    1.00,
    0.06,
    1.00
  ),
  align = "hv",
  axis = "tblr"
)

ExtendedDataFig9 <- plot_grid(
  row1,
  NULL,
  row2,
  NULL,
  row3,
  ncol = 1,
  rel_heights = c(
    1.00,
    0.065,
    0.9,
    0.065,
    0.9
  ),
  align = "v"
)

FIG_WIDTH_CM  <- 18.3
FIG_HEIGHT_CM <- 18

source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig9_NG.pdf"
  ),
  plot = ExtendedDataFig9,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  device = cairo_pdf,
  bg = "white"
)

ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig9_NG.png"
  ),
  plot = ExtendedDataFig9,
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
    "ExtendedDataFig9_NG.tiff"
  ),
  plot = ExtendedDataFig9,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw",
  bg = "white"
)

save(
  ExtendedDataFig9,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig9_assembled.RData"
  )
)

ExtendedDataFig9
