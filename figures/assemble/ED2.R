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
  source(file.path(FIGURE_PANEL_DIR, "ED2abc.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED2de.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED2fghi.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED2j.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED2kl.R"))
}

load(file.path(OBJECT_DIR, "ExtendedDataFig2a.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig2b.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig2c.RData"))

load(file.path(OBJECT_DIR, "ExtendedDataFig2d.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig2e.RData"))

load(file.path(OBJECT_DIR, "ExtendedDataFig2f.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig2g.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig2h.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig2i.RData"))

load(file.path(OBJECT_DIR, "ExtendedDataFig2j.RData"))

load(file.path(OBJECT_DIR, "ExtendedDataFig2k.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig2l.RData"))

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

legend_df <- data.frame(
  tissue = factor(
    TISSUE_ORDER,
    levels = TISSUE_ORDER
  ),
  x = 1,
  y = 1
)

legend_source <- ggplot(
  legend_df,
  aes(
    x = x,
    y = y,
    fill = tissue
  )
) +
  geom_point(
    shape = 22,
    size = 2.8,
    colour = NA
  ) +
  scale_fill_manual(
    values = TISSUE_COLORS,
    breaks = TISSUE_ORDER,
    drop = FALSE
  ) +
  guides(
    fill = guide_legend(
      title = NULL,
      ncol = 1,
      byrow = TRUE,
      override.aes = list(
        shape = 22,
        size = 3.2
      )
    )
  ) +
  theme_void(
    base_family = FONT_FAMILY
  ) +
  theme(
    legend.position = "right",
    legend.text = element_text(
      family = FONT_FAMILY,
      size = 6,
      colour = "black"
    ),
    legend.key.width = unit(
      2.8,
      "mm"
    ),
    legend.key.height = unit(2.8, "mm"),
    legend.spacing.y = unit(0, "mm"),
    legend.key.spacing.y = unit(0, "mm"),
    legend.margin = margin(
      0, 0, 0, 0
    )
  )

shared_tissue_legend <- cowplot::get_legend(
  legend_source
)

p_tissue_legend <- ggdraw() +
  draw_grob(
    shared_tissue_legend,
    x = 0,
    y = 0.04,
    width = 1,
    height = 0.92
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
add_panel_label_rightcol <- function(
    plot,
    label,
    x = -0.035,
    y = 0.995
) {

  ggdraw(plot) +
    draw_label(
      label,
      x = x,
      y = y,
      hjust = 0,
      vjust = 1,
      fontfamily = FONT_FAMILY,
      fontface = "bold",
      size = FS_PANEL
    )
}

pa <- add_panel_label(p_extfig2a, "a")
pb <- add_panel_label(p_extfig2b, "b")
pc <- add_panel_label(p_extfig2c, "c")

pd <- add_panel_label(p_extfig2d, "d")
pe <- add_panel_label(p_extfig2e, "e")

pf <- add_panel_label_rightcol(p_extfig2f, "f")
pg <- add_panel_label_rightcol(p_extfig2g, "g")
ph <- add_panel_label_rightcol(p_extfig2h, "h")
pi <- add_panel_label_rightcol(p_extfig2i, "i")

pj <- add_panel_label(p_extfig2j, "j")

pk <- add_panel_label(p_extfig2k, "k")
pl <- add_panel_label(p_extfig2l, "l")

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
    0.055,
    1.00,
    0.055,
    1.00,
    0.035,
    0.28
  ),
  align = "h",
  axis = "tb"
)

left_row1 <- plot_grid(
  pd,
  NULL,
  pe,
  nrow = 1,
  rel_widths = c(
    1,
    0.07,
    1
  ),
  align = "hv",
  axis = "tblr"
)

left_row2 <- plot_grid(
  pj,
  ncol = 1
)

left_row3 <- plot_grid(
  pk,
  NULL,
  pl,
  nrow = 1,
  rel_widths = c(
    1,
    0.07,
    1
  ),
  align = "hv",
  axis = "tblr"
)

left_block <- plot_grid(
  left_row1,
  NULL,
  left_row2,
  NULL,
  left_row3,
  ncol = 1,
  rel_heights = c(
    1.00,
    0.055,
    0.92,
    0.055,
    1.00
  ),
  align = "v"
)

right_block <- plot_grid(
  pf,
  NULL,
  pg,
  NULL,
  ph,
  NULL,
  pi,
  ncol = 1,
  rel_heights = c(
    1.00,
    0.045,
    1.00,
    0.045,
    1.00,
    0.045,
    1.00
  ),
  align = "v"
)

lower_block <- plot_grid(
  left_block,
  NULL,
  right_block,
  nrow = 1,
  rel_widths = c(
    1.82,
    0.11,
    1.00
  ),
  align = "hv",
  axis = "tblr"
)

ExtendedDataFig2 <- plot_grid(
  row1,
  NULL,
  lower_block,
  ncol = 1,
  rel_heights = c(
    0.72,
    0.055,
    2.28
  ),
  align = "v"
)

FIG_WIDTH_CM  <- 18.3
FIG_HEIGHT_CM <- 18

source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig2_NG.pdf"
  ),
  plot = ExtendedDataFig2,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  device = cairo_pdf,
  bg = "white"
)

ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig2_NG.png"
  ),
  plot = ExtendedDataFig2,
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
    "ExtendedDataFig2_NG.tiff"
  ),
  plot = ExtendedDataFig2,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw",
  bg = "white"
)

save(
  ExtendedDataFig2,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig2_assembled.RData"
  )
)

ExtendedDataFig2
