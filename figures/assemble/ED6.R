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
  source(file.path(FIGURE_PANEL_DIR, "ED6abc.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED6d.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED6e.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED6f.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED6ghi.R"))
}

load(file.path(OBJECT_DIR, "ExtendedDataFig6a.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig6b.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig6c.RData"))

load(file.path(OBJECT_DIR, "ExtendedDataFig6d.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig6e.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig6f.RData"))

load(file.path(OBJECT_DIR, "ExtendedDataFig6g_faceted.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig6h.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig6i.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig6ghi_legend.RData"))

TISSUE_ORDER <- c(
  "Spleen",
  "Muscle",
  "Liver",
  "Brain",
  "Intestine",
  "Kidney"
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

add_panel_label_with_gutter <- function(
    p,
    lab,
    gutter = 0.06
) {

  ggdraw() +

    draw_plot(
      p,
      x = gutter,
      y = 0,
      width = 1 - gutter,
      height = 1
    ) +

    draw_label(
      lab,
      x = 0.005,
      y = 0.995,
      hjust = 0,
      vjust = 1,
      fontfamily = FONT_FAMILY,
      fontface = "bold",
      size = FS_PANEL
    )
}
pa <- add_panel_label(p_extfig6a, "a")
pb <- add_panel_label(p_extfig6b, "b")
pc <- add_panel_label(p_extfig6c, "c")

pd <- add_panel_label(p_extfig6d, "d")
pe <- add_panel_label(p_extfig6e, "e")
pf <- add_panel_label(p_extfig6f, "g")

pg <- add_panel_label_with_gutter(p_extfig6g_faceted, "f", gutter = 0.035)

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

ghi_panels <- pg

ghi_row <- plot_grid(
  ghi_panels,
  p_extfig6ghi_legend,
  nrow = 1,
  rel_widths = c(1.00, 0.28),
  align = "h"
)

LEFT_VERTICAL_GAP <- 0.05

left_block <- plot_grid(
  pd,
  NULL,
  ghi_row,
  ncol = 1,
  rel_heights = c(
    1.80,
    LEFT_VERTICAL_GAP,
    1.00
  ),
  align = "v"
)

RIGHT_VERTICAL_GAP <- 0.05

pf_left <- ggdraw() +
  draw_plot(
    pf,
    x = -0.035,
    y = 0,
    width = 1.035,
    height = 1
  )

right_block <- plot_grid(
  pe,
  NULL,
  pf_left,
  ncol = 1,
  rel_heights = c(
    1.15,
    RIGHT_VERTICAL_GAP,
    1.65
  ),
  align = "v"
)

LOWER_LEFT  <- 1.30
LOWER_RIGHT <- 0.70
LOWER_GAP   <- 0.06

lower_block <- plot_grid(
  left_block,
  NULL,
  right_block,
  nrow = 1,
  rel_widths = c(
    LOWER_LEFT,
    LOWER_GAP,
    LOWER_RIGHT
  ),
  align = "hv",
  axis = "tblr"
)

ExtendedDataFig6 <- plot_grid(
  row1,
  NULL,
  lower_block,
  ncol = 1,
  rel_heights = c(
    0.70,
    0.065,
    1.55
  ),
  align = "v"
)

FIG_WIDTH_CM  <- 18.3
FIG_HEIGHT_CM <- 18.5

source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig6_NG.pdf"
  ),
  plot = ExtendedDataFig6,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  device = cairo_pdf,
  bg = "white"
)

ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig6_NG.png"
  ),
  plot = ExtendedDataFig6,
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
    "ExtendedDataFig6_NG.tiff"
  ),
  plot = ExtendedDataFig6,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw",
  bg = "white"
)

save(
  ExtendedDataFig6,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig6_assembled.RData"
  )
)

ExtendedDataFig6
