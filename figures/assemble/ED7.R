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
  source(file.path(FIGURE_PANEL_DIR, "ED7a.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED7b.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED7c.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED7d.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED7e.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED7f.R"))
}

load(file.path(OBJECT_DIR, "ExtendedDataFig7a.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig7b.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig7c.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig7d.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig7e.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig7f.RData"))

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

pa <- add_panel_label(ggdraw() + draw_plot(p_extfig7a, y=0.06, height=0.88), "a")
pb <- add_panel_label(p_extfig7c, "b")
pc <- add_panel_label(p_extfig7b, "c")
pd <- add_panel_label(p_extfig7d, "d")
pe <- add_panel_label(p_extfig7e, "e")
pf <- add_panel_label(p_extfig7f, "f")

bc_row <- plot_grid(
  pb,
  NULL,
  pc,
  nrow = 1,
  rel_widths = c(
    1.00,
    0.055,
    1.00
  ),
  align = "hv",
  axis = "tblr"
)

right_block <- plot_grid(
  bc_row,
  NULL,
  pd,
  ncol = 1,
  rel_heights = c(
    1.00,
    0.055,
    1.00
  ),
  align = "v"
)

row1 <- plot_grid(
  pa,
  NULL,
  right_block,
  nrow = 1,
  rel_widths = c(
    1.00,
    0.07,
    2.00
  ),
  align = "hv",
  axis = "tblr"
)

row2_main <- plot_grid(
  p_extfig7e, p_extfig7f, nrow=1, rel_widths=c(1.08,1),
  align="hv", axis="tblr", labels=c("e","f"),
  label_size=FS_PANEL, label_fontfamily=FONT_FAMILY, label_fontface="bold"
)
row2 <- plot_grid(row2_main, NULL, p_tissue_legend, nrow=1,
                  rel_widths=c(2.07,0.035,0.30))

ExtendedDataFig7 <- plot_grid(
  row1,
  NULL,
  row2,
  ncol = 1,
  rel_heights = c(
    1.55,
    0.07,
    0.78
  ),
  align = "v"
)

FIG_WIDTH_CM  <- 18.3
FIG_HEIGHT_CM <- 18.0

source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig7_NG.pdf"
  ),
  plot = ExtendedDataFig7,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  device = cairo_pdf,
  bg = "white"
)

ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig7_NG.png"
  ),
  plot = ExtendedDataFig7,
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
    "ExtendedDataFig7_NG.tiff"
  ),
  plot = ExtendedDataFig7,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw",
  bg = "white"
)

save(
  ExtendedDataFig7,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig7_assembled.RData"
  )
)

ExtendedDataFig7
