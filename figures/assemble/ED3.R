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
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

if (getOption("figures.panels", TRUE)) {
  source(file.path(
    FIGURE_PANEL_DIR,
    "ED3abcdefjk.R"
  ))

  source(file.path(
    FIGURE_PANEL_DIR,
    "ED3ghi.R"
  ))

  source(file.path(
    FIGURE_PANEL_DIR,
    "ED3lmn.R"
  ))
}

load(file.path(OBJECT_DIR, "ExtendedDataFig3a.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig3b.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig3c.RData"))

load(file.path(OBJECT_DIR, "ExtendedDataFig3d.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig3e.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig3f.RData"))

load(file.path(OBJECT_DIR, "ExtendedDataFig3g.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig3h.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig3i.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig3j.RData"))

load(file.path(OBJECT_DIR, "ExtendedDataFig3k.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig3l.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig3m.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig3n.RData"))

TISSUE_ORDER_6 <- c(
  "Spleen",
  "Muscle",
  "Liver",
  "Brain",
  "Intestine",
  "Kidney"
)

TISSUE_COLORS_6 <- c(
  "Spleen"    = "#8D7451",
  "Muscle"    = "#7E227E",
  "Liver"     = "#374E5A",
  "Brain"     = "#45BA74",
  "Intestine" = "#EA7E11",
  "Kidney"    = "#EF5142"
)

legend_df_6 <- data.frame(
  Tissue = factor(
    TISSUE_ORDER_6,
    levels = TISSUE_ORDER_6
  ),
  x = seq_along(TISSUE_ORDER_6),
  y = 1
)

legend_source_6 <- ggplot(
  legend_df_6,
  aes(
    x = x,
    y = y,
    fill = Tissue
  )
) +
  geom_point(
    shape = 22,
    size = 2.8,
    colour = NA
  ) +
  scale_fill_manual(
    values = TISSUE_COLORS_6,
    breaks = TISSUE_ORDER_6,
    drop = FALSE
  ) +
  guides(
    fill = guide_legend(
      title = NULL,
      nrow = 1,
      byrow = TRUE,
      override.aes = list(
        shape = 22,
        size = 3.0
      )
    )
  ) +
  theme_void(
    base_family = FONT_FAMILY
  ) +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.text = element_text(
      family = FONT_FAMILY,
      size = 6,
      colour = "black"
    ),
    legend.key.width = unit(
      2.8,
      "mm"
    ),
    legend.key.height = unit(
      2.8,
      "mm"
    ),
    legend.spacing.x = unit(
      0.8,
      "mm"
    ),
    legend.margin = margin(
      0, 0, 0, 0
    ),
    legend.box.margin = margin(
      0, 0, 0, 0
    )
  )

shared_tissue_legend_6 <- cowplot::get_legend(
  legend_source_6
)

p_tissue_legend_6 <- ggdraw() +
  draw_grob(
    shared_tissue_legend_6,
    x = 0,
    y = 0,
    width = 1,
    height = 1
  )

QTL_LEVELS_JK <- c(
  "Cis-eQTL",
  "Cis-sQTL",
  "Cis-3'aQTL"
)

QTL_COLORS_JK <- c(
  "Cis-eQTL"   = "#E64B35",
  "Cis-sQTL"   = "#4DBBD5",
  "Cis-3'aQTL" = "#00A087"
)

qtl_legend_df <- data.frame(
  QTL = factor(
    QTL_LEVELS_JK,
    levels = QTL_LEVELS_JK
  ),
  x = seq_along(QTL_LEVELS_JK),
  y = 1
)

qtl_legend_source <- ggplot(
  qtl_legend_df,
  aes(
    x = x,
    y = y,
    fill = QTL
  )
) +
  geom_point(
    shape = 22,
    size = 2.8,
    colour = NA
  ) +
  scale_fill_manual(
    values = QTL_COLORS_JK,
    breaks = QTL_LEVELS_JK,
    drop = FALSE
  ) +
  guides(
    fill = guide_legend(
      title = NULL,
      nrow = 1,
      byrow = TRUE,
      override.aes = list(
        shape = 22,
        size = 3.0
      )
    )
  ) +
  theme_void(
    base_family = FONT_FAMILY
  ) +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.text = element_text(
      family = FONT_FAMILY,
      size = 6,
      colour = "black"
    ),
    legend.key.width = unit(
      2.8,
      "mm"
    ),
    legend.key.height = unit(
      2.8,
      "mm"
    ),
    legend.spacing.x = unit(
      0.8,
      "mm"
    ),
    legend.margin = margin(
      0, 0, 0, 0
    ),
    legend.box.margin = margin(
      0, 0, 0, 0
    )
  )

shared_qtl_legend_jk <- cowplot::get_legend(
  qtl_legend_source
)

p_qtl_legend_jk <- ggdraw() +
  draw_grob(
    shared_qtl_legend_jk,
    x = 0,
    y = 0,
    width = 1,
    height = 1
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

pa <- add_panel_label(p_extfig3a, "a")
pb <- add_panel_label(p_extfig3b, "b")
pc <- add_panel_label(p_extfig3c, "c")

pd <- add_panel_label(p_extfig3d, "d")
pe <- add_panel_label(p_extfig3e, "e")
pf <- add_panel_label(p_extfig3f, "f")

pg <- add_panel_label(p_extfig3g, "g")
ph <- add_panel_label(p_extfig3h, "h")
pi <- add_panel_label(p_extfig3i, "i")
pj <- add_panel_label(p_extfig3j, "j")

pk <- add_panel_label(p_extfig3k, "k")
pl <- add_panel_label(p_extfig3l, "l")
pm <- add_panel_label(p_extfig3m, "m")
pn <- add_panel_label(p_extfig3n, "n")

row1 <- plot_grid(
  pa,
  NULL,
  pb,
  NULL,
  pc,
  nrow = 1,
  rel_widths = c(
    1.00,
    0.055,
    1.00,
    0.055,
    1.00
  ),
  align = "hv",
  axis = "tblr"
)

row2 <- plot_grid(
  pd,
  NULL,
  pe,
  NULL,
  pf,
  nrow = 1,
  rel_widths = c(
    1.00,
    0.055,
    1.00,
    0.055,
    1.00
  ),
  align = "hv",
  axis = "tblr"
)

row3 <- plot_grid(
  pg,
  NULL,
  ph,
  NULL,
  pi,
  nrow = 1,
  rel_widths = c(
    1.00,
    0.045,
    1.00,
    0.045,
    1.00
  ),
  align = "hv",
  axis = "tblr"
)

JK_GAP <- 0.035

jk_panels <- plot_grid(
  pj,
  NULL,
  pk,
  nrow = 1,
  rel_widths = c(
    1.00,
    JK_GAP,
    1.00
  ),
  align = "hv",
  axis = "tblr"
)

jk_block <- plot_grid(
  p_qtl_legend_jk,
  jk_panels,
  ncol = 1,
  rel_heights = c(
    0.16,
    1.00
  ),
  align = "v"
)

pl_nolegend <- pl + theme(legend.position = "none")
pm_nolegend <- pm + theme(legend.position = "none")
pn_nolegend <- pn + theme(legend.position = "none")

LMN_GAP <- 0.035

lmn_panels <- plot_grid(
  pl_nolegend,
  NULL,
  pm_nolegend,
  NULL,
  pn_nolegend,
  nrow = 1,
  rel_widths = c(
    1.00,
    LMN_GAP,
    1.00,
    LMN_GAP,
    1.00
  ),
  align = "hv",
  axis = "tblr"
)

lmn_block <- plot_grid(
  p_tissue_legend_6,
  lmn_panels,
  ncol = 1,
  rel_heights = c(
    0.16,
    1.00
  ),
  align = "v"
)

ROW4_JK_WIDTH  <- 1.20
ROW4_GAP       <- 0.055
ROW4_LMN_WIDTH <- 1.89

row4 <- plot_grid(
  jk_block,
  NULL,
  lmn_block,
  nrow = 1,
  rel_widths = c(
    ROW4_JK_WIDTH,
    ROW4_GAP,
    ROW4_LMN_WIDTH
  ),
  align = "hv",
  axis = "tblr"
)

ExtendedDataFig3 <- plot_grid(
  row1,
  NULL,
  row2,
  NULL,
  row3,
  NULL,
  row4,
  ncol = 1,
  rel_heights = c(
    1.00,
    0.055,
    1.00,
    0.055,
    0.90,
    0.055,
    0.80
  ),
  align = "v"
)

FIG_WIDTH_CM  <- 18.3
FIG_HEIGHT_CM <- 23.5

source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
ng_save(
  file.path(
    OUT_DIR,
    "ExtendedDataFig3_NG.pdf"
  ),
  ExtendedDataFig3,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  device = cairo_pdf,
  bg = "white"
)

ng_save(
  file.path(
    OUT_DIR,
    "ExtendedDataFig3_NG.png"
  ),
  ExtendedDataFig3,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_png,
  bg = "white"
)

ng_save(
  file.path(
    OUT_DIR,
    "ExtendedDataFig3_NG.tiff"
  ),
  ExtendedDataFig3,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw",
  bg = "white"
)

save(
  ExtendedDataFig3,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig3_assembled.RData"
  )
)

ExtendedDataFig3
