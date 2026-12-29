ROOT <- "."
FIGURE_PANEL_DIR <- file.path(ROOT, "figures/panels/main")
OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
OUT_DIR <- file.path(ROOT, "fig", "mainfig")

source("figures/common/Fig3_common.R")

if (getOption("figures.panels", TRUE)) {
  source(file.path(FIGURE_PANEL_DIR, "F3ab.R"))
  source(file.path(FIGURE_PANEL_DIR, "F3d.R"))
  source(file.path(FIGURE_PANEL_DIR, "F3c.R"))
  source(file.path(FIGURE_PANEL_DIR, "F3e.R"))
  source(file.path(FIGURE_PANEL_DIR, "F3f.R"))
  source(file.path(FIGURE_PANEL_DIR, "F3g.R"))
  source(file.path(FIGURE_PANEL_DIR, "F3h.R"))
}

load(file.path(OBJECT_DIR,"Fig3ab.RData"))
p_a<-p_fig3a; p_b<-p_fig3b
load(file.path(OBJECT_DIR,"Fig3d.RData"))
p_d<-p_fig3d
load(file.path(OBJECT_DIR,"Fig3c_credibleSetSize.RData"))
p_c<-p_fig3c
load(file.path(OBJECT_DIR,"Fig3e.RData"))
p_e<-p_fig3e
load(file.path(OBJECT_DIR,"Fig3f.RData"))
p_f<-p_fig3f
load(file.path(OBJECT_DIR,"Fig3g.RData"))
p_g<-p_fig3g
load(file.path(OBJECT_DIR,"Fig3h.RData"))
p_h<-p_fig3h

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
  p_a,
  "a",
  y = 0.94
)

pb <- add_panel_label(
  p_b,
  "b"
)

pc <- add_panel_label(
  p_c,
  "c"
)

pd <- add_panel_label(
  p_d,
  "d"
)

p_e_grob <- grid::grid.grabExpr(
  print(p_e)
)

p_e_fixed <- cowplot::ggdraw() +
  cowplot::draw_grob(
    p_e_grob,
    x = 0,
    y = 0,
    width = 1,
    height = 1
  )

pe <- add_panel_label(
  p_e_fixed,
  "e"
)

pf <- add_panel_label(
  p_f,
  "f"
)

pg <- add_panel_label(
  p_g,
  "g"
)

ph <- add_panel_label(
  p_h,
  "h"
)

top_right_row1 <- plot_grid(
  pb,
  pc,
  nrow = 1,
  rel_widths = c(
    0.85,
    1.15
  )
)

top_right_row2 <- plot_grid(
  pd,
  pe,
  nrow = 1,
  rel_widths = c(
    1.18,
    0.82
  )
)

top_right_core <- plot_grid(
  top_right_row1,
  NULL,
  top_right_row2,
  ncol = 1,
  rel_heights = c(
    0.45,
    0.01,
    0.45
  )
)

fig3_tissue_key_data <- data.frame(
  tissue=factor(names(TISSUE_COLORS_8), levels=names(TISSUE_COLORS_8)), x=1, y=1
)
fig3_tissue_key <- cowplot::get_legend(
  ggplot(fig3_tissue_key_data, aes(x, y, colour=tissue)) +
    geom_point(shape=15, size=2.0) +
    scale_colour_manual(values=TISSUE_COLORS_8, drop=FALSE) +
    guides(colour=guide_legend(nrow=1, byrow=TRUE, title=NULL)) +
    theme_void(base_family=FONT_FAMILY) +
    theme(legend.position="top", legend.text=element_text(size=5.5),
          legend.key.width=unit(2.2, "mm"), legend.key.height=unit(2.5, "mm"),
          legend.spacing.x=unit(0, "mm"), legend.margin=margin(0,0,0,0),
          legend.box.margin=margin(0,0,0,0))
)
top_right <- plot_grid(
  fig3_tissue_key,
  top_right_core,
  ncol = 1,
  rel_heights = c(
    0.08,
    0.92
  )
)

section_top <- plot_grid(
  pa,
  top_right,
  nrow = 1,
  rel_widths = c(
    0.80,
    0.85
  )
)

bottom_left <- plot_grid(
  pf,
  pg,
  ncol = 1,
  rel_heights = c(
    1,
    1
  )
)

section_bottom <- plot_grid(
  bottom_left,
  ph,
  nrow = 1,
  rel_widths = c(
    0.55,
    1.10
  )
)

Fig3 <- plot_grid(
  section_top,
  section_bottom,
  ncol = 1,

  rel_heights = c(
    1.12,
    0.88
  )
)

FIG_WIDTH_CM <- 18.3

FIG_HEIGHT_CM <- 22.2

source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
ng_save(
  filename = file.path(
    OUT_DIR,
    "Fig3_NG.pdf"
  ),
  plot = Fig3,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  device = cairo_pdf,
  bg = "white"
)

ng_save(
  filename = file.path(
    OUT_DIR,
    "Fig3_NG.png"
  ),
  plot = Fig3,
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
    "Fig3_NG.tiff"
  ),
  plot = Fig3,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw",
  bg = "white"
)

save(Fig3, file=file.path(OBJECT_DIR,"Fig3_assembled.RData"))
