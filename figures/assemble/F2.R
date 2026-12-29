ROOT <- "."
FIGURE_PANEL_DIR <- file.path(ROOT, "figures/panels/main")
OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
OUT_DIR <- file.path(ROOT, "fig", "mainfig")

source("figures/common/Fig2_common.R")

if (getOption("figures.panels", TRUE)) {
  source(file.path(FIGURE_PANEL_DIR, "F2abc.R"))
  source(file.path(FIGURE_PANEL_DIR, "F2d.R"))
  source(file.path(FIGURE_PANEL_DIR, "F2e.R"))
  source(file.path(FIGURE_PANEL_DIR, "F2f.R"))
  source(file.path(FIGURE_PANEL_DIR, "F2g.R"))
  source(file.path(FIGURE_PANEL_DIR, "F2h.R"))
  source(file.path(FIGURE_PANEL_DIR, "F2ijkl.R"))
}

load(file.path(OBJECT_DIR,"Fig2abc.RData"))
p_a<-p_fig2a; p_b<-p_fig2b; p_c<-p_fig2c; p_tissue_legend<-p_fig2_tissue_legend
load(file.path(OBJECT_DIR,"Fig2d.RData"))
p_d<-p_fig2d
load(file.path(OBJECT_DIR,"Fig2e.RData"))
p_e<-p_fig2e
load(file.path(OBJECT_DIR,"Fig2f.RData"))
p_f<-p_fig2f
load(file.path(OBJECT_DIR,"Fig2g.RData"))
p_g<-p_fig2g
load(file.path(OBJECT_DIR,"Fig2h.RData"))
p_h<-p_fig2h
load(file.path(OBJECT_DIR,"Fig2ijkl.RData"))
p_i<-p_fig2i; p_j<-p_fig2j; p_k<-p_fig2k; p_l<-p_fig2l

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

pa <- add_panel_label(p_a, "a")
pb <- add_panel_label(p_b, "b")
pc <- add_panel_label(p_c, "c")
pd <- add_panel_label(p_d, "d")
pe <- add_panel_label(p_e, "e")
pf <- add_panel_label(p_f, "f")
pg <- add_panel_label(p_g, "g")
ph <- add_panel_label(p_h, "h")
pi <- add_panel_label(p_i, "i")
pj <- add_panel_label(p_j, "j")
pk <- add_panel_label(p_k, "k")
pl <- add_panel_label(p_l, "l")

row1 <- plot_grid(
  pa,
  NULL,
  pb,
  NULL,
  pc,
  p_tissue_legend,
  nrow = 1,
  rel_widths = c(
    1,
    0.04,
    1,
    0.04,
    1,
    0.32
  )
)

row2 <- plot_grid(
  pd,
  NULL,
  pe,
  NULL,
  pf,
  nrow = 1,
  rel_widths = c(
    1,
    0.04,
    1.10,
    0.04,
    1
  )
)

row3 <- plot_grid(
  pg,
  NULL,
  ph,
  NULL,
  pi,
  nrow = 1,
  rel_widths = c(
    1,
    0.04,
    1,
    0.04,
    1
  )
)

row4 <- plot_grid(
  pj,
  NULL,
  pk,
  NULL,
  pl,
  nrow = 1,
  rel_widths = c(
    1,
    0.04,
    1,
    0.04,
    1
  )
)

Fig2 <- plot_grid(
  row1,
  NULL,
  row2,
  NULL,
  row3,
  NULL,
  row4,
  ncol = 1,
  rel_heights = c(
    1,
    0.05,
    1,
    0.05,
    1,
    0.05,
    1
  )
)

FIG_WIDTH_CM <- 18.3

FIG_HEIGHT_CM <- 19

source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
ng_save(
  filename = file.path(OUT_DIR, "Fig2_NG.pdf"),
  plot = Fig2,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  device = cairo_pdf,
  bg = "white"
)

ng_save(
  filename = file.path(OUT_DIR, "Fig2_NG.png"),
  plot = Fig2,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_png,
  bg = "white"
)

ng_save(
  filename = file.path(OUT_DIR, "Fig2_NG.tiff"),
  plot = Fig2,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw",
  bg = "white"
)

save(Fig2, file=file.path(OBJECT_DIR,"Fig2_assembled.RData"))
