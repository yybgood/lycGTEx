ROOT <- "."
FIGURE_PANEL_DIR <- file.path(ROOT, "figures/panels/main")
OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
OUT_DIR <- file.path(ROOT, "fig", "mainfig")

source("figures/common/Fig5_common.R")

RUN_GENERATORS <- TRUE
FIG5D_VERSION <- "fixed"
stopifnot(FIG5D_VERSION %in% c("fixed", "clustered"))

if (RUN_GENERATORS) {
  source(file.path(FIGURE_PANEL_DIR, "F5abc.R"))
  source(file.path(FIGURE_PANEL_DIR, "F5d.R"))
  source(file.path(FIGURE_PANEL_DIR, "F5e.R"))
  source(file.path(FIGURE_PANEL_DIR, "F5f.R"))
  source(file.path(FIGURE_PANEL_DIR, "F5g.R"))
  source(file.path(FIGURE_PANEL_DIR, "F5h.R"))
  source(file.path(FIGURE_PANEL_DIR, "F5i.R"))
}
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
load(file.path(OBJECT_DIR,"Fig5abc.RData"))
p_a<-p_fig5a; p_b<-p_fig5b; p_c<-p_fig5c; p_abc_legends<-p_fig5_abc_legends
load(file.path(OBJECT_DIR,"Fig5d.RData"))
p_d <- if (FIG5D_VERSION == "clustered") p_fig5d_clustered else p_fig5d_fixed
load(file.path(OBJECT_DIR,"Fig5e.RData"))
p_e<-p_fig5e
load(file.path(OBJECT_DIR,"Fig5f.RData"))
p_f<-p_fig5f
load(file.path(OBJECT_DIR,"Fig5g.RData"))
p_g<-p_fig5g
load(file.path(OBJECT_DIR,"Fig5h.RData"))
p_h<-p_fig5h
load(file.path(OBJECT_DIR,"Fig5i.RData"))
p_i<-p_fig5i

OUT_PDF <- file.path(OUT_DIR,"Fig5_NG.pdf")
OUT_PNG <- file.path(OUT_DIR,"Fig5_NG.png")
OUT_TIFF <- file.path(OUT_DIR,"Fig5_NG.tiff")

pa <- add_panel_label(p_a, "a")
pb <- add_panel_label(p_b, "b")
pc <- add_panel_label(p_c, "c")
pd <- add_panel_label(p_d, "d")
pe <- add_panel_label(p_e, "e")
pf <- add_panel_label(p_f, "f")
pg <- add_panel_label(p_g, "g")
ph <- add_panel_label(p_h, "h")
pi <- add_panel_label(p_i, "i")

row1 <- plot_grid(
  pa,
  NULL,
  pb,
  NULL,
  pc,
  NULL,
  p_abc_legends,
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
  nrow = 1,
  rel_widths = c(
    1.20,
    0.055,
    0.78,
    0.055,
    0.97
  ),
  align = "h"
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
  align = "h",
  axis = "tb"
)

Fig5_core <- plot_grid(
  row1,
  NULL,
  row2,
  NULL,
  row3,
  ncol = 1,
  rel_heights = c(
    0.88,
    0.045,
    0.90,
    0.045,
    0.82
  )
)

Fig5 <- ggdraw() +
  draw_plot(
    Fig5_core,
    x = 0.018,
    y = 0.018,
    width = 0.964,
    height = 0.964
  )

FIG_WIDTH_CM  <- 18.3
FIG_HEIGHT_CM <- 15.2

source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
ng_save(
  filename = OUT_PDF,
  plot = Fig5,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  device = cairo_pdf,
  bg = "white"
)

ng_save(
  filename = OUT_PNG,
  plot = Fig5,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_png,
  bg = "white"
)

ng_save(
  filename = OUT_TIFF,
  plot = Fig5,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw",
  bg = "white"
)

save(Fig5, file=file.path(OBJECT_DIR,"Fig5_assembled.RData"))
