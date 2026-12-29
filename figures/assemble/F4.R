ROOT <- "."
FIGURE_PANEL_DIR <- file.path(ROOT, "figures/panels/main")
OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
OUT_DIR <- file.path(ROOT, "fig", "mainfig")

source("figures/common/Fig4_common.R")

if (getOption("figures.panels", TRUE)) {
  source(file.path(FIGURE_PANEL_DIR, "F4a.R"))
  source(file.path(FIGURE_PANEL_DIR, "F4b.R"))
  source(file.path(FIGURE_PANEL_DIR, "F4c.R"))
  source(file.path(FIGURE_PANEL_DIR, "F4d.R"))
  source(file.path(FIGURE_PANEL_DIR, "F4e.R"))
  source(file.path(FIGURE_PANEL_DIR, "F4f.R"))
  source(file.path(FIGURE_PANEL_DIR, "F4g.R"))
  source(file.path(FIGURE_PANEL_DIR, "F4h.R"))
  source(file.path(FIGURE_PANEL_DIR, "F4i.R"))
  source(file.path(FIGURE_PANEL_DIR, "F4j.R"))
}

load(file.path(OBJECT_DIR,"Fig4a.RData"))
p_a<-p_fig4a
load(file.path(OBJECT_DIR,"Fig4b.RData"))
p_b<-p_fig4b

load(file.path(OBJECT_DIR,"Fig4c.RData"))
p_c<-p_fig4c

load(file.path(OBJECT_DIR,"Fig4d.RData"))
p_d<-p_fig4d
load(file.path(OBJECT_DIR,"Fig4e.RData"))
p_e<-p_fig4e
load(file.path(OBJECT_DIR,"Fig4f.RData"))
p_f<-p_fig4f
load(file.path(OBJECT_DIR,"Fig4g.RData"))
p_g<-p_fig4g
load(file.path(OBJECT_DIR,"Fig4h.RData"))
p_h<-p_fig4h

load(file.path(OBJECT_DIR,"Fig4i.RData"))
p_i<-p_fig4i

load(file.path(OBJECT_DIR,"Fig4j.RData"))
p_j<-p_fig4j
p_c_tissue_legend<-p_fig4c_tissue_legend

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
pc <- add_panel_label(p_c, "d")
pd <- add_panel_label(p_d, "c")
pe <- add_panel_label(p_e, "e")
pf <- add_panel_label(p_f, "h")
pg <- add_panel_label(p_g, "g")
ph <- add_panel_label(
  ggdraw() + draw_plot(p_h, x = 0.035, width = 0.965), "f"
)
pi <- add_panel_label(p_i, "i")
pj <- add_panel_label(p_j, "j")

ROW1_A <- 0.36
ROW1_B <- 0.64

ROW1_GAP <- 0.025

row1 <- plot_grid(
  pa,
  NULL,
  pb,
  nrow = 1,
  rel_widths = c(
    ROW1_A,
    ROW1_GAP,
    ROW1_B
  ),
  align = "h",
  axis = "tb"
)

ROW2_D        <- 0.6
ROW2_C        <- 0.4
ROW2_C_LEGEND <- 0.09

ROW2_GAP1 <- 0.025
ROW2_GAP2 <- 0.012

pcl <- plot_grid(
  pc,
  NULL,
  p_c_tissue_legend,
  nrow = 1,
  rel_widths = c(
    ROW2_C,
    ROW2_GAP2,
    ROW2_C_LEGEND

  ),
  align = "h",
  axis = "tb"
)

row2 <- plot_grid(
  pd,
  NULL,
  pcl,

  nrow = 1,
  rel_widths = c(
    ROW2_D,
    ROW2_GAP1,
    ROW2_C

  ),
  align = "h",
  axis = "tb"
)

COL2_GAP <- 0.04

col2_fgh <- plot_grid(
  ph,
  NULL,
  pg,
  NULL,
  pf,
  ncol = 1,
  rel_heights = c(
    1,
    COL2_GAP,
    1,
    COL2_GAP,
    1.35
  ),
  align = "hv",
  axis = "tblr"
)

COL3_GAP <- 0.04

col3_ij <- plot_grid(
  pi,
  NULL,
  pj,
  ncol = 1,
  rel_heights = c(
    1,
    COL3_GAP,
    1
  ),
  align = "hv",
  axis = "tblr"
)

ROW3_GAP1 <- 0.005
ROW3_GAP2 <- 0.005

ROW3_E   <- 0.4
ROW3_FGH <- 0.25
ROW3_IJ  <- 0.4

row3 <- plot_grid(
  pe,
  NULL,
  col2_fgh,
  NULL,
  col3_ij,
  nrow = 1,
  rel_widths = c(
    ROW3_E,
    ROW3_GAP1,
    ROW3_FGH,
    ROW3_GAP2,
    ROW3_IJ
  ),
  align = "none"
)

ROW1_H <- 0.63
ROW2_H <- 0.62
ROW3_H <- 1.50

zoom_x_name <- rlang::as_name(p_d$mapping$x)
zoom_x_limits <- p_d$scales$get_scales("x")$limits
zoom_lead_row <- which(p_d$data$SNP_label == "chr14_5757852")[1]
if (is.na(zoom_lead_row) || !is.numeric(zoom_x_limits) || length(zoom_x_limits) != 2L) {
  stop("Cannot locate chr14_5757852 on the Fig4c Manhattan x scale.")
}
zoom_bp <- attr(p_e, "zoom_bp")
if (length(zoom_bp) != 2L || any(!is.finite(zoom_bp)))
  stop("Regenerate Fig4e.RData to provide the full locus interval.")
zoom_chr_rows <- which(as.character(p_d$data$chr_plot) == "14")
if (length(zoom_chr_rows) < 2L) stop("Insufficient chr14 points for zoom calibration.")
zoom_anchor_rows <- zoom_chr_rows[c(1L, length(zoom_chr_rows))]
zoom_anchor_bp <- p_d$data$ps[zoom_anchor_rows]
zoom_anchor_x <- p_d$data[[zoom_x_name]][zoom_anchor_rows]
if (any(!is.finite(c(zoom_anchor_bp, zoom_anchor_x))) || diff(zoom_anchor_bp) <= 0) {
  stop("Invalid chr14 bp-to-plot calibration points.")
}
zoom_plot_x <- zoom_anchor_x[1] +
  (zoom_bp - zoom_anchor_bp[1]) * diff(zoom_anchor_x) / diff(zoom_anchor_bp)
zoom_axis_pad <- diff(zoom_x_limits) * 0.01 + 0.01
zoom_display_limits <- zoom_x_limits + c(-zoom_axis_pad, zoom_axis_pad)
zoom_top <- (zoom_plot_x - zoom_display_limits[1]) / diff(zoom_display_limits)
rm(zoom_chr_rows)
zoom_c_width <- ROW2_D / (ROW2_D + ROW2_GAP1 + ROW2_C)
zoom_e_width <- ROW3_E / (ROW3_E + ROW3_GAP1 + ROW3_FGH + ROW3_GAP2 + ROW3_IJ)
zoom_top <- zoom_c_width * (0.09 + 0.90 * zoom_top)
zoom_top <- mean(zoom_top) + c(-1,1)*max(diff(zoom_top)/2, 0.002)
if (any(!is.finite(zoom_top)) || any(zoom_top < 0 | zoom_top > 1)) {
  stop("Invalid Fig4 zoom coordinates; the connector must lie inside the figure.")
}
ZOOM_H <- 0.10

Fig4_body <- cowplot::plot_grid(
  row1,
  row2,
  NULL,
  row3,
  ncol = 1,
  rel_heights = c(
    ROW1_H,
    ROW2_H,
    ZOOM_H,
    ROW3_H
  )
)

zoom_total_h <- ROW1_H + ROW2_H + ZOOM_H + ROW3_H
zoom_gutters <- attr(p_e,"zoom_gutters")
if (is.null(zoom_gutters)) stop("Regenerate Fig4e.RData for exact connector alignment.")
zoom_bottom_left <- grid::unit(zoom_e_width*zoom_gutters$ylabel_fraction,"npc") +
  zoom_gutters$left
zoom_bottom_right <- grid::unit(zoom_e_width,"npc") - zoom_gutters$right
zoom_connector <- grid::polygonGrob(
  x=grid::unit.c(grid::unit(zoom_top,"npc"),zoom_bottom_right,zoom_bottom_left),
  y=grid::unit(c(rep((ROW3_H+ZOOM_H)/zoom_total_h,2),
                 rep(ROW3_H/zoom_total_h,2)),"npc"),
  gp=grid::gpar(fill=scales::alpha("#82708F",0.22),col="#665575",lwd=0.8))
Fig4 <- cowplot::ggdraw(Fig4_body) + cowplot::draw_grob(
  zoom_connector,x=0,y=0,width=1,height=1)

FIG_WIDTH_CM  <- 18.3
FIG_HEIGHT_CM <- 19.5

source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
ng_save(
  filename = file.path(
    OUT_DIR,
    "Fig4_NG.pdf"
  ),
  plot = Fig4,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  device = cairo_pdf,
  bg = "white"
)

ng_save(
  filename = file.path(
    OUT_DIR,
    "Fig4_NG.png"
  ),
  plot = Fig4,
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
    "Fig4_NG.tiff"
  ),
  plot = Fig4,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw",
  bg = "white"
)
