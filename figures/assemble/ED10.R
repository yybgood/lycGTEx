options(scipen = 999)

library(ggplot2)
library(cowplot)
library(grid)
library(ragg)
library(magick)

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
  source(file.path(FIGURE_PANEL_DIR, "ED10a.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED10b.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED10c.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED10d.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED10e.R"))
  source(file.path(FIGURE_PANEL_DIR, "ED10f.R"))
}

load(file.path(OBJECT_DIR, "ExtendedDataFig10a.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig10b.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig10c.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig10d.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig10e.RData"))
load(file.path(OBJECT_DIR, "ExtendedDataFig10f.RData"))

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

pa <- add_panel_label(p_extfig10a, "a")
pb <- add_panel_label(p_extfig10e, "b")

pc <- add_panel_label(p_extfig10c, "c")
pd <- add_panel_label(p_extfig10d, "d")
pe <- add_panel_label(p_extfig10b, "e")
pf <- add_panel_label(p_extfig10f, "f")

row1 <- plot_grid(
  pa,
  NULL,
  pb,
  nrow = 1,
  rel_widths = c(
    1.45,   # a wider
    0.07,   # gap
    0.85    # b narrower
  ),
  align = "hv",
  axis = "tblr"
)

de_row <- plot_grid(
  pd,
  NULL,
  pe,
  nrow = 1,
  rel_widths = c(
    1.00,
    0.055,
    1.00
  ),
  align = "hv",
  axis = "tblr"
)

right_lower <- plot_grid(
  de_row,
  NULL,
  pf,
  ncol = 1,
  rel_heights = c(
    1.00,
    0.055,
    1.00
  ),
  align = "v"
)

row2 <- plot_grid(
  pc,
  NULL,
  right_lower,
  nrow = 1,
  rel_widths = c(
    1.00,
    0.07,
    2.00
  ),
  align = "none"
)

a_x_name <- rlang::as_name(p_extfig10a$mapping$x)
a_x_limits <- p_extfig10a$scales$get_scales("x")$limits
a_chr5 <- as.character(p_extfig10a$data$chr_plot) == "5"
a_chr5_x <- range(p_extfig10a$data[[a_x_name]][a_chr5], na.rm = TRUE)
zoom_center <- mean((a_chr5_x - a_x_limits[1]) / diff(a_x_limits))
zoom_center <- (1.45 / (1.45 + 0.07 + 0.85)) * (0.09 + 0.90 * zoom_center)
zoom_gutters <- attr(p_extfig10c,"zoom_gutters")
if (is.null(zoom_gutters)) stop("Regenerate ExtendedDataFig10c.RData for connector alignment.")
zoom_c_width <- 1/(1+0.07+2)
zoom_bottom_left <- grid::unit(zoom_c_width*zoom_gutters$ylabel_fraction,"npc") +
  zoom_gutters$left
zoom_bottom_right <- grid::unit(zoom_c_width,"npc") - zoom_gutters$right
zoom_total_h <- 0.6+0.07+1.25
zoom_connector <- grid::polygonGrob(
  x=grid::unit.c(grid::unit(c(zoom_center-0.007,zoom_center+0.007),"npc"),
                 zoom_bottom_right,zoom_bottom_left),
  y=grid::unit(c(rep((1.25+0.07)/zoom_total_h,2),rep(1.25/zoom_total_h,2)),"npc"),
  gp=grid::gpar(fill=scales::alpha("#C44945",0.10),col="#C44945",lwd=0.6))
ExtendedDataFig10_body <- plot_grid(
  row1,NULL,row2,ncol=1,rel_heights=c(0.6,0.07,1.25),align="none")
ExtendedDataFig10 <- ggdraw(ExtendedDataFig10_body) +
  draw_grob(zoom_connector,x=0,y=0,width=1,height=1)

FIG_WIDTH_CM  <- 18.3
FIG_HEIGHT_CM <- 17.5

source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig10_NG.pdf"
  ),
  plot = ExtendedDataFig10,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  device = cairo_pdf,
  bg = "white"
)

ng_save(
  filename = file.path(
    OUT_DIR,
    "ExtendedDataFig10_NG.png"
  ),
  plot = ExtendedDataFig10,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_png,
  bg = "white"
)
