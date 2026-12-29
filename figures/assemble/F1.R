ROOT <- "."
FIGURE_PANEL_DIR <- file.path(ROOT, "figures/panels/main")
OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
OUT_DIR <- file.path(ROOT, "fig", "mainfig")

source("figures/common/Fig1_common.R")

if (getOption("figures.panels", TRUE)) {
  source(file.path(FIGURE_PANEL_DIR, "F1a.R"))
  source(file.path(FIGURE_PANEL_DIR, "F1b.R"))
  source(file.path(FIGURE_PANEL_DIR, "F1c.R"))
  source(file.path(FIGURE_PANEL_DIR, "F1d.R"))
  source(file.path(FIGURE_PANEL_DIR, "F1e.R"))
  source(file.path(FIGURE_PANEL_DIR, "F1f.R"))
  source(file.path(FIGURE_PANEL_DIR, "F1g.R"))
  source(file.path(FIGURE_PANEL_DIR, "F1h.R"))
  source(file.path(FIGURE_PANEL_DIR, "F1i.R"))
}

load(file.path(OBJECT_DIR, "Fig1a.RData"))
p_a <- p_fig1a
load(file.path(OBJECT_DIR, "Fig1b.RData"))
p_b <- p_fig1b
load(file.path(OBJECT_DIR, "Fig1c.RData"))
p_c <- p_fig1c
load(file.path(OBJECT_DIR, "Fig1d.RData"))
p_d <- p_fig1d
load(file.path(OBJECT_DIR, "Fig1e.RData"))
p_e <- p_fig1e
load(file.path(OBJECT_DIR, "Fig1f.RData"))
p_f <- p_fig1f
load(file.path(OBJECT_DIR, "Fig1g.RData"))
p_g <- p_fig1g
load(file.path(OBJECT_DIR, "Fig1h.RData"))
p_h <- p_fig1h
load(file.path(OBJECT_DIR, "Fig1i.RData"))
p_i <- p_fig1i

add_panel_label <- function(plot, label,
                            x = 0.005, y = 0.995,
                            hjust = 0, vjust = 1) {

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

top_row <- plot_grid(
  pa, pb,
  nrow = 1,
  rel_widths = c(2.0, 1.0),
  align = "h",
  axis = "tb"
)

de_row <- plot_grid(
  pd,
  pe,
  nrow = 1,
  rel_widths = c(
    1.15,
    0.85
  ),
  align = "hv"
)

fg_row <- plot_grid(
  pf, pg,
  nrow = 1,
  rel_widths = c(1, 1),
  align = "hv"
)

defg_block <- plot_grid(
  de_row,
  NULL,
  fg_row,
  ncol = 1,
  rel_heights = c(
    1,
    0.06,
    1
  )
)

right_lower <- plot_grid(
  defg_block,
  pi,
  ncol = 1,
  rel_heights = c(
    2.0,
    1.1
  )
)

left_lower <- plot_grid(
  pc,
  NULL,
  ph,
  ncol = 1,
  rel_heights = c(
    1.72,
    0.05,
    0.90
  )
)

lower_block <- plot_grid(
  left_lower,
  right_lower,
  nrow = 1,
  rel_widths = c(0.75, 1.25)
)

Fig1 <- plot_grid(
  top_row,
  lower_block,
  ncol = 1,
  rel_heights = c(0.58, 1.42)
)

FIG_WIDTH_CM  <- 18.3

FIG_HEIGHT_CM <- 19.5

source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
ng_save(
  filename = file.path(OUT_DIR, "Fig1_NG.pdf"),
  plot = Fig1,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  device = cairo_pdf,
  bg = "white"
)

ng_save(
  filename = file.path(OUT_DIR, "Fig1_NG.png"),
  plot = Fig1,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_png,
  bg = "white"
)

ng_save(
  filename = file.path(OUT_DIR, "Fig1_NG.tiff"),
  plot = Fig1,
  width = FIG_WIDTH_CM,
  height = FIG_HEIGHT_CM,
  units = "cm",
  dpi = 600,
  device = ragg::agg_tiff,
  compression = "lzw",
  bg = "white"
)
