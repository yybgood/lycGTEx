FIGURE_PANEL_DIR <- "figures/panels/main"
source("figures/common/Fig6_common.R",
       local = TRUE, encoding = "UTF-8")
source("figures/common/Fig6def_bars_common.R", local = TRUE, encoding = "UTF-8")
suppressPackageStartupMessages(library(cowplot))

RUN_GENERATORS <- getOption("figures.panels", TRUE)
panel_scripts <- c("F6a.R","F6bcfg.R",
"F6de.R","F6hi.R","F6j.R",
"F6k.R","F6l.R","F6m.R")
if(RUN_GENERATORS) for (file in panel_scripts){
 message(file)
 source(file.path(FIGURE_PANEL_DIR,file),local=new.env(parent=environment()),encoding="UTF-8")
}
panel <- function(tag){
 e <- new.env()
 load(file.path(OBJECT_DIR,paste0("Fig6",tag,".RData")),envir=e)
 p <- e[[paste0("p_fig6",tag)]]
 stopifnot(!is.null(p))
 ggdraw(p)+draw_plot_label(tag,x=.002,y=.998,size=10,fontface="bold")
}
left <- plot_grid(panel("a"),panel("d"),panel("e"),ncol=1,rel_heights=c(108,37,37))
right <- plot_grid(panel("b"),panel("c"),panel("f"),panel("g"),plot_grid(panel("h"),panel("i"),nrow=1),ncol=1,rel_heights=c(36,36,36,36,38))
top <- plot_grid(left,right,nrow=1,rel_widths=c(84,99))
bars <- plot_grid(plotlist=lapply(letters[10:13],panel),nrow=1)
key <- ggdraw()+draw_label("■  Liver",x=.45,colour=tissue_colors[1],size=7)+draw_label("■  Muscle",x=.55,colour=tissue_colors[2],size=7)
Fig6 <- plot_grid(top,key,bars,ncol=1,rel_heights=c(182,5,51))
fig_width_mm <- 183
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
save(Fig6, file = file.path(OBJECT_DIR, "Fig6_assembled.RData"))

fig_height_mm <- 238
source(file.path(ROOT, "figures/common/labels.R"), encoding = "UTF-8")
ng_save(file.path(OUT_DIR, "Fig6_NG.pdf"), Fig6, device = grDevices::cairo_pdf,
       width = fig_width_mm, height = fig_height_mm, units = "mm", bg = "white")
ng_save(file.path(OUT_DIR, "Fig6_NG.png"), Fig6, device = ragg::agg_png,
       width = fig_width_mm, height = fig_height_mm, units = "mm", dpi = 600, bg = "white")
ng_save(file.path(OUT_DIR, "Fig6_NG.tiff"), Fig6, device = ragg::agg_tiff, compression = "lzw",
       width = fig_width_mm, height = fig_height_mm, units = "mm", dpi = 600, bg = "white")
ng_save(file.path(OUT_DIR, "Fig6_NG.svg"), Fig6, device = svglite::svglite,
       width = fig_width_mm, height = fig_height_mm, units = "mm", bg = "white")
