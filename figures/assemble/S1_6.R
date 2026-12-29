assemble_1 <- function(plots, features) {
  tagged <- Map(sup_panel, plots, letters[1:13])
  combined <- plot_grid(
    sup_tissue_legend(), features$legend,
    plot_grid(plotlist = tagged[1:9], ncol = 3),
    plot_grid(tagged[[10]], tagged[[11]], rel_widths = c(1, 2)),
    plot_grid(tagged[[12]], tagged[[13]], rel_widths = c(1, 2)),
    ncol = 1, rel_heights = c(.7, .7, 15, 4.8, 4.8)
  )
  sup_export(combined, 1, 26)
}

assemble_2 <- function(panels) {
  sup_export(plot_grid(plotlist=Map(sup_panel,panels,letters[1:10]),ncol=5),2,11)
}

assemble_3 <- function(panels) {
  sup_export(plot_grid(plotlist=Map(sup_panel,panels,letters[seq_along(panels)]),ncol=3),3,14)
}

assemble_rank <- function(plots, id) {
  sup_export(plot_grid(plotlist=Map(sup_panel,plots,letters[1:12]),ncol=3),id,24)
}
