ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig5_common.R"))

D_FILE <- "data/figures/clustering/rand_index.txt"

data_d <- read.table(
  D_FILE,
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)

mat_d <- as.matrix(data_d)

method_order_d <- c("Expression", "PSI", "PDUI", "Cis-eQTL", "Cis-sQTL",
                    "Cis-3'aQTL", "Trans-eQTL", "Trans-sQTL", "Trans-3'aQTL")
stopifnot(setequal(method_order_d, rownames(mat_d)),
          setequal(method_order_d, colnames(mat_d)))
mycol_d <- colorRampPalette(c("#FD9F45", "#E62D1E"))(100)
build_d_heatmap <- function(clustered = FALSE) {
  mat_plot <- mat_d[method_order_d, method_order_d]
  tree <- if (clustered) hclust(dist(t(mat_plot))) else FALSE
  ord <- if (clustered) tree$order else seq_len(nrow(mat_plot))
  mask <- matrix(FALSE, nrow(mat_plot), ncol(mat_plot))
  mask[ord, ord] <- lower.tri(mat_plot)
  mat_plot[mask] <- NA
  res <- pheatmap(
    mat_plot, cluster_rows = tree, cluster_cols = tree,
    color = mycol_d, border_color = NA, display_numbers = FALSE,
    na_col = "white", fontsize_row = FS_AXIS_TEXT, fontsize = FS_AXIS_TEXT,
    show_colnames = FALSE, show_rownames = TRUE, legend = FALSE,
    treeheight_row = 0, treeheight_col = if (clustered) 16 else 0,
    silent = TRUE
  )
  for (ii in grep("col_tree", res$gtable$layout$name)) {
    res$gtable$grobs[[ii]]$gp <- gpar(lwd = 0.30)
  }
  ggplotify::as.ggplot(res$gtable)
}

d_legend_df <- expand.grid(
  x = seq(0.6, 1.0, length.out = 120),
  y = seq(0, 1, length.out = 6)
)

p_d_legend <- ggplot(
  d_legend_df,
  aes(x = x, y = y, fill = x)
) +
  geom_tile() +
  scale_fill_gradientn(
    colours = c("#FD9F45", "#E62D1E"),
    limits = c(0.6, 1.0)
  ) +
  scale_x_continuous(
    breaks = seq(0.6, 1.0, 0.1),
    labels = seq(0.6, 1.0, 0.1),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    expand = c(0, 0)
  ) +
  theme_classic(
    base_family = FONT_FAMILY,
    base_size = FS_AXIS_TEXT
  ) +
  theme(
    legend.position = "none",
    axis.title = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = 5,
      colour = "black"
    ),
    axis.ticks.x = element_line(
      linewidth = 0.16,
      colour = "black"
    ),
    axis.line.x = element_line(
      linewidth = 0.16,
      colour = "black"
    ),
    plot.margin = margin(0, 0, 0, 0)
  )

assemble_d <- function(p_d_heatmap) {
  ggdraw() +
  draw_plot(
    p_d_heatmap,
    x = 0.03,
    y = 0.03,
    width = 0.94,
    height = 0.94
  ) +
  draw_plot(
    p_d_legend,
    x = 0.09,
    y = 0.07,
    width = 0.34,
    height = 0.075
  )
}

p_fig5d_fixed <- assemble_d(build_d_heatmap(FALSE))
p_fig5d_clustered <- assemble_d(build_d_heatmap(TRUE))
p_fig5d <- p_fig5d_fixed
save(p_fig5d_fixed, file = file.path(OBJECT_DIR, "Fig5d_fixed.RData"))
save(p_fig5d_clustered, file = file.path(OBJECT_DIR, "Fig5d_clustered.RData"))
save(p_fig5d, p_fig5d_fixed, p_fig5d_clustered,
     file = file.path(OBJECT_DIR, "Fig5d.RData"))
