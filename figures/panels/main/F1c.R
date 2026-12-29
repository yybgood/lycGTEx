ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig1_common.R"))

DIR_C <- "data/lycgtexplot/1.TPM/gene/"
C_META_FILE <- file.path(DIR_C, "t_s.info.txt")

load(file.path(DIR_C, "hclust.RData"))
phylo_tree_c <- as.phylo(hclustdata)

meta_c <- fread(C_META_FILE)
colnames(meta_c) <- c("Tissue", "SampleID")
meta_c <- meta_c[match(phylo_tree_c$tip.label, meta_c$SampleID), ]
rownames(meta_c) <- phylo_tree_c$tip.label

tissue_colors_c <- c(
  "splenic" = "#8D7451",
  "muscle" = "#7E227E",
  "liver" = "#374E5A",
  "brain" = "#45BA74",
  "intestine" = "#EA7E11",
  "kidney" = "#EF5142",
  "gill" = "#E2758C",
  "skin" = "#F29B80",
  "heart" = "#C00000",
  "malegonad" = "#F89ACD",
  "femalegonad" = "#7BC6DF",
  "olfactoryepithelium" = "#EF027E"
)
tissue_labels_c <- c(
  "splenic" = "Spleen",
  "muscle" = "Muscle",
  "liver" = "Liver",
  "brain" = "Brain",
  "intestine" = "Intestine",
  "kidney" = "Kidney",
  "gill" = "Gill",
  "skin" = "Skin",
  "heart" = "Heart",
  "malegonad" = "Male Gonad",
  "femalegonad" = "Female Gonad",
  "olfactoryepithelium" = "Olfactory Epithelium"
)
p_c_base <- ggtree(
  phylo_tree_c,
  layout = "circular",
  linewidth = 0.20,
  colour = "grey75"
) +
  xlim_tree(2.2) +
  geom_fruit(
    data = meta_c,
    geom = geom_tile,
    mapping = aes(y = SampleID, fill = Tissue, colour = Tissue),
    width = 30,
    offset = 0.05,
    height = 1.02,
    alpha = 1,
    linewidth = 0.10
  ) +
  scale_colour_manual(values = tissue_colors_c, guide = "none") +
  scale_fill_manual(
    values = tissue_colors_c,
    labels = tissue_labels_c,
    name = NULL
  ) +
  guides(
    fill = guide_legend(
      nrow = 4,
      keywidth = unit(2.8, "mm"),
      keyheight = unit(2.8, "mm"),
      byrow = TRUE
    )
  ) +
  theme_void(base_family = FONT_FAMILY)
c_legend <- cowplot::get_legend(
  p_c_base +
    theme(
      legend.position = "bottom",
      legend.direction = "horizontal",

      legend.text = element_text(
        family = FONT_FAMILY,
        size = 6
      ),

      legend.key.width = unit(2.8, "mm"),
      legend.key.height = unit(2.8, "mm"),

      legend.spacing.x = unit(0.3, "mm"),
      legend.spacing.y = unit(0.1, "mm"),

      legend.margin = margin(
        t = 0,
        r = 0,
        b = 2,
        l = 0
      )
    )
)

p_c_tree <- p_c_base +
  theme(
    legend.position = "none",
    plot.margin = margin(
      0, 0, 0, 0,
      unit = "pt"
    )
  )

p_c_tree_compact <- ggdraw() +
  draw_plot(
    p_c_tree,
    x = 0,
    y = -0.10,
    width = 1,
    height = 1.20
  )

p_c <- plot_grid(
  p_c_tree_compact,
  c_legend,
  ncol = 1,
  rel_heights = c(0.82, 0.18)
)

p_fig1c <- p_c

save(
  p_fig1c,
  file = file.path(OBJECT_DIR, "Fig1c.RData")
)
