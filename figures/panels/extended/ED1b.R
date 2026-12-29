library(ggplot2)
library(ggtree)
library(ggtreeExtra)
library(ape)
library(data.table)
library(cowplot)
library(grid)
library(ragg)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")

tissue_colors_ext1 <- c(
  "splenic"   = "#8D7451",
  "muscle"    = "#7E227E",
  "liver"     = "#374E5A",
  "brain"     = "#45BA74",
  "intestine" = "#EA7E11",
  "kidney"    = "#EF5142",
  "gill"      = "#E2758C",
  "skin"      = "#F29B80"
)

tissue_labels_ext1 <- c(
  "splenic"   = "Spleen",
  "muscle"    = "Muscle",
  "liver"     = "Liver",
  "brain"     = "Brain",
  "intestine" = "Intestine",
  "kidney"    = "Kidney",
  "gill"      = "Gill",
  "skin"      = "Skin"
)

tissue_order_ext1 <- c(
  "splenic",
  "muscle",
  "liver",
  "brain",
  "intestine",
  "kidney",
  "gill",
  "skin"
)

OBJECT_DIR <- "fig/figure_objects"
dir.create(OBJECT_DIR, recursive = TRUE, showWarnings = FALSE)

DIR_3A <- "data/lycgtexplot/1.TPM/3a/"

load(file.path(DIR_3A, "hclust.RData"))
phylo_tree_3a <- as.phylo(hclustdata)

meta_3a <- fread(file.path(DIR_3A, "t_s.info.txt"))
colnames(meta_3a) <- c("Tissue", "SampleID")
meta_3a <- meta_3a[match(phylo_tree_3a$tip.label, meta_3a$SampleID), ]
rownames(meta_3a) <- phylo_tree_3a$tip.label

meta_3a$Tissue <- factor(
  meta_3a$Tissue,
  levels = tissue_order_ext1
)

p_extfig1b_base <- ggtree(
  phylo_tree_3a,
  layout = "circular",
  linewidth = 0.20,
  colour = "grey75"
) +
  xlim_tree(2.2) +
  geom_fruit(
    data = meta_3a,
    geom = geom_tile,
    mapping = aes(y = SampleID, fill = Tissue, colour = Tissue),
    width = 30,
    offset = 0.05,
    height = 1.02,
    alpha = 1,
    linewidth = 0.10
  ) +
  scale_colour_manual(values = tissue_colors_ext1, guide = "none") +
  scale_fill_manual(
    values = tissue_colors_ext1,
    breaks = tissue_order_ext1,
    labels = tissue_labels_ext1[tissue_order_ext1],
    name = NULL,
    drop = FALSE
  ) +
  theme_void(base_family = FONT_FAMILY)

p_extfig1b_tree <- p_extfig1b_base +
  theme(
    legend.position = "none",
    plot.title = element_blank(),
    plot.margin = margin(0, 0, 0, 0, unit = "pt")
  )

p_extfig1b <- ggdraw() +
  draw_plot(
    p_extfig1b_tree,
    x = 0,
    y = -0.10,
    width = 1,
    height = 1.20
  )

save(
  p_extfig1b,
  file = file.path(OBJECT_DIR, "ExtendedDataFig1b.RData")
)
