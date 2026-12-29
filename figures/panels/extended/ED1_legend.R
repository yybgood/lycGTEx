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

legend_df <- data.frame(
  Tissue = factor(
    tissue_order_ext1,
    levels = tissue_order_ext1
  ),
  x = 1,
  y = rev(seq_along(tissue_order_ext1))
)

p_extfig1_legend_source <- ggplot(
  legend_df,
  aes(x = x, y = y, fill = Tissue)
) +
  geom_point(
    shape = 22,
    size = 2.8,
    colour = NA
  ) +
  scale_fill_manual(
    values = tissue_colors_ext1,
    breaks = tissue_order_ext1,
    labels = tissue_labels_ext1[tissue_order_ext1],
    name = NULL,
    drop = FALSE
  ) +
  guides(
    fill = guide_legend(
      ncol = 1,
      byrow = TRUE,
      keywidth = unit(2.8, "mm"),
      keyheight = unit(2.8, "mm"),
      override.aes = list(
        shape = 22,
        size = 2.8,
        colour = NA
      )
    )
  ) +
  theme_void(base_family = FONT_FAMILY) +
  theme(
    legend.position = "right",
    legend.direction = "vertical",
    legend.justification = "left",

    legend.text = element_text(
      family = FONT_FAMILY,
      size = 6,
      colour = "black"
    ),

    legend.key.width = unit(2.8, "mm"),
    legend.key.height = unit(2.8, "mm"),

    legend.spacing.x = unit(0.3, "mm"),
    legend.spacing.y = unit(0, "mm"),
    legend.key.spacing.y = unit(0, "mm"),

    legend.margin = margin(
      t = 0,
      r = 0,
      b = 0,
      l = 0,
      unit = "pt"
    )
  )

p_extfig1_tissue_legend <- cowplot::get_legend(
  p_extfig1_legend_source
)

save(
  p_extfig1_tissue_legend,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig1_tissue_legend.RData"
  )
)
