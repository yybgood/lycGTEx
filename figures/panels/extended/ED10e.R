library(ggplot2)
library(scales)
library(grid)
library(cowplot)

ROOT <- "."

INPUT_FILE <- "data/figures/locus_examples/chr5_30871347.pheno"

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
dir.create(OBJECT_DIR,recursive=TRUE,showWarnings=FALSE)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")
FS_AXIS_TITLE <- 7
FS_AXIS_TEXT <- 6
FS_LEGEND <- 6
LINE_AXIS <- 0.35

df <- read.table(INPUT_FILE,header=FALSE)
colnames(df) <- c("Sample","Genotype","Phenotype")

df$Genotype <- factor(
  df$Genotype,
  levels=c("C/C","C/T","T/T")
)

df$Phenotype <- factor(
  df$Phenotype,
  levels=c(1,2),
  labels=c("Healthy","Disease")
)

fill_colors <- c(
  "Healthy"="#3498db",
  "Disease"="#e74c3c"
)

p_with_legend <- ggplot(
  df,
  aes(
    x = Genotype,
    fill = Phenotype
  )
) +
  geom_bar(
    position = "fill",
    colour = "black",
    linewidth = 0.25,
    width = 0.55
  ) +
  scale_fill_manual(
    values = fill_colors,
    name = NULL
  ) +
  scale_y_continuous(
    labels = percent_format(accuracy = 25),
    breaks = c(0, 0.5, 1),
    limits = c(0, 1),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = "Genotypes",
    y = "Phenotype proportion"
  ) +
  theme_classic(
    base_family = FONT_FAMILY,
    base_size = FS_AXIS_TEXT
  ) +
  theme(
    axis.title = element_text(
      size = FS_AXIS_TITLE,
      colour = "black"
    ),
    axis.text = element_text(
      size = FS_AXIS_TEXT,
      colour = "black"
    ),
    axis.line = element_line(
      linewidth = LINE_AXIS,
      colour = "black"
    ),
    axis.ticks = element_line(
      linewidth = LINE_AXIS,
      colour = "black"
    ),

    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.title = element_blank(),

    legend.text = element_text(
      family = FONT_FAMILY,
      size = 5.2,
      colour = "black"
    ),

    legend.background = element_blank(),
    legend.key = element_blank(),

    legend.key.width = unit(
      5.0,
      "mm"
    ),

    legend.key.height = unit(
      2.0,
      "mm"
    ),

    legend.spacing.x = unit(
      1.2,
      "mm"
    ),

    legend.margin = margin(
      0, 0, 0, 0
    ),

    legend.box.margin = margin(
      0, 0, 0, 0
    ),

    plot.margin = margin(
      1, 2, 2, 2,
      unit = "pt"
    )
  ) +
  guides(
    fill = guide_legend(
      keywidth = unit(
        5.0,
        "mm"
      ),
      keyheight = unit(
        2.0,
        "mm"
      )
    )
  )

leg <- cowplot::get_legend(p_with_legend)

p_main <- p_with_legend +
  theme(legend.position="none")

p_extfig10e <- plot_grid(
  leg,
  p_main,
  ncol = 1,
  rel_heights = c(
    0.08,
    0.92
  )
)

save(
  p_extfig10e,
  file=file.path(OBJECT_DIR,"ExtendedDataFig10e.RData")
)
