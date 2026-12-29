ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig4_common.R"))

C_EQTL_FILE <- "data/figures/coloc/ratio_0.5.eqtl.all.txt"
C_SQTL_FILE <- "data/figures/coloc/ratio_0.5.sqtl.all.txt"
C_AQTL_FILE <- "data/figures/coloc/ratio_0.5.3utr.all.txt"

c_t_map <- c(
  "splenic" = "Spleen",
  "muscle" = "Muscle",
  "liver" = "Liver",
  "brain" = "Brain",
  "intestine" = "Intestine",
  "kidney" = "Kidney"
)

c_tissue_colors <- tissue_colors[
  c("Spleen", "Muscle", "Liver", "Brain", "Intestine", "Kidney")
]

c_eqtl <- read.table(
  C_EQTL_FILE,
  header = FALSE,
  sep = "\t",
  stringsAsFactors = FALSE
) %>%
  select(Tissue_raw = V9) %>%
  mutate(QTL_Type = "Cis-eQTL")

c_sqtl <- read.table(
  C_SQTL_FILE,
  header = FALSE,
  sep = "\t",
  stringsAsFactors = FALSE
) %>%
  select(Tissue_raw = V9) %>%
  mutate(QTL_Type = "Cis-sQTL")

c_aqtl <- read.table(
  C_AQTL_FILE,
  header = FALSE,
  sep = "\t",
  stringsAsFactors = FALSE
) %>%
  select(Tissue_raw = V9) %>%
  mutate(QTL_Type = "Cis-3'aQTL")

c_all_qtl <- bind_rows(
  c_eqtl,
  c_sqtl,
  c_aqtl
) %>%
  mutate(
    Tissue = ifelse(
      Tissue_raw %in% names(c_t_map),
      c_t_map[Tissue_raw],
      Tissue_raw
    )
  )

c_plot_data <- c_all_qtl %>%
  group_by(Tissue, QTL_Type) %>%
  summarise(
    Gene_Count = n(),
    .groups = "drop"
  )

c_plot_data$Tissue <- factor(
  c_plot_data$Tissue,
  levels = names(c_tissue_colors)
)

c_dot_labels <- setNames(
  rep("●", length(c_tissue_colors)),
  names(c_tissue_colors)
)

p_c_main <- ggplot(
  c_plot_data,
  aes(
    x = Tissue,
    y = Gene_Count,
    fill = QTL_Type
  )
) +
  geom_col(
    position = "fill",
    width = 0.62
  ) +
  scale_y_continuous(
    labels = percent_format(accuracy = 25),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_x_discrete(
    labels = c_dot_labels
  ) +
  scale_fill_manual(
    values = c(
      "Cis-eQTL" = "#85C1E9",
      "Cis-sQTL" = "#98FB98",
      "Cis-3'aQTL" = "#DDA0DD"
    ),
    breaks = c(
      "Cis-eQTL",
      "Cis-sQTL",
      "Cis-3'aQTL"
    ),
    name = NULL
  ) +
  labs(
    x = NULL,
    y = "Percentage of\ncolocalized eGenes"
  ) +
  theme_ng() +
  theme(
    axis.text.x = element_text(
      size = 10,
      colour = unname(c_tissue_colors),
      margin = margin(t = 1)
    ),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.key.height = unit(2.0, "mm"),
    legend.key.width = unit(2.8, "mm"),
    legend.spacing.x = unit(0.7, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(2, 0, 2, 2, unit = "pt")
  ) +
  guides(
    fill = guide_legend(
      nrow = 1,
      byrow = TRUE
    )
  )

c_tissue_legend_data <- data.frame(
  Tissue = factor(
    names(c_tissue_colors),
    levels = names(c_tissue_colors)
  ),
  y = rev(seq_len(length(c_tissue_colors)))
)

c_tissue_legend_data$y <- rev(
  seq(1, 3.5, length.out = nrow(c_tissue_legend_data))
)

p_c_tissue_legend_source <- ggplot(c_tissue_legend_data, aes(x=1, y=1, colour=Tissue)) +
  geom_point(shape=15, size=2.4) +
  scale_colour_manual(values=c_tissue_colors, breaks=names(c_tissue_colors), drop=FALSE) +
  guides(colour=guide_legend(title=NULL, ncol=1,
    override.aes=list(shape=15, size=2.4))) +
  theme_void(base_family=FONT_FAMILY) +
  theme(legend.position="right", legend.text=element_text(size=FS_LEGEND),
    legend.key.width=unit(2.8,"mm"), legend.key.height=unit(2.8,"mm"),
    legend.key.spacing.y=unit(0,"mm"), legend.spacing.y=unit(0,"mm"),
    legend.margin=margin(0,0,0,0))
p_c_tissue_legend <- cowplot::get_legend(p_c_tissue_legend_source)

p_c <- p_c_main

p_fig4c <- p_c
p_fig4c_tissue_legend <- p_c_tissue_legend

save(
  p_fig4c,
  p_fig4c_tissue_legend,
  file = file.path(OBJECT_DIR, "Fig4c.RData")
)
