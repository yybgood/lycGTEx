ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig4_common.R"))

H_FILE <- "data/figures/locus_examples/WSD.pheno.new.txt"

h_df <- read.table(
  H_FILE,
  header = FALSE
)

colnames(h_df) <- c(
  "Sample",
  "Genotype",
  "Phenotype"
)

h_df$Genotype <- as.character(h_df$Genotype)
h_df$Genotype[h_df$Genotype == "C/T"] <- "T/C"

h_df$Genotype <- factor(
  h_df$Genotype,
  levels = c("C/C", "T/C", "T/T")
)

h_df$Phenotype <- factor(
  h_df$Phenotype,
  levels = c(0, 1),
  labels = c("Healthy", "Disease")
)

h_tab <- table(
  h_df$Genotype,
  h_df$Phenotype
)

h_chisq <- chisq.test(h_tab)
h_pvalue <- h_chisq$p.value

h_p_label <- paste0(
  "Chi-sq. P=",
  formatC(
    h_pvalue,
    format = "e",
    digits = 2
  )
)

h_fill_colors <- c(
  "Healthy" = "#3498db",
  "Disease" = "#e74c3c"
)

p_h_with_legend <- ggplot(
  h_df,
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
    values = h_fill_colors,
    name = NULL
  ) +
  scale_y_continuous(
    labels = percent_format(accuracy = 25),
    breaks = c(0, 0.5, 1),
    limits = c(0, 1),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = "Genotype",
    y = "Percentage of individuals"
  ) +
  theme_ng() +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.margin = margin(0, 0, 0, 0),
    legend.key.height = unit(1.8, "mm"),
    legend.key.width = unit(2.6, "mm"),
    legend.spacing.x = unit(0.5, "mm"),
    legend.background = element_blank(),
    axis.text.x = element_text(size = 5.5),
    plot.margin = margin(1, 2, 2, 2, unit = "pt")
  ) +
  guides(
    fill = guide_legend(
      nrow = 1,
      byrow = TRUE
    )
  )

h_legend <- cowplot::get_legend(p_h_with_legend)

p_h_main <- p_h_with_legend +
  theme(
    legend.position = "none"
  )

h_p_text <- ggdraw() +
  draw_label(
    h_p_label,
    x = 0.5,
    y = 0.5,
    hjust = 0.5,
    vjust = 0.5,
    fontfamily = FONT_FAMILY,
    size = 5
  )

p_h <- plot_grid(
  h_legend,
  h_p_text,
  p_h_main,
  ncol = 1,
  rel_heights = c(0.11, 0.08, 0.81)
)

p_fig4h <- p_h

save(
  p_fig4h,
  file = file.path(OBJECT_DIR, "Fig4h.RData")
)
