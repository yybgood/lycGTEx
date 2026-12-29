ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig1_common.R"))

I_MERGED_FILE <- "data/figures/features/genotype_concordance/merged_all_results.txt"

merged_i <- read.delim(
  I_MERGED_FILE,
  stringsAsFactors = FALSE
)

processed_i <- merged_i %>%
  separate(
    Chromosome,
    into = c("Chr", "Position"),
    sep = "_",
    remove = FALSE
  ) %>%
  mutate(
    Chr = factor(
      Chr,
      levels = paste0("chr", 1:24)
    ),
    Position = as.numeric(Position),
    StatType = recode(
      StatType,
      proportion = "Concordance",
      correlation = "Correlation"
    ),
    StatType = factor(
      StatType,
      levels = c("Concordance", "Correlation")
    )
  ) %>%
  filter(!is.na(Chr))

fill_colors_i <- c(
  "Concordance" = "#E64B35",
  "Correlation" = "#4DBBD5"
)

p_i <- processed_i %>%
  filter(Type == "snp") %>%
  ggplot(
    aes(
      x = Chr,
      y = Value,
      fill = StatType
    )
  ) +
  geom_boxplot(
    position = position_dodge(0.78),
    width = 0.62,
    outlier.shape = NA,
    linewidth = 0.30
  ) +
  geom_hline(
    yintercept = 0.9,
    linetype = "dashed",
    colour = "grey40",
    linewidth = 0.30
  ) +
  coord_cartesian(
    ylim = c(0.5, 1)
  ) +
  scale_y_continuous(
    breaks = seq(0.5, 1.0, 0.1),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_fill_manual(
    values = fill_colors_i,
    name = NULL
  ) +
  labs(
    x = "Chromosomes",
    y = "SNP genotype concordance\nand correlation"
  ) +
  theme_ng() +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      angle = 45,
      hjust = 1
    ),
    legend.margin = margin(0, 0, 0, 0),
    legend.key.height = unit(2.4, "mm"),
    legend.key.width = unit(3.5, "mm")
  )

p_fig1i <- p_i

save(
  p_fig1i,
  file = file.path(OBJECT_DIR, "Fig1i.RData")
)
