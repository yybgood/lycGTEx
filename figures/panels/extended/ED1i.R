options(scipen = 999)

library(ggplot2)
library(dplyr)
library(tidyr)
library(data.table)
library(scales)
library(grid)
library(gridExtra)
library(cowplot)
library(Rmpfr)
library(ragg)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_LEGEND     <- 6
FS_ANNOT      <- 6
FS_PANEL      <- 9

LINE_AXIS <- 0.35
LINE_DATA <- 0.45

tissue_colors <- c(
  "Spleen"                = "#8D7451",
  "Muscle"                = "#7E227E",
  "Liver"                 = "#374E5A",
  "Brain"                 = "#45BA74",
  "Intestine"             = "#EA7E11",
  "Kidney"                = "#EF5142",
  "Gill"                  = "#E2758C",
  "Skin"                  = "#F29B80",
  "Heart"                 = "#C00000",
  "Male Gonad"            = "#F89ACD",
  "Female Gonad"          = "#7BC6DF",
  "Olfactory Epithelium"  = "#EF027E"
)

theme_ng <- function() {
  theme_classic(base_family = FONT_FAMILY, base_size = FS_AXIS_TEXT) +
    theme(
      axis.title = element_text(
        family = FONT_FAMILY, size = FS_AXIS_TITLE,
        colour = "black", face = "plain"
      ),
      axis.text = element_text(
        family = FONT_FAMILY, size = FS_AXIS_TEXT,
        colour = "black", face = "plain"
      ),
      legend.title = element_text(
        family = FONT_FAMILY, size = FS_LEGEND,
        colour = "black", face = "plain"
      ),
      legend.text = element_text(
        family = FONT_FAMILY, size = FS_LEGEND,
        colour = "black", face = "plain"
      ),
      plot.title = element_text(
        family = FONT_FAMILY, size = FS_AXIS_TITLE,
        colour = "black", face = "plain"
      ),
      axis.line = element_line(linewidth = LINE_AXIS, colour = "black"),
      axis.ticks = element_line(linewidth = LINE_AXIS, colour = "black"),
      panel.grid = element_blank(),
      plot.margin = margin(2, 2, 2, 2, unit = "pt")
    )
}

OBJECT_DIR <- "fig/figure_objects"
dir.create(OBJECT_DIR, recursive = TRUE, showWarnings = FALSE)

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

p_extfig1i <- processed_i %>%
  filter(Type == "indel") %>%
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
    y = "INDEL genotype concordance\nand correlation"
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

save(
  p_extfig1i,
  file = file.path(OBJECT_DIR, "ExtendedDataFig1i.RData")
)
