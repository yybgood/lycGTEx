options(scipen = 999)

library(ggplot2)
library(dplyr)
library(grid)
library(cowplot)

ROOT <- "."

DATA_DIR <- "data/figures/sex_specific"

INPUT_FILE <- file.path(
  DATA_DIR,
  "LYC14102.brain.forplot.txt"
)

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")

dir.create(
  OBJECT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

gene <- "pdzd8"
snp <- "chr21_1365705"
GENOTYPE_ORDER <- c("T/T", "T/G", "G/G")

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_LEGEND     <- 6
FS_ANNOT      <- 6

LINE_AXIS <- 0.35
LINE_DATA <- 0.45

SEX_COLORS <- c(
  "Female" = "#C0392B",
  "Male"   = "#2980B9"
)

theme_ng <- function() {
  theme_classic(
    base_family = FONT_FAMILY,
    base_size = FS_AXIS_TEXT
  ) +
    theme(
      axis.title = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TITLE,
        colour = "black",
        face = "plain"
      ),
      axis.text = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TEXT,
        colour = "black",
        face = "plain"
      ),
      legend.title = element_blank(),
      legend.text = element_text(
        family = FONT_FAMILY,
        size = FS_LEGEND,
        colour = "black",
        face = "plain"
      ),
      axis.line = element_line(
        linewidth = LINE_AXIS,
        colour = "black"
      ),
      axis.ticks = element_line(
        linewidth = LINE_AXIS,
        colour = "black"
      ),
      panel.grid = element_blank(),
      plot.margin = margin(
        2, 3, 2, 2,
        unit = "pt"
      )
    )
}

df <- read.table(
  INPUT_FILE,
  header = FALSE,
  stringsAsFactors = FALSE
)

colnames(df) <- c(
  "Sample",
  "Expression",
  "Group",
  "Genotype"
)

df <- df %>%
  mutate(
    Genotype = ifelse(Genotype == "G/T", "T/G", Genotype),
    Group = ifelse(
      Group == 0,
      "Female",
      "Male"
    )
  )

valid_genotypes <- df %>%
  group_by(Genotype) %>%
  summarise(
    Female_n = sum(Group == "Female"),
    Male_n = sum(Group == "Male"),
    .groups = "drop"
  ) %>%
  filter(
    Female_n >= 3,
    Male_n >= 3
  ) %>%
  pull(Genotype)

df <- df %>%
  filter(
    Genotype %in% valid_genotypes
  )

df$Genotype <- factor(
  df$Genotype,
  levels = GENOTYPE_ORDER[GENOTYPE_ORDER %in% unique(df$Genotype)]
)

df$Group <- factor(
  df$Group,
  levels = c(
    "Female",
    "Male"
  )
)

p_extfig6e <- ggplot(
  df,
  aes(
    x = Genotype,
    y = Expression,
    fill = Group
  )
) +

  geom_violin(
    aes(
      group = interaction(
        Genotype,
        Group
      )
    ),
    width = 0.72,
    position = position_dodge(
      width = 0.80
    ),
    trim = FALSE,
    colour = "grey30",
    linewidth = 0.30,
    alpha = 0.80
  ) +

  geom_boxplot(
    aes(
      group = interaction(
        Genotype,
        Group
      )
    ),
    width = 0.12,
    position = position_dodge(
      width = 0.80
    ),
    fill = "white",
    colour = "black",
    linewidth = 0.25,
    outlier.shape = NA
  ) +

  scale_fill_manual(
    values = SEX_COLORS,
    breaks = c(
      "Female",
      "Male"
    ),
    drop = FALSE
  ) +

  labs(
    x = snp,
    y = expression(
      log[2] * " TPM"
    ),
    fill = NULL
  ) +

  theme_ng() +

  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",

    legend.background = element_blank(),
    legend.box.background = element_blank(),

    legend.margin = margin(
      0, 0, 1, 0
    ),
    legend.box.margin = margin(
      0, 0, 0, 0
    ),
    legend.key = element_blank(),
    legend.key.height = unit(
      2.5,
      "mm"
    ),
    legend.key.width = unit(
      4.0,
      "mm"
    )
  )

save(
  p_extfig6e,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig6e.RData"
  )
)
