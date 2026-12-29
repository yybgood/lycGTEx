options(scipen = 999)

library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(purrr)
library(scales)
library(grid)
library(cowplot)
library(ragg)

ROOT <- "."

DATA_DIR <- "data/figures/features/LYC_plot/cor/fr"

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
dir.create(
  OBJECT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_LEGEND     <- 6
FS_ANNOT      <- 6

LINE_AXIS <- 0.35
LINE_DATA <- 0.45

TISSUE_FILES <- c(
  "splenic",
  "muscle",
  "liver",
  "brain",
  "intestine",
  "kidney",
  "gill",
  "skin"
)

TISSUE_ORDER <- c(
  "Spleen",
  "Muscle",
  "Liver",
  "Brain",
  "Intestine",
  "Kidney",
  "Gill",
  "Skin"
)

TISSUE_MAP <- c(
  "splenic"   = "Spleen",
  "muscle"    = "Muscle",
  "liver"     = "Liver",
  "brain"     = "Brain",
  "intestine" = "Intestine",
  "kidney"    = "Kidney",
  "gill"      = "Gill",
  "skin"      = "Skin"
)

TISSUE_COLORS <- c(
  "Spleen"    = "#8D7451",
  "Muscle"    = "#7E227E",
  "Liver"     = "#374E5A",
  "Brain"     = "#45BA74",
  "Intestine" = "#EA7E11",
  "Kidney"    = "#EF5142",
  "Gill"      = "#E2758C",
  "Skin"      = "#F29B80"
)

GROUP_COLORS <- c(
  "P"    = "#1a4b8c",
  "Beta" = "#c51b3f"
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
      legend.title = element_text(
        family = FONT_FAMILY,
        size = FS_LEGEND,
        colour = "black",
        face = "plain"
      ),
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
        2, 3, 7, 3,
        unit = "pt"
      )
    )
}

file_paths <- file.path(
  DATA_DIR,
  paste0(
    TISSUE_FILES,
    "_fr.result.cor.txt"
  )
)

read_correlation_data <- function(file_path) {
  read_delim(
    file = file_path,
    col_names = FALSE,
    delim = " ",
    trim_ws = TRUE,
    show_col_types = FALSE,
    col_types = cols(
      X1 = col_character(),
      X2 = col_double(),
      X4 = col_double()
    )
  )
}

df_ext2j <- map2_dfr(
  file_paths,
  TISSUE_FILES,
  function(file_path, tissue) {

    x <- read_correlation_data(
      file_path
    )

    x %>%
      transmute(
        Gene = X1,
        P = X2,
        Beta = X4,
        Tissue = TISSUE_MAP[tissue]
      ) %>%
      pivot_longer(
        cols = c(P, Beta),
        names_to = "Group",
        values_to = "Value"
      )
  }
) %>%
  filter(
    !is.na(Tissue),
    !is.na(Group),
    !is.na(Value)
  ) %>%
  mutate(
    Tissue = factor(
      Tissue,
      levels = TISSUE_ORDER
    ),
    Group = factor(
      Group,
      levels = c(
        "P",
        "Beta"
      )
    )
  )

dot_y_ext2j <- -1.08

dot_df_ext2j <- data.frame(
  Tissue = factor(
    TISSUE_ORDER,
    levels = TISSUE_ORDER
  ),
  y = dot_y_ext2j,
  tissue_colour = unname(
    TISSUE_COLORS[TISSUE_ORDER]
  )
)

p_extfig2j <- ggplot(
  df_ext2j,
  aes(x = Tissue)
) +

  geom_violin(
    aes(
      y = Value,
      fill = Group
    ),
    position = position_dodge(
      width = 0.78
    ),
    width = 0.72,
    alpha = 0.78,
    trim = FALSE,
    scale = "width",
    colour = "black",
    linewidth = 0.30,
    adjust = 1.0
  ) +

  geom_boxplot(
    aes(
      y = Value,
      group = interaction(
        Tissue,
        Group
      )
    ),
    position = position_dodge(
      width = 0.78
    ),
    width = 0.14,
    fill = "white",
    alpha = 0.95,
    outlier.shape = NA,
    colour = "black",
    linewidth = 0.30
  ) +

  geom_point(
    data = dot_df_ext2j,
    aes(
      x = Tissue,
      y = y,
      colour = tissue_colour
    ),
    inherit.aes = FALSE,
    shape = 16,
    size = 1.6,
    show.legend = FALSE
  ) +

  scale_fill_manual(
    values = GROUP_COLORS,
    breaks = c(
      "P",
      "Beta"
    ),
    labels = c(
      "−log₁₀(P)",
      "Slope"
    ),
    name = NULL
  ) +

  scale_colour_identity() +

  scale_x_discrete(
    expand = expansion(
      add = 0.45
    )
  ) +

  scale_y_continuous(
    breaks = seq(
      -1,
      1,
      0.5
    ),
    labels = label_number(
      accuracy = 0.1
    ),
    limits = c(
      -1.13,
      1
    ),
    expand = expansion(
      mult = c(
        0,
        0.02
      )
    )
  ) +

  coord_cartesian(
    ylim = c(
      -1,
      1
    ),
    clip = "off"
  ) +

  labs(
    x = NULL,
    y = "Correlation between\nFastGWA and residual"
  ) +

  theme_ng() +

  theme(
    axis.text.x = element_blank(),

    axis.ticks.x = element_line(
      colour = "black",
      linewidth = LINE_AXIS
    ),

    axis.ticks.length.x = unit(
      1.0,
      "mm"
    ),

    axis.title.x = element_blank(),

    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",

    legend.text = element_text(
      family = FONT_FAMILY,
      size = FS_LEGEND,
      colour = "black"
    ),

    legend.key.height = unit(
      2.4,
      "mm"
    ),

    legend.key.width = unit(
      3.5,
      "mm"
    ),

    legend.spacing.x = unit(
      1.0,
      "mm"
    ),

    legend.margin = margin(
      0, 0, 0, 0
    ),

    plot.margin = margin(
      2, 3, 7, 3,
      unit = "pt"
    )
  )

save(
  p_extfig2j,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig2j.RData"
  )
)
