options(scipen = 999)

library(ggplot2)
library(dplyr)
library(scales)
library(cowplot)

ROOT <- "."

INPUT_FILE <- file.path(ROOT, "data", "ext", "coloc_pvalues", "coloc.gwas.forplot.p2.txt")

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

tissue_colors <- c(
  "splenic"   = "#8D7451",
  "muscle"    = "#7E227E",
  "liver"     = "#374E5A",
  "brain"     = "#45BA74",
  "intestine" = "#EA7E11",
  "kidney"    = "#EF5142"
)

tissue_order <- c(
  "splenic",
  "muscle",
  "liver",
  "brain",
  "intestine",
  "kidney"
)

df <- read.table(
  INPUT_FILE,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

df_plot <- df %>%
  mutate(
    colocalized = factor(
      as.character(colocalized),
      levels = c("FALSE", "TRUE")
    ),

    tissue = ifelse(
      is.na(tissue) |
        tissue == "" |
        tissue == "NA",
      NA,
      tissue
    ),

    p_bin = cut(
      p_value,
      breaks = c(
        0,
        1e-10,
        1e-9,
        1e-8,
        1e-7,
        1e-6,
        1e-5
      ),
      labels = c(
        "P <= 10^-10",
        "10^-10 <= P < 10^-9",
        "10^-9 <= P < 10^-8",
        "10^-8 <= P < 10^-7",
        "10^-7 <= P < 10^-6",
        "10^-6 <= P < 10^-5"
      ),
      include.lowest = TRUE,
      right = FALSE
    )
  ) %>%

  filter(
    !is.na(p_bin)
  ) %>%

  filter(
    colocalized == "FALSE" |
      tissue %in% tissue_order
  ) %>%

  mutate(
    fill_group = ifelse(
      colocalized == "FALSE",
      "No colocalization",
      tissue
    ),

    fill_group = factor(
      fill_group,
      levels = c(
        "No colocalization",
        tissue_order
      )
    )
  )

my_colors <- c(
  "No colocalization" = "#bdbdbd",
  tissue_colors
)

p_extfig7e <- ggplot(
  df_plot,
  aes(
    x = p_bin,
    fill = fill_group
  )
) +

  geom_bar(
    position = position_fill(
      reverse = TRUE
    ),
    width = 0.60,
    colour = "black",
    linewidth = 0.20
  ) +

  scale_fill_manual(
    values = my_colors,

    breaks = "No colocalization",
    labels = "No colocalization",
    name = NULL,
    drop = FALSE,

    guide = guide_legend(
      direction = "horizontal",
      title = NULL,
      override.aes = list(
        colour = "black",
        linewidth = 0.20
      )
    )
  ) +

  scale_y_continuous(
    labels = percent_format(
      accuracy = 1
    ),
    expand = expansion(
      mult = c(
        0,
        0.02
      )
    )
  ) +

  scale_x_discrete(
    limits = rev(
      levels(df_plot$p_bin)
    )
  ) +

  coord_flip() +
  labs(
    x = "Significance of GWAS",
    y = "Proportion"
  ) +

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

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "black",
      face = "plain"
    ),

    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "black",
      face = "plain",
      angle = 0,
      hjust = 0.5,
      vjust = 1
    ),

    axis.line = element_line(
      linewidth = LINE_AXIS,
      colour = "black"
    ),

    axis.ticks = element_line(
      linewidth = LINE_AXIS,
      colour = "black"
    ),

    legend.position = c(1, 1),
    legend.justification = c(1,1),
    legend.direction = "horizontal",

    legend.title = element_blank(),

    legend.text = element_text(
      family = FONT_FAMILY,
      size = FS_LEGEND,
      colour = "black",
      face = "plain"
    ),

    legend.key.width = unit(4.0, "mm"),
    legend.key.height = unit(1.8, "mm"),
    legend.spacing.x = unit(0.7, "mm"),

    legend.background = element_rect(
      fill = scales::alpha("white", 0.80),
      colour = NA
    ),
    legend.box.background = element_blank(),
    legend.margin = margin(0, 1, 0, 1, unit = "pt"),

    panel.grid = element_blank(),

    plot.margin = margin(
      2, 2, 2, 2,
      unit = "pt"
    )
  )

save(
  p_extfig7e,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig7e.RData"
  )
)
