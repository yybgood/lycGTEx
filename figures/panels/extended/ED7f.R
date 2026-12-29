options(scipen = 999)

library(ggplot2)
library(dplyr)
library(readr)
library(cowplot)

ROOT <- "."

INPUT_FILE <- file.path(ROOT, "data", "ext", "coloc_independent", "0.8eqtl.ind.sum.P.txt")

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

organism_colors <- c(
  "muscle"    = "#7E227E",
  "brain"     = "#45BA74",
  "intestine" = "#EA7E11",
  "liver"     = "#374E5A",
  "male"      = "#7BC6DF",
  "female"    = "#F89ACD",
  "kidney"    = "#EF5142",
  "splenic"   = "#8D7451",
  "skin"      = "#F29B80",
  "heart"     = "#C00000",
  "gill"      = "#E2758C",
  "nerve"     = "#EF027E",
  "orther"    = "#E6E6E6"
)

df <- read_table(
  INPUT_FILE,
  col_names = FALSE,
  show_col_types = FALSE
)

colnames(df) <- c(
  "Organism",
  "Gene",
  "Rank",
  "Pvalue"
)

df2 <- df %>%
  filter(as.numeric(Rank) >= 1, as.numeric(Rank) <= 4) %>%
  mutate(
    Rank = as.numeric(Rank),
    logP = -log10(Pvalue),
    Rank_group = factor(
      Rank,
      levels = sort(
        unique(Rank)
      )
    )
  )

count_df <- df2 %>%
  group_by(
    Rank_group,
    Organism
  ) %>%
  summarise(
    count = n(),
    .groups = "drop"
  )

total_count <- count_df %>%
  group_by(
    Rank_group
  ) %>%
  summarise(
    total = sum(count),
    .groups = "drop"
  )

plot_df <- count_df %>%
  left_join(
    total_count,
    by = "Rank_group"
  )

stat_df <- df2 %>%
  group_by(
    Rank_group
  ) %>%
  summarise(
    mean_logP = mean(
      logP,
      na.rm = TRUE
    ),
    sd_logP = sd(logP, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(
    total_count,
    by = "Rank_group"
  )

max_count <- max(
  plot_df$total,
  na.rm = TRUE
)

sd_for_scale <- ifelse(is.finite(stat_df$sd_logP), stat_df$sd_logP, 0)
logP_lower <- pmax(0, stat_df$mean_logP - sd_for_scale)
logP_upper <- stat_df$mean_logP + sd_for_scale
axis_candidates <- c(0, 5, 8, 10)
LOGP_BASE <- max(axis_candidates[axis_candidates <= min(logP_lower)])
k <- 1.15 * max(stat_df$total / pmax(stat_df$mean_logP - LOGP_BASE, 1e-6))
logP_offset <- 0

p_extfig7f <- ggplot(
  plot_df,
  aes(
    x = Rank_group,
    y = count,
    fill = Organism
  )
) +

  geom_col(
    position = "stack",
    width = 0.68,
    colour = "black",
    linewidth = 0.18
  ) +

  geom_errorbar(
    data = stat_df[is.finite(stat_df$sd_logP), , drop = FALSE],
    aes(x = Rank_group,
        ymin = (pmax(0, mean_logP - sd_logP) - LOGP_BASE) * k + logP_offset,
        ymax = (mean_logP + sd_logP - LOGP_BASE) * k + logP_offset),
    inherit.aes = FALSE, width = 0.15, linewidth = 0.25, colour = "red"
  ) +
  geom_line(
    data = stat_df, aes(x = Rank_group, y = (mean_logP - LOGP_BASE) * k + logP_offset, group = 1),
    inherit.aes = FALSE, linewidth = LINE_DATA, colour = "red"
  ) +
  geom_point(
    data = stat_df,
    aes(
      x = Rank_group,
      y = (mean_logP - LOGP_BASE) * k + logP_offset
    ),
    inherit.aes = FALSE,
    colour = "red",
    size = 1.6
  ) +

  geom_text(
    data = stat_df,
    aes(
      x = Rank_group,
      y = (mean_logP - LOGP_BASE) * k + logP_offset + 0.025 * max_count,
      label = sprintf(
        "%.2f",
        mean_logP
      )
    ),
    inherit.aes = FALSE,
    colour = "red",
    family = FONT_FAMILY,
    size = FS_ANNOT / ggplot2::.pt,
    vjust = -0.35,
    fontface = "plain"
  ) +

  scale_fill_manual(
    values = organism_colors,
    drop = FALSE
  ) +

  scale_y_continuous(
    name = "Number of colocalization events",

    expand = expansion(
      mult = c(
        0,
        0.16
      )
    ),

    sec.axis = sec_axis(
      trans = ~ (. - logP_offset) / k + LOGP_BASE,
      breaks = pretty(c(LOGP_BASE, max(logP_upper)), n = 4),
      name = expression(
        -log[10](P)
      )
    )
  ) +

  labs(
    x = "Cis-eQTL independent signal rank"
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

    axis.text = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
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

    legend.position = "none",

    panel.grid = element_blank(),

    plot.margin = margin(
      2, 2, 2, 2,
      unit = "pt"
    )
  )

save(
  p_extfig7f,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig7f.RData"
  )
)
