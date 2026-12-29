ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig3_common.R"))

F_FILE <- "data/figures/coregulated_direction/pcg.direction.txt"

df_f <- read_table(
  F_FILE,
  col_names = FALSE,
  show_col_types = FALSE
)

colnames(df_f) <- c(
  "cluster_id",
  "gene_count",
  "regulation"
)

df2_f <- df_f %>%
  mutate(
    group = case_when(
      gene_count == 2 ~ "2",
      gene_count == 3 ~ "3",
      gene_count == 4 ~ "4",
      gene_count == 5 ~ "5",
      gene_count == 6 ~ "6",
      gene_count == 7 ~ "7",
      gene_count >= 8 ~ ">=8",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(
    !is.na(group)
  ) %>%
  mutate(
    regulation = factor(
      regulation,
      levels = c(
        "different",
        "same"
      )
    ),
    group = factor(
      group,
      levels = c(
        "2",
        "3",
        "4",
        "5",
        "6",
        "7",
        ">=8"
      )
    )
  )

df_sum_f <- df2_f %>%
  group_by(
    group,
    regulation
  ) %>%
  summarise(
    n = n(),
    .groups = "drop"
  ) %>%
  group_by(group) %>%
  mutate(
    total = sum(n),
    proportion = n / total
  ) %>%
  ungroup()

df_plot_f <- df_sum_f %>%
  group_by(group) %>%
  arrange(
    match(
      regulation,
      c(
        "same",
        "different"
      )
    ),
    .by_group = TRUE
  ) %>%
  mutate(
    cum = cumsum(n),
    ymin_stack = cum - n,
    ymax_stack = cum
  ) %>%
  ungroup()

ymax_all_f <- max(
  df_plot_f$ymax_stack,
  na.rm = TRUE
)

y_limit_f <- ymax_all_f * 1.15

p_f <- ggplot(
  df_plot_f,
  aes(
    x = group,
    y = n,
    fill = regulation
  )
) +

  geom_col(
    position = "stack",
    width = 0.75
  ) +

  geom_text(
    data = df_plot_f %>%
      filter(
        regulation == "same"
      ),
    aes(
      label = n
    ),
    position = position_stack(
      vjust = 0.5,
      reverse = TRUE
    ),
    colour = "white",
    family = FONT_FAMILY,
    size = FS_ANNOT / ggplot2::.pt
  ) +

  coord_flip() +

  scale_fill_manual(
    values = c(
      "different" = "steelblue",
      "same" = "tomato"
    ),
    labels = c(
      "Discordant",
      "Concordant"
    )
  ) +

  scale_y_continuous(
    limits = c(
      0,
      y_limit_f
    ),
    expand = expansion(
      mult = c(
        0,
        0.02
      )
    )
  ) +

  labs(
    x = "Number of co-regulated eGenes",
    y = "Count",
    fill = "Regulatory direction",
    title = "Cis-eQTL"
  ) +

  theme_ng() +

  theme(
    plot.title = element_text(family = FONT_FAMILY, size = FS_AXIS_TITLE, face = "plain", hjust = 0.5),
    legend.position = "inside",
    legend.position.inside = c(
      0.97,
      0.96
    ),
    legend.justification = c(
      1,
      1
    ),
    legend.direction = "vertical",

    legend.title = element_text(
      family = FONT_FAMILY,
      size = FS_LEGEND,
      colour = "black",
      hjust = 0
    ),
    legend.text = element_text(
      family = FONT_FAMILY,
      size = FS_LEGEND,
      colour = "black"
    ),

    legend.background = element_rect(
      fill = NA,
      colour = NA
    ),
    legend.box.background = element_blank(),

    legend.margin = margin(
      0, 0, 0, 0
    ),
    legend.key.height = unit(
      2.0,
      "mm"
    ),
    legend.key.width = unit(
      2.6,
      "mm"
    ),
    legend.spacing.y = unit(
      0.1,
      "mm"
    )
  )

p_fig3f <- p_f

save(
  p_fig3f,
  file = file.path(OBJECT_DIR, "Fig3f.RData")
)
