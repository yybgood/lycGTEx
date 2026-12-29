ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig3_common.R"))

E_FILE <- "data/figures/coregulated_rate/6.co-regulated_rate_plot_eqtl.txt"

t_map_e <- c(
  "splenic"   = "Spleen",
  "muscle"    = "Muscle",
  "liver"     = "Liver",
  "brain"     = "Brain",
  "intestine" = "Intestine",
  "kidney"    = "Kidney"
)

tissue_colors_e <- c(
  "Muscle"    = "#7E227E",
  "Spleen"    = "#8D7451",
  "Liver"     = "#374E5A",
  "Kidney"    = "#EF5142",
  "Brain"     = "#458A74",
  "Intestine" = "#EA7E11"
)

df_e <- fread(E_FILE)
df_e <- as.data.frame(df_e)

plot_data_e <- df_e %>%
  pivot_longer(
    cols = everything(),
    names_to = "tissue",
    values_to = "val"
  ) %>%
  filter(!is.na(val)) %>%
  mutate(
    tissue = t_map_e[tissue],
    category = ifelse(
      val >= 2,
      ">= 2",
      "< 2"
    )
  ) %>%
  group_by(
    tissue,
    category
  ) %>%
  summarise(
    sum_value = sum(val),
    .groups = "drop"
  ) %>%
  group_by(tissue) %>%
  mutate(
    percentage = sum_value / sum(sum_value)
  ) %>%
  ungroup()

unique_tissues_e <- intersect(
  unname(t_map_e),
  unique(plot_data_e$tissue)
)

plot_data_e$tissue <- factor(
  plot_data_e$tissue,
  levels = unique_tissues_e
)

plot_data_e$category <- factor(
  plot_data_e$category,
  levels = c(
    ">= 2",
    "< 2"
  )
)

axis_text_colors_e <- tissue_colors_e[
  unique_tissues_e
]

dot_labels_e <- setNames(
  rep(
    "●",
    length(unique_tissues_e)
  ),
  unique_tissues_e
)

p_e <- ggplot(
  plot_data_e,
  aes(
    x = tissue,
    y = percentage,
    fill = category
  )
) +

  geom_col(
    aes(
      alpha = category
    ),
    position = "fill",
    width = 0.70
  ) +

  geom_text(
    aes(
      label = ifelse(
        category == ">= 2",
        scales::percent(
          percentage,
          accuracy = 0.1
        ),
        ""
      )
    ),
    position = position_stack(
      vjust = 0.5
    ),
    colour = "black",
    fontface = "bold",
    family = FONT_FAMILY,
    size = FS_ANNOT / ggplot2::.pt
  ) +

  geom_hline(
    yintercept = 0,
    colour = "skyblue",
    linewidth = LINE_DATA
  ) +

  scale_alpha_manual(
    values = c(
      ">= 2" = 1,
      "< 2" = 0.3
    ),
    guide = "none"
  ) +

  scale_fill_manual(
    values = c(
      ">= 2" = "skyblue",
      "< 2" = "grey60"
    ),
    name = NULL,
    guide = guide_legend(
      title.position = "left",
      title.hjust = 0.5,
      nrow = 1,
      byrow = TRUE
    )
  ) +

  scale_x_discrete(
    labels = dot_labels_e
  ) +

  scale_y_continuous(
    breaks = c(
      0,
      0.05,
      0.10,
      0.95,
      0.98,
      1.00
    ),
    labels = scales::percent_format(
      accuracy = 1
    )
  ) +

  scale_y_break(
    breaks = c(
      0.12,
      0.94
    ),
    space = 0.15,
    scales = 2
  ) +

  labs(
    y = "Proportion",
    x = NULL,
    title = "Cis-eQTL"
  ) +

  theme_minimal(
    base_family = FONT_FAMILY,
    base_size = FS_AXIS_TEXT
  ) +

  theme(
    panel.grid = element_blank(),

    axis.line.x = element_blank(),
    axis.line.x.bottom = element_blank(),
    axis.line.x.top = element_blank(),

    axis.line.y.left = element_line(
      colour = "black",
      linewidth = LINE_AXIS
    ),

    axis.line.y.right = element_blank(),

    axis.ticks.y.left = element_line(
      colour = "black",
      linewidth = LINE_AXIS
    ),

    axis.ticks.y.right = element_blank(),
    axis.text.y.right = element_blank(),

    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT + 2,
      colour = axis_text_colors_e,
      margin = margin(
        t = 2
      )
    ),

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "black"
    ),

    axis.title.y = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TITLE,
      colour = "black"
    ),

    plot.title = element_text(family = FONT_FAMILY, size = FS_AXIS_TITLE, face = "plain", hjust = 0.5),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",

    legend.title = element_blank(),

    legend.text = element_text(
      family = FONT_FAMILY,
      size = FS_LEGEND,
      colour = "black"
    ),

    legend.key.height = unit(
      2.2,
      "mm"
    ),

    legend.key.width = unit(
      2.6,
      "mm"
    ),

    legend.spacing.x = unit(
      1.0,
      "mm"
    ),

    legend.box.spacing = unit(
      0,
      "pt"
    ),

    legend.margin = margin(
      0, 0, -2, 0,
      unit = "pt"
    ),

    plot.margin = margin(
      2, 2, 2, 2,
      unit = "pt"
    )
  )

p_e

p_fig3e <- p_e

save(
  p_fig3e,
  file = file.path(OBJECT_DIR, "Fig3e.RData")
)
