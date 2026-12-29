ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig1_common.R"))

H_EFFECT_FILE <- "data/figures/variant_annotation/sneff_count.txt"

df_h <- read.table(
  H_EFFECT_FILE,
  header = TRUE,
  sep = "\t"
)

colnames(df_h) <- c("Effect", "Count", "Percent")

df_h$Effect <- trimws(df_h$Effect)
df_h$Effect <- df_h$Effect %>%
  gsub("_", " ", .) %>%
  gsub("\\s+variant$", "", .) %>%
  tools::toTitleCase()

top6_h <- df_h %>%
  arrange(desc(Count)) %>%
  dplyr::slice(1:6)

others_h <- sum(df_h$Count) - sum(top6_h$Count)

df2_h <- bind_rows(
  top6_h,
  data.frame(
    Effect = "Others",
    Count = others_h,
    Percent = NA
  )
) %>%
  mutate(
    fraction = Count / sum(Count),
    label = percent(fraction, accuracy = 0.1)
  )

df2_h$Effect <- factor(
  df2_h$Effect,
  levels = rev(df2_h$Effect)
)

colors_h <- c(
  "Intron" = "#5B5F97",
  "Downstream Gene" = "#8D99AE",
  "Upstream Gene" = "#B56576",
  "3 Prime UTR" = "#6C9A8B",
  "Intergenic Region" = "#C9A66B",
  "5 Prime UTR" = "#8F6A5A",
  "Others" = "#BDBDBD"
)

p_h <- ggplot(
  df2_h,
  aes(
    x = fraction,
    y = Effect,
    fill = Effect
  )
) +

  geom_col(
    width = 0.76
  ) +

  geom_text(
    aes(label = label),
    hjust = -0.10,
    family = FONT_FAMILY,
    size = 5.5 / ggplot2::.pt
  ) +

  scale_fill_manual(
    values = colors_h
  ) +

  scale_x_continuous(
    labels = percent_format(accuracy = 0.1),
    expand = expansion(
      mult = c(0, 0.14)
    )
  ) +

  labs(
    x = "Proportion",
    y = NULL
  ) +

  theme_ng() +

  theme(
    legend.position = "none",

    axis.line.y = element_line(
      colour = "black",
      linewidth = LINE_AXIS
    ),

    axis.ticks.y = element_blank(),

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = 5.5,
      margin = margin(r = 2)
    ),

    axis.title.x = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TITLE,
      margin = margin(t = 2)
    ),

    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT
    ),

    plot.margin = margin(
      t = 1,
      r = 2,
      b = 1,
      l = 1,
      unit = "pt"
    )
  )

p_fig1h <- p_h

save(
  p_fig1h,
  file = file.path(OBJECT_DIR, "Fig1h.RData")
)
