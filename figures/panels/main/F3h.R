ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig3_common.R"))

H_FILE <- "data/figures/tad/5.TADbootstarp_plot_sametad_all.txt"

data_h <- read.table(
  H_FILE,
  header = FALSE,
  sep = "\t",
  skip = 1
)

colnames(data_h) <- c(
  "ID",
  "Position",
  "Chromosome",
  "Pos",
  "Distance_TSS",
  "Val6",
  "Val7",
  "eQTL_Status",
  "Val9",
  "Val10"
)

data_h$eQTL_Status <- factor(
  data_h$eQTL_Status,
  levels = c(
    0,
    1
  ),
  labels = c(
    "Non-eQTL",
    "eQTL"
  )
)

data_h <- data_h %>%
  filter(
    !is.na(Distance_TSS)
  )

bin_width_h <- 18000

breaks_seq_h <- seq(
  min(
    data_h$Distance_TSS
  ),
  max(
    data_h$Distance_TSS
  ),
  by = bin_width_h
)

if (tail(breaks_seq_h, 1) < max(data_h$Distance_TSS)) {
  breaks_seq_h <- c(breaks_seq_h, tail(breaks_seq_h, 1) + bin_width_h)
}

binned_data_line_h <- data_h %>%
  mutate(
    Bin = cut(
      Distance_TSS,
      breaks = breaks_seq_h,
      include.lowest = TRUE,
      labels = FALSE
    )
  ) %>%
  group_by(
    eQTL_Status,
    Bin
  ) %>%
  summarise(
    Count = n(),
    .groups = "drop"
  ) %>%
  group_by(
    eQTL_Status
  ) %>%
  mutate(
    Total = sum(Count),
    Frequency = Count / Total,
    CumFreq = cumsum(Frequency),
    Bin_Mid = breaks_seq_h[Bin] + bin_width_h / 2
  ) %>%
  filter(
    !is.na(Bin_Mid)
  )

bin_width_bar_h <- 200000
min_dist_h <- -1000000
max_dist_h <- 1000000

breaks_seq_bar_h <- seq(
  min_dist_h,
  max_dist_h + bin_width_bar_h,
  by = bin_width_bar_h
)

binned_data_bar_h <- data_h %>%
  filter(
    Distance_TSS >= min_dist_h,
    Distance_TSS <= max_dist_h
  ) %>%
  mutate(
    Bin = cut(
      Distance_TSS,
      breaks = breaks_seq_bar_h,
      include.lowest = TRUE,
      right = FALSE,
      labels = FALSE
    ),
    Side = ifelse(
      Distance_TSS >= 0,
      "Right",
      "Left"
    )
  ) %>%
  group_by(
    eQTL_Status,
    Side,
    Bin
  ) %>%
  summarise(
    Count = n(),
    .groups = "drop"
  ) %>%
  group_by(
    eQTL_Status,
    Side
  ) %>%
  mutate(
    Total = sum(Count),
    Frequency = Count / Total,
    Bin_Mid = breaks_seq_bar_h[Bin] + bin_width_bar_h / 2
  ) %>%
  arrange(
    eQTL_Status,
    Side,
    if_else(
      Side == "Left",
      dplyr::desc(Bin_Mid),
      Bin_Mid
    )
  ) %>%
  group_by(
    eQTL_Status,
    Side
  ) %>%
  mutate(
    CumFreq = cumsum(
      Frequency
    )
  ) %>%
  filter(
    !is.na(Bin_Mid)
  )

sig_results_h <- binned_data_bar_h %>%
  group_by(
    Bin_Mid
  ) %>%
  summarise(
    p.value = {
      df_bin <- pick(
        everything()
      )

      e_row <- df_bin %>%
        filter(
          eQTL_Status == "eQTL"
        )

      n_row <- df_bin %>%
        filter(
          eQTL_Status == "Non-eQTL"
        )

      count <- c(
        e_row$Count,
        n_row$Count
      )

      total <- c(
        e_row$Total,
        n_row$Total
      )

      if (
        length(count) != 2 ||
        length(total) != 2 ||
        any(is.na(count)) ||
        any(is.na(total)) ||
        any(total == 0)
      ) {
        NA_real_
      } else {
        prop.test(
          count,
          total
        )$p.value
      }
    },
    .groups = "drop"
  ) %>%
  mutate(
    label = format(
      p.value,
      scientific = TRUE,
      digits = 2
    )
  )

annot_data_h <- binned_data_bar_h %>%
  group_by(
    Bin_Mid
  ) %>%
  summarise(
    y = max(
      CumFreq,
      na.rm = TRUE
    ) * 1.05,
    .groups = "drop"
  ) %>%
  left_join(
    sig_results_h,
    by = "Bin_Mid"
  )

custom_colors_h <- c(
  "eQTL" = "#E64B35FF",
  "Non-eQTL" = "#4DBBD5FF"
)

p_h1 <- ggplot(
  binned_data_line_h,
  aes(
    x = Bin_Mid,
    y = Frequency,
    colour = eQTL_Status,
    fill = eQTL_Status
  )
) +

  geom_line(
    linewidth = LINE_DATA
  ) +

  geom_area(
    alpha = 0.30,
    position = "identity"
  ) +

  scale_colour_manual(
    values = custom_colors_h
  ) +

  scale_fill_manual(
    values = custom_colors_h
  ) +

  scale_x_continuous(
    labels = label_number(
      scale = 1e-3,
      suffix = "k"
    )
  ) +

  labs(
    x = NULL,
    y = "Frequency",
    colour = NULL,
    fill = NULL
  ) +

  theme_ng() +

  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    legend.position = "inside",
    legend.position.inside = c(
      0.98,
      0.95
    ),
    legend.justification = c(
      1,
      1
    ),
    legend.background = element_rect(
      fill = scales::alpha(
        "white",
        0.90
      ),
      colour = "black",
      linewidth = 0.20
    ),
    legend.key.height = unit(
      2.2,
      "mm"
    ),
    legend.key.width = unit(
      2.6,
      "mm"
    )
  )

p_h2 <- ggplot(
  binned_data_bar_h,
  aes(
    x = Bin_Mid,
    y = CumFreq,
    fill = eQTL_Status
  )
) +

  geom_col(
    position = position_dodge(
      width = bin_width_bar_h *
        0.8
    ),
    width = bin_width_bar_h *
      0.7,
    alpha = 0.60
  ) +

  scale_fill_manual(
    values = custom_colors_h
  ) +

  scale_y_continuous(
    labels = number_format(
      accuracy = 0.01
    )
  ) +

  scale_x_continuous(
    limits = c(
      min_dist_h,
      max_dist_h
    ),
    labels = label_number(
      scale = 1e-3,
      suffix = "k"
    )
  ) +

  labs(
    x = "Distance to TSS (bp)",
    y = "Cumulative frequency"
  ) +

  geom_text(
    data = annot_data_h,
    aes(
      x = Bin_Mid,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    family = FONT_FAMILY,
    size = FS_ANNOT /
      ggplot2::.pt
  ) +

  theme_ng() +

  theme(
    legend.position = "none"
  )

p_h <- p_h1 /
  p_h2 +
  plot_layout(
    heights = c(
      2,
      1.2
    )
  )

p_fig3h <- p_h

save(
  p_fig3h,
  file = file.path(OBJECT_DIR, "Fig3h.RData")
)
