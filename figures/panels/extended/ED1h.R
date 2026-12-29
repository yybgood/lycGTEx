library(data.table)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(Rmpfr)
library(cowplot)
library(grid)
library(ragg)

options(scipen = 999)

ROOT <- "."

base_dir <- file.path(ROOT, "data", "lycgtexplot", "gene_features", "GENE_data")

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")

dir.create(
  OBJECT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

FONT_FAMILY <- "Arial"

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_LEGEND     <- 6
FS_ANNOT      <- 6

LINE_AXIS <- 0.35

cowplot::set_null_device("agg")

tissues <- c(
  "brain",
  "gill",
  "intestine",
  "kidney",
  "liver",
  "muscle",
  "skin",
  "spleen"
)

feature_dirs <- c(
  "GC_density",
  "gene_exon",
  "gene_length",
  "gene_conservation_scores"
)

feature_names <- c(
  "GC density (%)",
  "log2(Exon number)",
  "log10(Gene length in bp)",
  "Gene conservation score"
)

feature_display_labels <- c(
  "GC density (%)" = "GC density (%)",
  "log2(Exon number)" = "log₂(Exon\nnumber)",
  "log10(Gene length in bp)" = "log10(Gene\nlength in bp)",
  "Gene conservation score" = "Gene conser-\nvation score"
)

read_feature <- function(
    feature_dir,
    feature_name,
    tissues
) {

  all_res <- list()

  for (tissue in tissues) {

    exp_file <- file.path(
      base_dir,
      feature_dir,
      "3utr",
      paste0(tissue, "_express.txt")
    )

    unexp_file <- file.path(
      base_dir,
      feature_dir,
      "3utr",
      paste0(tissue, "_unexpress.txt")
    )

    dt1 <- fread(
      exp_file,
      header = FALSE
    )

    dt1 <- data.frame(
      value = dt1[[2]],
      group = "All",
      feature = feature_name,
      tissue = tissue
    )

    dt2 <- fread(
      unexp_file,
      header = FALSE
    )

    dt2 <- data.frame(
      value = dt2[[2]],
      group = "Unexpress",
      feature = feature_name,
      tissue = tissue
    )

    all_res[[paste0(tissue, "_exp")]] <- dt1
    all_res[[paste0(tissue, "_unexp")]] <- dt2
  }

  bind_rows(all_res)
}

plot_data <- list()

for (i in seq_along(feature_dirs)) {

  plot_data[[i]] <- read_feature(
    feature_dirs[i],
    feature_names[i],
    tissues
  )
}

plot_df <- bind_rows(
  plot_data
)

plot_df <- plot_df %>%
  mutate(
    value = case_when(

      feature == "log2(Exon number)" ~
        ifelse(
          value <= 0,
          0,
          log2(value)
        ),

      feature == "log10(Gene length in bp)" ~
        ifelse(
          value <= 0,
          0,
          log10(value)
        ),

      TRUE ~ value
    )
  )

plot_df$feature <- factor(
  plot_df$feature,
  levels = feature_names
)

plot_df$group <- factor(
  plot_df$group,
  levels = c(
    "All",
    "Unexpress"
  )
)

stat_results <- data.frame()
bar_df <- data.frame()

for (f_name in feature_names) {

  all_values <- plot_df %>%
    filter(
      feature == f_name,
      group == "All"
    ) %>%
    pull(value)

  unex_values <- plot_df %>%
    filter(
      feature == f_name,
      group == "Unexpress"
    ) %>%
    pull(value)

  m1 <- mean(all_values)
  sd1 <- sd(all_values)

  m2 <- mean(unex_values)
  sd2 <- sd(unex_values)

  ymin1 <- m1 - sd1
  ymax1 <- m1 + sd1

  ymin2 <- m2 - sd2
  ymax2 <- m2 + sd2

  bar_df <- rbind(
    bar_df,
    data.frame(
      feature = f_name,
      group = c(
        "All",
        "Unexpress"
      ),
      mean_val = c(
        m1,
        m2
      ),
      ymin = c(
        ymin1,
        ymin2
      ),
      ymax = c(
        ymax1,
        ymax2
      )
    )
  )

  if (
    length(all_values) > 1 &
    length(unex_values) > 1
  ) {

    n1 <- as.numeric(
      length(all_values)
    )

    n2 <- as.numeric(
      length(unex_values)
    )

    wilcox_result <- wilcox.test(
      all_values,
      unex_values,
      exact = FALSE,
      correct = FALSE
    )

    T_val <- as.numeric(
      wilcox_result$statistic
    )

    mu <- n1 * n2 / 2

    sigma <- sqrt(
      n1 * n2 *
        (n1 + n2 + 1) / 12
    )

    z <- (
      T_val - mu
    ) / sigma

    z_mpfr <- mpfr(
      z,
      precBits = 200
    )

    p_mpfr <- 2 * pnorm(
      -abs(z_mpfr),
      lower.tail = TRUE
    )

    p_string <- paste0(
      "p=",
      formatMpfr(
        p_mpfr,
        scientific = TRUE,
        digits = 2
      )
    )

    y_max_total <- max(
      ymax1,
      ymax2
    )

    y_pos <- y_max_total * 1.12

    y_tip <- y_pos -
      (
        y_max_total * 0.04
      )

    stat_results <- rbind(
      stat_results,
      data.frame(
        feature = f_name,
        p_string = p_string,
        y_position = y_pos,
        y_tip = y_tip,
        stringsAsFactors = FALSE
      )
    )
  }
}

bar_df$feature <- factor(
  bar_df$feature,
  levels = feature_names
)

bar_df$group <- factor(
  bar_df$group,
  levels = c(
    "All",
    "Unexpress"
  )
)

stat_results$feature <- factor(
  stat_results$feature,
  levels = feature_names
)

p_extfig1h_main <- ggplot(
  bar_df,
  aes(
    x = group,
    y = mean_val,
    fill = group
  )
) +

  geom_bar(
    stat = "identity",
    position = position_dodge(0.8),
    width = 0.50,
    color = "black",
    linewidth = 0.30
  ) +

  geom_errorbar(
    aes(
      ymin = ymin,
      ymax = ymax
    ),
    position = position_dodge(0.8),
    width = 0.15,
    color = "black",
    linewidth = 0.30
  ) +

  geom_segment(
    data = stat_results,
    aes(
      x = 1,
      xend = 2,
      y = y_position,
      yend = y_position
    ),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 0.25
  ) +

  geom_segment(
    data = stat_results,
    aes(
      x = 1,
      xend = 1,
      y = y_position,
      yend = y_tip
    ),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 0.25
  ) +

  geom_segment(
    data = stat_results,
    aes(
      x = 2,
      xend = 2,
      y = y_position,
      yend = y_tip
    ),
    inherit.aes = FALSE,
    color = "black",
    linewidth = 0.25
  ) +

  geom_text(
    data = stat_results,
    aes(
      x = 1.5,
      y = y_position,
      label = p_string
    ),
    inherit.aes = FALSE,
    family = FONT_FAMILY,
    size = FS_ANNOT / ggplot2::.pt,
    vjust = -0.4
  ) +

  scale_fill_manual(
    values = c(
      "All" = "#4C78A8",
      "Unexpress" = "#E45756"
    ),
    name = NULL
  ) +
  scale_y_continuous(
  expand = expansion(
    mult = c(0.02, 0.18)
  )
) +
  facet_wrap(
    ~feature,
    scales = "free_y",
    nrow = 1,
    strip.position = "top",
    labeller = as_labeller(feature_display_labels)
  ) +

  labs(
    x = NULL,
    y = NULL
  ) +

  theme_classic(
    base_family = FONT_FAMILY,
    base_size = FS_AXIS_TEXT
  ) +

  theme(
    strip.background = element_rect(fill = "white", colour = "black", linewidth = LINE_AXIS),

    strip.placement = "outside",

    strip.text = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      face = "plain",
      colour = "black",
      vjust = 0
    ),

    axis.text = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "black",
      face = "plain"
    ),

    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),

    axis.title = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TITLE,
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

    panel.spacing = unit(
      2.5,
      "mm"
    ),

    legend.position = "none",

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

    legend.key.height = unit(
      2.5,
      "mm"
    ),

    legend.key.width = unit(
      4,
      "mm"
    ),

    legend.margin = margin(
      0, 0, 0, 0
    ),

    plot.margin = margin(
      t = 1,
      r = 3,
      b = 2,
      l = 3,
      unit = "pt"
    )
  )

p_extfig1h_legend <- cowplot::get_legend(
  p_extfig1h_main +
    theme(
      legend.position = "top",
      legend.direction = "horizontal",
      legend.justification = "center",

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

      legend.key.height = unit(2.5, "mm"),
      legend.key.width = unit(4, "mm"),
      legend.margin = margin(0, 0, 1, 0)
    )
)

p_extfig1h_body <- p_extfig1h_main +
  theme(
    legend.position = "none"
  )

p_extfig1h_core <- plot_grid(
  ggdraw() + draw_label("Cis-3′aQTL", fontfamily = FONT_FAMILY, size = FS_AXIS_TITLE),
  p_extfig1h_legend,
  NULL,
  p_extfig1h_body,
  ncol = 1,
  rel_heights = c(
    0.05,  # overall title above the legend
    0.08,  # legend row
    0.005, # compact spacing between legend and plot
    0.865
  )
)

p_extfig1h <-   p_extfig1h_core

save(
  p_extfig1h,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig1h.RData"
  )
)
