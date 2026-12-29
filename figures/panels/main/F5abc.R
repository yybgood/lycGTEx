ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig5_common.R"))

A_FILE <- "data/figures/mashr_heatmaps/11.marshR_heatmapplot_eqtl.z.matrix2.txt.xlsx"
B_FILE <- "data/figures/mashr_heatmaps/11.marshR_heatmapplot_sqtl.z.matrix2.txt.xlsx"
C_FILE <- "data/figures/mashr_heatmaps/11.marshR_heatmapplot_3a.z.matrix2.txt.xlsx"

abc_organ_colors <- c(
  "splenic"   = unname(tissue_colors["Spleen"]),
  "muscle"    = unname(tissue_colors["Muscle"]),
  "liver"     = unname(tissue_colors["Liver"]),
  "brain"     = unname(tissue_colors["Brain"]),
  "intestine" = unname(tissue_colors["Intestine"]),
  "kidney"    = unname(tissue_colors["Kidney"]),
  "gill"      = unname(tissue_colors["Gill"]),
  "skin"      = unname(tissue_colors["Skin"])
)

abc_tissue_labels <- c(
  "splenic"   = "Spleen",
  "muscle"    = "Muscle",
  "liver"     = "Liver",
  "brain"     = "Brain",
  "intestine" = "Intestine",
  "kidney"    = "Kidney",
  "gill"      = "Gill",
  "skin"      = "Skin"
)

make_cis_mashr_panel <- function(file, qtl_title) {

  df <- read_excel(file)

  df_clean <- df %>%
    mutate(across(where(is.character), ~ as.numeric(trimws(.))))

  df_clean[df_clean == 0] <- NA

  numeric_df <- df_clean %>%
    select(where(is.numeric))

  organs <- colnames(numeric_df)

  organ_key <- tolower(trimws(organs))
  organ_key[organ_key == "spleen"] <- "splenic"

  organ_colors_now <- setNames(
    unname(abc_organ_colors[organ_key]),
    organs
  )

  if (any(is.na(organ_colors_now))) {
    stop(
      paste0(
        "Unmatched tissue name(s) in ",
        basename(file),
        ": ",
        paste(organs[is.na(organ_colors_now)], collapse = ", ")
      )
    )
  }

  col_fun <- scales::col_numeric(
    palette = c("white", "#d53f6c"),
    domain = c(0, 1)
  )

  df_violin <- numeric_df %>%
    pivot_longer(
      cols = everything(),
      names_to = "Organ",
      values_to = "Value"
    )

  stat_summary_abc <- df_violin %>%
    group_by(Organ) %>%
    summarise(
      mean = mean(Value, na.rm = TRUE),
      sd   = sd(Value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(match(Organ, organs))

  p_violin <- ggplot(
    df_violin,
    aes(
      y = factor(Organ, levels = rev(organs)),
      x = Value,
      fill = Organ
    )
  ) +
    geom_violin(
      scale = "width",
      colour = NA,
      linewidth = 0,
      alpha = 1,
      width = 0.95
    ) +
    geom_errorbarh(
      data = stat_summary_abc,
      aes(
        xmin = mean - sd,
        xmax = mean + sd,
        y = factor(Organ, levels = rev(organs))
      ),
      inherit.aes = FALSE,
      height = 0.12,
      color = "grey25",
      linewidth = 0.05
    ) +
    scale_fill_manual(values = organ_colors_now) +
    theme_minimal(base_family = FONT_FAMILY, base_size = FS_AXIS_TEXT) +
    theme(
      legend.position = "none",
      plot.margin = margin(0, 2, 0, 0, unit = "pt"),
      axis.title = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.line.x = element_blank(),
      panel.grid = element_blank()
    ) +
    coord_cartesian(
      xlim = c(
        min(df_violin$Value, na.rm = TRUE),
        max(df_violin$Value, na.rm = TRUE)
      )
    )

  violin_grob <- ggplotGrob(p_violin)

  cor_col_panel <- function(data, mapping, ...) {

    x <- eval_data_col(data, mapping$x)
    y <- eval_data_col(data, mapping$y)

    r <- cor(x, y, use = "pairwise.complete.obs")

    fill <- col_fun(r)

    ggplot(data = data, mapping = mapping) +
      annotate(
        "rect",
        xmin = -Inf, xmax = Inf,
        ymin = -Inf, ymax = Inf,
        fill = fill,
        color = "grey30",
        linewidth = 0.40
      ) +
      coord_fixed(
        xlim = c(-1, 1),
        ylim = c(-1, 1)
      ) +
      theme_void(base_family = FONT_FAMILY) +
      theme(
        panel.border = element_rect(
          colour = "grey35",
          fill = NA,
          linewidth = 0.05
        ),
        plot.margin = margin(0, 0, 0, 0, unit = "pt")
      )
  }

  scatter_nostick <- function(data, mapping, ...) {
    ggplot(data = data, mapping = mapping) +
      geom_point(
        alpha = 0.55,
        size = 0.42,
        color = "#e8b0c0"
      ) +
      geom_smooth(
        method = "lm",
        se = FALSE,
        color = "#d53f6c",
        linewidth = 0.15
      ) +
      theme_minimal(
        base_family = FONT_FAMILY,
        base_size = FS_AXIS_TEXT
      ) +
      theme(
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        panel.border = element_rect(
          color = "grey35",
          fill = NA,
          linewidth = 0.05
        ),
        strip.background = element_blank(),
        strip.text = element_blank(),
        panel.grid = element_blank(),
        plot.margin = margin(0, 0, 0, 0, unit = "pt")
      )
  }

  kde_nostick <- function(data, mapping, ...) {
    ggplot(data = data, mapping = mapping) +
      geom_density(
        fill = "#a9c29e",
        alpha = 0.55,
        linewidth = 0.08
      ) +
      theme_minimal(
        base_family = FONT_FAMILY,
        base_size = FS_AXIS_TEXT
      ) +
      theme(
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        panel.border = element_rect(
          color = "grey35",
          fill = NA,
          linewidth = 0.05
        ),
        strip.background = element_blank(),
        strip.text = element_blank(),
        panel.grid = element_blank(),
        plot.margin = margin(-0.55, -0.55, -0.55, -0.55, unit = "pt")
      )
  }

  p_main <- ggpairs(
    numeric_df,
    upper = list(continuous = cor_col_panel),
    lower = list(continuous = scatter_nostick),
    diag  = list(continuous = kde_nostick),
    axisLabels = "none"
  ) +
    theme(
      strip.background = element_blank(),
      strip.text = element_blank(),
      panel.spacing = unit(0, "pt"),
      plot.margin = margin(0, 0, 0, 0, unit = "pt")
    )

  for (ii in 1:p_main$nrow) {
    for (jj in 1:p_main$ncol) {
      p_main[ii, jj] <- p_main[ii, jj] +
        theme(
          axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          strip.background = element_blank(),
          strip.text = element_blank(),
          panel.grid = element_blank(),
          panel.spacing = unit(0, "pt"),
          plot.margin = margin(0, 0, 0, 0, unit = "pt")
        )
    }
  }

  main_grob <- GGally::ggmatrix_gtable(p_main)

  annot_df_top <- data.frame(
    x = seq_along(organs),
    y = 1,
    organ = factor(organs, levels = organs)
  )

  p_annot_top <- ggplot(
    annot_df_top,
    aes(x = x, y = 1, fill = organ)
  ) +
    geom_tile(
      color = "black",
      linewidth = 0.07
    ) +
    scale_fill_manual(values = organ_colors_now) +
    scale_x_continuous(
      expand = c(0, 0),
      limits = c(0.5, length(organs) + 0.5)
    ) +
    theme_void() +
    theme(
      legend.position = "none",
      plot.margin = margin(0, 0, 0, 0)
    )

  annot_grob_top <- ggplotGrob(p_annot_top)

  annot_df_right <- data.frame(
    y = length(organs):1,
    x = 1,
    organ = factor(organs, levels = organs)
  )

  p_annot_right <- ggplot(
    annot_df_right,
    aes(x = 1, y = y, fill = organ)
  ) +
    geom_tile(
      color = "black",
      linewidth = LINE_FINE
    ) +
    scale_fill_manual(values = organ_colors_now) +
    scale_y_continuous(
      expand = c(0, 0),
      limits = c(0.5, length(organs) + 0.5)
    ) +
    theme_void() +
    theme(
      legend.position = "none",
      plot.margin = margin(0, 0, 0, 0)
    )

  annot_grob_right <- ggplotGrob(p_annot_right)

  final_grob <- arrangeGrob(
    violin_grob,
    annot_grob_top,
    main_grob,
    annot_grob_right,
    layout_matrix = rbind(
      c(NA, 2, 2, NA),
      c(1,  3, 3, 4)
    ),
    widths = unit(
      c(1.35, 8.00, 8.00, 0.55),
      "null"
    ),
    heights = unit(
      c(0.42, 10.0),
      "null"
    )
  )

  p_final <- ggplotify::as.ggplot(final_grob)

  p_final
}

p_a <- make_cis_mashr_panel(
  A_FILE,
  "Cis-eQTL"
)

p_b <- make_cis_mashr_panel(
  B_FILE,
  "Cis-sQTL"
)

p_c <- make_cis_mashr_panel(
  C_FILE,
  "Cis-3'aQTL"
)

legend_tissue_df <- data.frame(
  Tissue = factor(
    names(tissue_colors),
    levels = names(tissue_colors)
  ),
  x = 1,
  y = 1
)

legend_tissue_source <- ggplot(
  legend_tissue_df,
  aes(
    x = x,
    y = y,
    fill = Tissue
  )
) +
  geom_point(
    shape = 22,
    size = 2.4,
    colour = NA
  ) +
  scale_fill_manual(
    values = tissue_colors,
    breaks = names(tissue_colors)
  ) +
  guides(
    fill = guide_legend(
      title = NULL,
      ncol = 1,
      byrow = TRUE,
      override.aes = list(
        shape = 22,
        size = 3.2
      )
    )
  ) +
  theme_void(
    base_family = FONT_FAMILY
  ) +
  theme(
    legend.position = "right",
    legend.text = element_text(
      family = FONT_FAMILY,
      size = FS_LEGEND,
      colour = "black"
    ),
    legend.key.width = unit(2.8, "mm"),
    legend.key.height = unit(1.6, "mm"),
    legend.spacing.y = unit(0, "mm"),
    legend.key.spacing.y = unit(0, "mm"),
    legend.margin = margin(0, 0, 0, 0)
  )

p_tissue_legend <- cowplot::get_legend(
  legend_tissue_source
)

abc_cor_legend_plot <- ggplot(
  data.frame(
    x = 1,
    y = seq(0, 1, length.out = 100),
    value = seq(0, 1, length.out = 100)
  ),
  aes(x = x, y = y, fill = value)
) +
  geom_tile() +
  scale_fill_gradientn(
    colours = c("white", "#d53f6c"),
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    name = NULL,
    guide = guide_colorbar(
      title = NULL,
      barwidth = unit(2.8, "mm"),
      barheight = unit(19, "mm"),
      ticks = TRUE,
      frame.colour = "black",
      frame.linewidth = LINE_FINE
    )
  ) +
  theme_void(base_family = FONT_FAMILY) +
  theme(
      legend.ticks = element_line(colour = "white", linewidth = 0.3),
      legend.axis.line = element_line(colour = NA),
    legend.position = "right",
    legend.title = element_blank(),
    legend.text = element_text(
      family = FONT_FAMILY,
      size = FS_LEGEND,
      colour = "black"
    ),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(0, 0, 0, 0)
  )

p_abc_cor_legend <- cowplot::get_legend(abc_cor_legend_plot)

p_abc_legends <- plot_grid(
  p_abc_cor_legend,
  p_tissue_legend,
  nrow = 1,
  rel_widths = c(0.34, 0.66),
  align = "h"
)

p_fig5a <- p_a
p_fig5b <- p_b
p_fig5c <- p_c
p_fig5_abc_legends <- p_abc_legends

save(
  p_fig5a,
  p_fig5b,
  p_fig5c,
  p_fig5_abc_legends,
  file = file.path(OBJECT_DIR, "Fig5abc.RData")
)
