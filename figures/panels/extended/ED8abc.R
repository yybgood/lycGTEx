options(scipen = 999)

library(readr)
library(dplyr)
library(tidyr)
library(Hmisc)
library(GGally)
library(ggplot2)
library(scales)
library(cowplot)
library(gridExtra)
library(grid)
library(RColorBrewer)
library(ggplotify)
library(ragg)

ROOT <- "."

DATA_DIR <- "data/figures/mashr_heatmaps"

TRANS_3A_FILE <- file.path(
  DATA_DIR,
  "11.marshR_heatmapplot_trans.3utr.txt"
)

TRANS_EQTL_FILE <- file.path(
  DATA_DIR,
  "11.marshR_heatmapplot_trans.eqtl.txt"
)

TRANS_SQTL_FILE <- file.path(
  DATA_DIR,
  "11.marshR_heatmapplot_trans.sqtl.txt"
)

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
FS_PANEL      <- 9

LINE_AXIS   <- 0.18
LINE_DATA   <- 0.26
LINE_BORDER <- 0.12
LINE_FINE   <- 0.06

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

make_trans_mashr_panel <- function(
    file,
    qtl_label
) {

  df <- readr::read_table(
    file,
    show_col_types = FALSE
  )

  df_org <- df[, 2:ncol(df), drop = FALSE]

  df_org <- df_org[
    rowSums(
      !is.na(df_org)
    ) > 1,
    ,
    drop = FALSE
  ]

  numeric_df <- data.frame(
    lapply(
      df_org,
      function(x) {
        as.numeric(
          as.character(x)
        )
      }
    ),
    check.names = FALSE
  )

  raw_names <- colnames(
    numeric_df
  )

  mapped_names <- unname(
    TISSUE_MAP[
      tolower(
        trimws(raw_names)
      )
    ]
  )

  if (
    any(
      is.na(mapped_names)
    )
  ) {
    stop(
      paste0(
        "Unmatched tissue name(s) in ",
        basename(file),
        ": ",
        paste(
          raw_names[
            is.na(mapped_names)
          ],
          collapse = ", "
        )
      )
    )
  }

  colnames(
    numeric_df
  ) <- mapped_names

  cor_mat <- cor(
    numeric_df,
    method = "spearman",
    use = "pairwise.complete.obs"
  )

  cor_mat[
    is.na(cor_mat)
  ] <- 0

  cor_mat_01 <- (
    cor_mat + 1
  ) / 2

  d <- dist(
    1 - cor_mat_01
  )

  hc <- hclust(
    d,
    method = "complete"
  )

  numeric_df <- numeric_df[
    ,
    hc$order,
    drop = FALSE
  ]

  organs <- colnames(
    numeric_df
  )

  organ_colors_now <- TISSUE_COLORS[
    organs
  ]

  df_violin <- numeric_df %>%
    pivot_longer(
      cols = everything(),
      names_to = "Organ",
      values_to = "Value"
    )

  stat_summary_df <- df_violin %>%
    group_by(
      Organ
    ) %>%
    summarise(
      mean = mean(
        Value,
        na.rm = TRUE
      ),
      sd = sd(
        Value,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    arrange(
      match(
        Organ,
        organs
      )
    )

  p_violin <- ggplot(
    df_violin,
    aes(
      y = factor(
        Organ,
        levels = rev(organs)
      ),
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
      data = stat_summary_df,
      aes(
        xmin = mean - sd,
        xmax = mean + sd,
        y = factor(
          Organ,
          levels = rev(organs)
        )
      ),
      inherit.aes = FALSE,
      height = 0.12,
      colour = "grey25",
      linewidth = LINE_FINE
    ) +
    scale_fill_manual(
      values = organ_colors_now
    ) +
    theme_minimal(
      base_family = FONT_FAMILY,
      base_size = FS_AXIS_TEXT
    ) +
    theme(
      legend.position = "none",
      plot.margin = margin(
        0, 2, 0, 0,
        unit = "pt"
      ),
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
        min(
          df_violin$Value,
          na.rm = TRUE
        ),
        max(
          df_violin$Value,
          na.rm = TRUE
        )
      )
    )

  violin_grob <- ggplotGrob(
    p_violin
  )

  col_fun <- scales::col_numeric(
    palette = c(
      "white",
      "#d53f6c"
    ),
    domain = c(
      0.5,
      1
    )
  )

  cor_col_panel <- function(
      data,
      mapping,
      ...
  ) {

    x <- eval_data_col(
      data,
      mapping$x
    )

    y <- eval_data_col(
      data,
      mapping$y
    )

    r <- suppressWarnings(
      cor(
        x,
        y,
        use = "pairwise.complete.obs"
      )
    )

    p <- suppressWarnings(
      cor.test(
        x,
        y
      )$p.value
    )

    r_trans <- (
      r + 1
    ) / 2

    stars <- ifelse(
      p < 0.001 &&
        abs(r) > 0.6,
      "***",
      ifelse(
        p < 0.01 &&
          abs(r) > 0.4,
        "**",
        ifelse(
          p < 0.05 &&
            abs(r) > 0.3,
          "*",
          ""
        )
      )
    )

    r_clamped <- ifelse(
      r_trans < 0.5,
      0.5,
      r_trans
    )

    fill_now <- col_fun(
      r_clamped
    )

    ggplot(
      data = data,
      mapping = mapping
    ) +
      annotate(
        "rect",
        xmin = -Inf,
        xmax = Inf,
        ymin = -Inf,
        ymax = Inf,
        fill = fill_now,
        colour = "grey35",
        linewidth = LINE_FINE
      ) +
      annotate(
        "text",
        x = 0,
        y = -0.30,
        label = stars,
        size = 3.6,
        fontface = "plain",
        family = FONT_FAMILY
      ) +
      coord_fixed(
        xlim = c(
          -1,
          1
        ),
        ylim = c(
          -1,
          1
        )
      ) +
      theme_void(
        base_family = FONT_FAMILY
      ) +
      theme(
        panel.border = element_rect(
          colour = "grey35",
          fill = NA,
          linewidth = LINE_FINE
        ),
        strip.background = element_blank(),
        strip.text = element_blank(),
        plot.margin = margin(
          0, 0, 0, 0,
          unit = "pt"
        )
      )
  }

  scatter_nostick <- function(
      data,
      mapping,
      ...
  ) {

    ggplot(
      data = data,
      mapping = mapping
    ) +
      geom_point(
        alpha = 0.55,
        size = 0.42,
        colour = "#e8b0c0"
      ) +
      geom_smooth(
        method = "lm",
        se = FALSE,
        colour = "#d53f6c",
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
          colour = "grey35",
          fill = NA,
          linewidth = LINE_FINE
        ),
        strip.background = element_blank(),
        strip.text = element_blank(),
        panel.grid = element_blank(),
        plot.margin = margin(
          0, 0, 0, 0,
          unit = "pt"
        )
      )
  }

  kde_nostick <- function(
      data,
      mapping,
      ...
  ) {

    ggplot(
      data = data,
      mapping = mapping
    ) +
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
          colour = "grey35",
          fill = NA,
          linewidth = LINE_FINE
        ),
        strip.background = element_blank(),
        strip.text = element_blank(),
        panel.grid = element_blank(),
        plot.margin = margin(
          -0.55,
          -0.55,
          -0.55,
          -0.55,
          unit = "pt"
        )
      )
  }

  p_main <- ggpairs(
    numeric_df,
    upper = list(
      continuous = cor_col_panel
    ),
    lower = list(
      continuous = scatter_nostick
    ),
    diag = list(
      continuous = kde_nostick
    ),
    axisLabels = "none"
  ) +
    theme(
      strip.background = element_blank(),
      strip.text = element_blank(),
      panel.spacing = unit(
        0,
        "pt"
      ),
      plot.margin = margin(
        0, 0, 0, 0,
        unit = "pt"
      )
    )

  for (
    ii in 1:p_main$nrow
  ) {
    for (
      jj in 1:p_main$ncol
    ) {
      p_main[
        ii,
        jj
      ] <- p_main[
        ii,
        jj
      ] +
        theme(
          axis.title.x = element_blank(),
          axis.title.y = element_blank(),
          strip.background = element_blank(),
          strip.text = element_blank(),
          panel.grid = element_blank(),
          panel.spacing = unit(
            0,
            "pt"
          ),
          plot.margin = margin(
            0, 0, 0, 0,
            unit = "pt"
          )
        )
    }
  }

  main_grob <- GGally::ggmatrix_gtable(
    p_main
  )

  annot_df_top <- data.frame(
    x = seq_along(
      organs
    ),
    y = 1,
    organ = factor(
      organs,
      levels = organs
    )
  )

  p_annot_top <- ggplot(
    annot_df_top,
    aes(
      x = x,
      y = 1,
      fill = organ
    )
  ) +
    geom_tile(
      colour = "black",
      linewidth = 0.07
    ) +
    scale_fill_manual(
      values = organ_colors_now
    ) +
    scale_x_continuous(
      expand = c(
        0,
        0
      ),
      limits = c(
        0.5,
        length(organs) + 0.5
      )
    ) +
    theme_void() +
    theme(
      legend.position = "none",
      plot.margin = margin(
        0, 0, 0, 0
      )
    )

  annot_grob_top <- ggplotGrob(
    p_annot_top
  )

  annot_df_right <- data.frame(
    y = length(organs):1,
    x = 1,
    organ = factor(
      organs,
      levels = organs
    )
  )

  p_annot_right <- ggplot(
    annot_df_right,
    aes(
      x = 1,
      y = y,
      fill = organ
    )
  ) +
    geom_tile(
      colour = "black",
      linewidth = LINE_FINE
    ) +
    scale_fill_manual(
      values = organ_colors_now
    ) +
    scale_y_continuous(
      expand = c(
        0,
        0
      ),
      limits = c(
        0.5,
        length(organs) + 0.5
      )
    ) +
    theme_void() +
    theme(
      legend.position = "none",
      plot.margin = margin(
        0, 0, 0, 0
      )
    )

  annot_grob_right <- ggplotGrob(
    p_annot_right
  )

  final_grob <- arrangeGrob(
    violin_grob,
    annot_grob_top,
    main_grob,
    annot_grob_right,
    layout_matrix = rbind(
      c(
        NA,
        2,
        2,
        NA
      ),
      c(
        1,
        3,
        3,
        4
      )
    ),
    widths = unit(
      c(
        1.35,
        8.00,
        8.00,
        0.55
      ),
      "null"
    ),
    heights = unit(
      c(
        0.42,
        10.0
      ),
      "null"
    )
  )

  p_final <- ggplotify::as.ggplot(
    final_grob
  )

  p_cor_legend <- ggplot(
    data.frame(
      x = 1,
      y = seq(
        0.5,
        1,
        length.out = 100
      ),
      value = seq(
        0.5,
        1,
        length.out = 100
      )
    ),
    aes(
      x = x,
      y = y,
      fill = value
    )
  ) +
    geom_tile() +
    scale_fill_gradientn(
      colours = c(
        "white",
        "#d53f6c"
      ),
      limits = c(
        0.5,
        1
      ),
      breaks = seq(
        0.5,
        1,
        0.1
      ),
      name = NULL,
      guide = guide_colorbar(
        title = NULL,
        barwidth = unit(
          2.8,
          "mm"
        ),
        barheight = unit(
          19,
          "mm"
        ),
        ticks = TRUE,
        frame.colour = "black",
        frame.linewidth = LINE_FINE
      )
    ) +
    theme_void(
      base_family = FONT_FAMILY
    ) +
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
      legend.margin = margin(
        0, 0, 0, 0
      ),
      plot.margin = margin(
        0, 0, 0, 0
      )
    )

  cor_legend <- cowplot::get_legend(
    p_cor_legend
  )

  list(
    panel = p_final,
    cor_legend = cor_legend,
    order = organs,
    qtl_label = qtl_label
  )
}

res_trans_eqtl <- make_trans_mashr_panel(
  TRANS_EQTL_FILE,
  "Trans-eQTL"
)

res_trans_sqtl <- make_trans_mashr_panel(
  TRANS_SQTL_FILE,
  "Trans-sQTL"
)

res_trans_3a <- make_trans_mashr_panel(
  TRANS_3A_FILE,
  "Trans-3'aQTL"
)

legend_tissue_df <- data.frame(
  Tissue = factor(
    names(
      TISSUE_COLORS
    ),
    levels = names(
      TISSUE_COLORS
    )
  ),
  x = 1,
  y = rev(
    seq_along(
      TISSUE_COLORS
    )
  )
)

p_tissue_legend_source <- ggplot(legend_tissue_df, aes(x=1, y=1, colour=Tissue)) +
  geom_point(shape=15, size=2.4) +
  scale_colour_manual(values=TISSUE_COLORS, breaks=names(TISSUE_COLORS), drop=FALSE) +
  guides(colour=guide_legend(title=NULL, ncol=1,
    override.aes=list(shape=15, size=2.4))) +
  theme_void(base_family=FONT_FAMILY) +
  theme(legend.position="right", legend.text=element_text(size=FS_LEGEND),
    legend.key.width=unit(2.8,"mm"), legend.key.height=unit(2.8,"mm"),
    legend.key.spacing.y=unit(0,"mm"), legend.spacing.y=unit(0,"mm"),
    legend.margin=margin(0,0,0,0))
p_tissue_legend <- cowplot::get_legend(p_tissue_legend_source)

p_extfig8a <- res_trans_eqtl$panel
p_extfig8a_cor_legend <- res_trans_eqtl$cor_legend

save(
  p_extfig8a,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig8a.RData"
  )
)

save(
  p_extfig8a_cor_legend,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig8a_cor_legend.RData"
  )
)

p_extfig8b <- res_trans_sqtl$panel
p_extfig8b_cor_legend <- res_trans_sqtl$cor_legend

save(
  p_extfig8b,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig8b.RData"
  )
)

save(
  p_extfig8b_cor_legend,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig8b_cor_legend.RData"
  )
)

p_extfig8c <- res_trans_3a$panel
p_extfig8c_cor_legend <- res_trans_3a$cor_legend

save(
  p_extfig8c,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig8c.RData"
  )
)

save(
  p_extfig8c_cor_legend,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig8c_cor_legend.RData"
  )
)

p_trans_mashr_tissue_legend <- p_tissue_legend

save(
  p_trans_mashr_tissue_legend,
  file = file.path(
    OBJECT_DIR,
    "TransMashr_8tissue_legend.RData"
  )
)
