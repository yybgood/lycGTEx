options(scipen = 999)

library(ggplot2)
library(dplyr)
library(grid)
library(cowplot)

ROOT <- "."

SQTL_DIR <- "data/lycgtexplot/mashr_afc/leafcutterSqtl_shared_groups/leafcutterSqtl_shared_plots_raw_afc_tpmexpr"

SQTL_MEAN_FILE <- file.path(
  SQTL_DIR,
  "Total_sQTL_Raw_aFC_Mean_Correlation_Summary.txt"
)

  "Total_sQTL_Raw_aFC_Median_Correlation_Summary.txt"

A3_DIR <- "data/lycgtexplot/mashr_afc/3utr_shared_groups/3utr_shared_plots_raw_afc_tpmexpr"

A3_MEAN_FILE <- file.path(
  A3_DIR,
  "Total_3UTR_Raw_aFC_Mean_Correlation_Summary.txt"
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

LINE_AXIS <- 0.18
LINE_DATA <- 0.26
LINE_FINE <- 0.06

MINI_POINT_SIZE <- 0.3

color_palette <- c(
  "negative_positive_afc"  = "#C02E26",
  "negative_negative_afc"  = "#FF3B30",
  "positive_positive_afc"  = "#2F55C7",
  "positive_negative_afc"  = "#4582FF",
  "uncertain_positive_afc" = "#666666",
  "uncertain_negative_afc" = "#B0B0B0"
)

make_mini_grob <- function(
    border_color,
    slope_type
) {

  set.seed(42)

  x_vals <- seq(
    -1.5,
    1.5,
    length.out = 16
  )

  if (slope_type == "pos") {

    y_vals <- x_vals +
      rnorm(
        16,
        mean = 0,
        sd = 0.12
      )

    line_slope <- 1

  } else if (slope_type == "neg") {

    y_vals <- -x_vals +
      rnorm(
        16,
        mean = 0,
        sd = 0.12
      )

    line_slope <- -1

  } else {

    y_vals <- rnorm(
      16,
      mean = 0,
      sd = 0.25
    )

    line_slope <- 0
  }

  df_mini <- data.frame(
    x = x_vals,
    y = y_vals
  )

  p_sub <- ggplot(
    df_mini,
    aes(
      x = x,
      y = y
    )
  ) +
    geom_abline(
      intercept = 0,
      slope = line_slope,
      colour = "grey30",
      linewidth = 0.10
    ) +
    geom_point(
      size = MINI_POINT_SIZE,
      stroke = 0,
      colour = "black"
    ) +
    scale_x_continuous(
      limits = c(-2.2, 2.2),
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      limits = c(-2.2, 2.2),
      expand = c(0, 0)
    ) +
    labs(
      x = "expr",
      y = "aFC"
    ) +
    theme_minimal(
      base_family = FONT_FAMILY,
      base_size = FS_AXIS_TEXT
    ) +
    theme(
      axis.title.x = element_text(
        family = FONT_FAMILY,
        size = 4.5,
        colour = "black",
        margin = margin(t = 0.5)
      ),
      axis.title.y = element_text(
        family = FONT_FAMILY,
        size = 4.5,
        colour = "black",
        margin = margin(r = 0.5)
      ),
      axis.line = element_line(
        colour = "black",
        linewidth = LINE_FINE
      ),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      panel.background = element_rect(
        fill = "white",
        colour = NA
      ),
      plot.background = element_rect(
        fill = "white",
        colour = border_color,
        linewidth = 0.35
      ),
      panel.border = element_blank(),
      plot.margin = margin(
        1.5, 1.5, 1.5, 1.5,
        unit = "pt"
      )
    )

  ggplotGrob(
    p_sub
  )
}

read_afc_summary <- function(file) {

  x <- read.table(
    file,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    quote = "",
    check.names = FALSE
  )

  colnames(x) <- tolower(
    colnames(x)
  )

if (
  !"afc" %in% colnames(x)
) {

  if (
    "mean_afc" %in% colnames(x)
  ) {

    colnames(x)[
      colnames(x) == "mean_afc"
    ] <- "afc"

  } else {

    stop(
      "No afc / mean_afc column in: ",
      basename(file)
    )
  }
}

  if (
    !"rho" %in% colnames(x)
  ) {
    stop(
      "No rho column in: ",
      basename(file)
    )
  }

  x %>%
    mutate(
      rho = as.numeric(rho),
      afc = as.numeric(afc)
    ) %>%
    filter(
      !is.na(rho),
      !is.na(afc)
    )
}

sqtl_mean <- read_afc_summary(
  SQTL_MEAN_FILE
)

a3_mean <- read_afc_summary(
  A3_MEAN_FILE
)

tissues_needed <- c(
  "liver",
  "muscle",
  "splenic",
  "intestine",
  "kidney",
  "brain",
  "skin",
  "gill"
)

select_all8 <- function(dat) {

  possible_cols <- c(
    "valid_tissues",
    "tissues",
    "tissue"
  )

  tissue_col <- possible_cols[
    possible_cols %in%
      colnames(dat)
  ][1]

  if (
    is.na(tissue_col)
  ) {
    stop(
      "Cannot find tissue-membership column. Expected one of: ",
      paste(
        possible_cols,
        collapse = ", "
      )
    )
  }

  keep <- vapply(
    dat[[tissue_col]],
    function(x) {

      if (
        is.na(x) ||
          x == ""
      ) {
        return(FALSE)
      }

      ts <- trimws(
        unlist(
          strsplit(
            x,
            ";",
            fixed = TRUE
          )
        )
      )

      all(
        tissues_needed %in% ts
      ) &&
        length(
          unique(ts)
        ) == 8
    },
    logical(1)
  )

  dat[
    keep,
    ,
    drop = FALSE
  ]
}

sqtl_mean_all8 <- select_all8(
  sqtl_mean
)

a3_mean_all8 <- select_all8(
  a3_mean
)

plot_afc_summary <- function(
    df_data,
    y_label
) {

  rho_threshold <- 0.3

  df_processed <- df_data %>%
    mutate(
      correlation_direction = case_when(
        rho > rho_threshold  ~ "positive",
        rho < -rho_threshold ~ "negative",
        TRUE                 ~ "uncertain"
      ),
      afc_status = ifelse(
        afc >= 0,
        "positive_afc",
        "negative_afc"
      ),
      correlation_direction = factor(
        correlation_direction,
        levels = c(
          "negative",
          "positive",
          "uncertain"
        )
      ),
      fill_group = factor(
        paste(
          correlation_direction,
          afc_status,
          sep = "_"
        ),
        levels = c(
          "negative_positive_afc",
          "negative_negative_afc",
          "positive_positive_afc",
          "positive_negative_afc",
          "uncertain_positive_afc",
          "uncertain_negative_afc"
        )
      )
    )

  plot_data_summary <- df_processed %>%
    group_by(
      correlation_direction,
      afc_status,
      fill_group
    ) %>%
    summarise(
      count = n(),
      .groups = "drop"
    )

  get_cnt <- function(grp) {

    val <- plot_data_summary %>%
      filter(
        fill_group == grp
      ) %>%
      pull(count)

    if (
      length(val) == 0
    ) {
      0
    } else {
      val
    }
  }

  c_neg_bot <- get_cnt(
    "negative_negative_afc"
  )
  c_neg_top <- get_cnt(
    "negative_positive_afc"
  )

  c_pos_bot <- get_cnt(
    "positive_negative_afc"
  )
  c_pos_top <- get_cnt(
    "positive_positive_afc"
  )

  c_unc_bot <- get_cnt(
    "uncertain_negative_afc"
  )
  c_unc_top <- get_cnt(
    "uncertain_positive_afc"
  )

  y_max <- max(
    c_neg_bot + c_neg_top,
    c_pos_bot + c_pos_top,
    c_unc_bot + c_unc_top
  )

  if (
    y_max == 0
  ) {
    stop(
      "No all-8-tissue records available."
    )
  }

  center_neg_top <- c_neg_bot +
    c_neg_top / 2
  center_neg_bot <- c_neg_bot / 2

  center_pos_top <- c_pos_bot +
    c_pos_top / 2
  center_pos_bot <- c_pos_bot / 2

  center_unc_top <- c_unc_bot +
    c_unc_top / 2
  center_unc_bot <- c_unc_bot / 2

  grob_p1 <- make_mini_grob(
    "#C02E26",
    "neg"
  )
  grob_p2 <- make_mini_grob(
    "#FF3B30",
    "pos"
  )
  grob_p3 <- make_mini_grob(
    "#2F55C7",
    "pos"
  )
  grob_p4 <- make_mini_grob(
    "#4582FF",
    "neg"
  )
  grob_p5 <- make_mini_grob(
    "#666666",
    "flat"
  )
  grob_p6 <- make_mini_grob(
    "#B0B0B0",
    "flat"
  )

  box_width <- 0.52
  box_height <- y_max * 0.16

  x1_start <- 1.22
  x1_end <- x1_start + box_width

  x2_start <- 2.22
  x2_end <- x2_start + box_width

  x3_start <- 3.22
  x3_end <- x3_start + box_width

  ggplot(
    plot_data_summary,
    aes(
      x = correlation_direction,
      y = count,
      fill = fill_group
    )
  ) +
    geom_col(
      width = 0.40,
      colour = NA
    ) +
    geom_text(
      aes(
        label = count
      ),
      position = position_stack(
        vjust = 0.5
      ),
      family = FONT_FAMILY,
      colour = "black",
      size = FS_ANNOT / ggplot2::.pt,
      fontface = "plain"
    ) +
    scale_fill_manual(
      values = color_palette
    ) +
    scale_x_discrete(
      expand = expansion(
        add = c(
          0.45,
          0.80
        )
      )
    ) +
    scale_y_continuous(
      expand = expansion(
        mult = c(
          0,
          0.08
        )
      ),
      limits = c(
        0,
        y_max * 1.08
      )
    ) +
    labs(
      x = "Correlation direction",
      y = "Count",
      title = y_label
    ) +
    theme_classic(
      base_family = FONT_FAMILY,
      base_size = FS_AXIS_TEXT
    ) +
    theme(
      axis.line = element_line(
        colour = "black",
        linewidth = LINE_AXIS
      ),
      axis.ticks = element_line(
        colour = "black",
        linewidth = LINE_AXIS
      ),
      panel.grid = element_blank(),
      legend.position = "none",
      axis.text = element_text(
        family = FONT_FAMILY,
        colour = "black",
        size = FS_AXIS_TEXT,
        face = "plain"
      ),
      axis.title = element_text(
        family = FONT_FAMILY,
        colour = "black",
        size = FS_AXIS_TITLE,
        face = "plain"
      ),
      plot.title = element_text(family = FONT_FAMILY, size = FS_AXIS_TITLE, face = "plain", hjust = 0.5),
      plot.margin = margin(
        2, 2, 2, 2,
        unit = "pt"
      )
    ) +
    annotation_custom(
      grob = grob_p1,
      xmin = x1_start,
      xmax = x1_end,
      ymin = center_neg_top - box_height / 2,
      ymax = center_neg_top + box_height / 2
    ) +
    annotation_custom(
      grob = grob_p2,
      xmin = x1_start,
      xmax = x1_end,
      ymin = center_neg_bot - box_height / 2,
      ymax = center_neg_bot + box_height / 2
    ) +
    annotation_custom(
      grob = grob_p3,
      xmin = x2_start,
      xmax = x2_end,
      ymin = center_pos_top - box_height / 2,
      ymax = center_pos_top + box_height / 2
    ) +
    annotation_custom(
      grob = grob_p4,
      xmin = x2_start,
      xmax = x2_end,
      ymin = center_pos_bot - box_height / 2,
      ymax = center_pos_bot + box_height / 2
    ) +
    annotation_custom(
      grob = grob_p5,
      xmin = x3_start,
      xmax = x3_end,
      ymin = center_unc_top - box_height / 2,
      ymax = center_unc_top + box_height / 2
    ) +
    annotation_custom(
      grob = grob_p6,
      xmin = x3_start,
      xmax = x3_end,
      ymin = center_unc_bot - box_height / 2,
      ymax = center_unc_bot + box_height / 2
    )
}

p_extfig8e <- plot_afc_summary(
  sqtl_mean_all8,
  "Cis-sQTL"
)

save(
  p_extfig8e,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig8e.RData"
  )
)

p_extfig8f <- plot_afc_summary(
  a3_mean_all8,
  "Cis-3'aQTL"
)

save(
  p_extfig8f,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig8f.RData"
  )
)

save(
  sqtl_mean_all8,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig8e_sourceData.RData"
  )
)

save(
  a3_mean_all8,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig8f_sourceData.RData"
  )
)
