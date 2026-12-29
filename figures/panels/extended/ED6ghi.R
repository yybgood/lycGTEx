options(scipen = 999)

library(tidyverse)
library(scales)
library(grid)
library(cowplot)

ROOT <- "."

DATA_DIR_EQTL <- "data/ext/ef6ghi.CMT_barplot/TRANSE"
DATA_DIR_SQTL <- "data/ext/ef6ghi.CMT_barplot/TRANSS"
DATA_DIR_3A   <- "data/ext/ef6ghi.CMT_barplot/TRANS3A"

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

tissue_order <- c(
  "spleen",
  "muscle",
  "liver",
  "brain",
  "intestine",
  "kidney",
  "gill",
  "skin",
  "heart",
  "malegonad",
  "femalegonad",
  "olfactoryepithelium"
)

qtype_colors <- c(
  "Cis-eQTL"   = "#377EB8",
  "Cis-sQTL"   = "#4DAF4A",
  "Cis-3'aQTL" = "#984EA3",
  "Not mediated" = "grey85"
)

theme_ng <- function() {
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
      axis.line = element_line(
        linewidth = LINE_AXIS,
        colour = "black"
      ),
      axis.ticks = element_line(
        linewidth = LINE_AXIS,
        colour = "black"
      ),
      panel.grid = element_blank(),
      plot.margin = margin(
        2, 3, 2, 2,
        unit = "pt"
      )
    )
}

build_cmt_barplot <- function(
    data_dir,
    trans_code,
    trans_label,
    ylab_text
) {

  all_trans_files <- list.files(
    path = data_dir,
    pattern = "\\.all\\.trans\\.txt$",
    full.names = TRUE
  )

  total_trans_df <- purrr::map_dfr(
    all_trans_files,
    function(file) {
      if (file.info(file)$size > 0) {
        read.table(
          file,
          header = FALSE,
          stringsAsFactors = FALSE
        )
      }
    }
  ) %>%
    select(
      trans_tissue = V1,
      trans_id = V2
    ) %>%
    mutate(
      trans_tissue = ifelse(
        trans_tissue == "splenic",
        "spleen",
        trans_tissue
      )
    ) %>%
    distinct(
      trans_tissue,
      trans_id
    ) %>%
    group_by(
      trans_tissue
    ) %>%
    summarise(
      total_all_trans = n(),
      .groups = "drop"
    )

  merged_pattern <- paste0(
    "\\.(cise|ciss|cis3a)_m_",
    trans_code,
    "\\.merged\\.txt$"
  )

  merged_files <- list.files(
    path = data_dir,
    pattern = merged_pattern,
    full.names = TRUE
  )

  merged_raw <- purrr::map_dfr(
    merged_files,
    function(file) {
      if (file.info(file)$size > 0) {
        read.table(
          file,
          header = FALSE,
          stringsAsFactors = FALSE
        )
      }
    }
  )

  colnames(merged_raw) <- c(
    "trans_tissue",
    "cis_tissue",
    "qtype",
    "trans_id"
  )

  merged_raw <- merged_raw %>%
    mutate(
      trans_tissue = ifelse(
        trans_tissue == "splenic",
        "spleen",
        trans_tissue
      ),
      cis_tissue = ifelse(
        cis_tissue == "splenic",
        "spleen",
        cis_tissue
      )
    )

qtype_map <- setNames(
  c(
    "Cis-eQTL",
    "Cis-sQTL",
    "Cis-3'aQTL"
  ),
  c(
    paste0("cise_m_", trans_code),
    paste0("ciss_m_", trans_code),
    paste0("cis3a_m_", trans_code)
  )
)

  plot_df <- merged_raw %>%
    distinct(
      trans_tissue,
      qtype,
      trans_id
    ) %>%
    group_by(
      trans_tissue,
      trans_id
    ) %>%
    mutate(
      weight = 1 / n_distinct(qtype)
    ) %>%
    group_by(
      trans_tissue,
      qtype
    ) %>%
    summarise(
      weighted_count = sum(weight),
      .groups = "drop"
    ) %>%
    left_join(
      total_trans_df,
      by = "trans_tissue"
    ) %>%
    mutate(
      prop = weighted_count / total_all_trans,
      qtype = factor(
        unname(qtype_map[qtype]),
        levels = c(
          "Cis-eQTL",
          "Cis-sQTL",
          "Cis-3'aQTL"
        )
      ),
      trans_tissue = factor(
        trans_tissue,
        levels = intersect(
          tissue_order,
          unique(merged_raw$trans_tissue)
        )
      )
    )

  remainder <- total_trans_df %>%
    left_join(plot_df %>% group_by(trans_tissue) %>%
      summarise(mediated = sum(prop), .groups = "drop"), by = "trans_tissue") %>%
    mutate(prop = pmax(0, 1 - coalesce(mediated, 0)), qtype = "Not mediated")
  plot_df <- bind_rows(
    plot_df %>% mutate(trans_tissue = as.character(trans_tissue), qtype = as.character(qtype)),
    remainder %>% select(trans_tissue, qtype, prop)
  ) %>% mutate(
    trans_tissue = factor(trans_tissue, levels = intersect(tissue_order, total_trans_df$trans_tissue)),
    qtype = factor(qtype, levels = names(qtype_colors))
  )

  ggplot(
    plot_df,
    aes(
      x = trans_tissue,
      y = prop,
      fill = qtype
    )
  ) +

    geom_col(
      position = position_stack(reverse = TRUE),
      width = 0.55,
      colour = "black",
      linewidth = 0.25
    ) +

    scale_y_continuous(
      labels = percent_format(
        accuracy = 1
      ),
      limits = c(
        0,
        1
      ),
      expand = c(
        0,
        0
      )
    ) +

    scale_fill_manual(
      values = qtype_colors,
      name = "Cis-QTL type"
    ) +

    labs(
      x = NULL,
      y = "Proportion",
      title = trans_label
    ) +

    theme_ng() +

    theme(
      axis.text.x = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TEXT,
        colour = "black",
        angle = 45,
        hjust = 1,
        vjust = 1,
        face = "plain"
      ),

      legend.position = "none",

      plot.title = element_text(family = FONT_FAMILY, size = FS_AXIS_TITLE, face = "plain", hjust = 0.5)
    )
}

p_extfig6g <- build_cmt_barplot(
  data_dir = DATA_DIR_EQTL,
  trans_code = "transe",
  trans_label = "trans-eQTL",
  ylab_text = "Proportion of total trans-eQTLs"
)

save(
  p_extfig6g,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig6g.RData"
  )
)

p_extfig6h <- build_cmt_barplot(
  data_dir = DATA_DIR_SQTL,
  trans_code = "transs",
  trans_label = "trans-sQTL",
  ylab_text = "Proportion of total trans-sQTLs"
)

save(
  p_extfig6h,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig6h.RData"
  )
)

p_extfig6i <- build_cmt_barplot(
  data_dir = DATA_DIR_3A,
  trans_code = "trans3a",
  trans_label = "trans-3'aQTL",
  ylab_text = "Proportion of total trans-3'aQTLs"
)

save(
  p_extfig6i,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig6i.RData"
  )
)

cmt_facet_df <- dplyr::bind_rows(
  dplyr::mutate(p_extfig6g$data, trans_class = "trans-eQTL"),
  dplyr::mutate(p_extfig6h$data, trans_class = "trans-sQTL"),
  dplyr::mutate(p_extfig6i$data, trans_class = "trans-3'aQTL")
)
cmt_facet_df$trans_class <- factor(cmt_facet_df$trans_class,
  levels = c("trans-eQTL", "trans-sQTL", "trans-3'aQTL"))
p_extfig6g_faceted <- (p_extfig6g %+% cmt_facet_df) +
  facet_wrap(~trans_class, nrow = 1) +
  labs(title = NULL, y = "Proportion") +
  theme(
    strip.background = element_rect(fill = "white", colour = "black", linewidth = 0.3),
    strip.text = element_text(family = FONT_FAMILY, size = FS_AXIS_TITLE),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.3),
    axis.line = element_blank(),
    panel.spacing.x = grid::unit(2, "mm"),
    legend.position = "none"
  )
save(p_extfig6g_faceted, file = file.path(OBJECT_DIR, "ExtendedDataFig6g_faceted.RData"))

legend_df <- data.frame(
  x = factor(
    names(qtype_colors),
    levels = names(qtype_colors)
  ),
  y = 1
)

legend_source <- ggplot(
  legend_df,
  aes(
    x = x,
    y = y,
    fill = x
  )
) +
  geom_col(
    width = 0.75
  ) +
  scale_fill_manual(
    values = qtype_colors,
    breaks = names(qtype_colors),
    name = NULL,
    drop = FALSE
  ) +
  guides(
    fill = guide_legend(
      title = NULL,
      ncol = 1,
      byrow = TRUE
    )
  ) +
  theme_void(
    base_family = FONT_FAMILY
  ) +
  theme(
    legend.position = "right",
    legend.direction = "vertical",
    legend.spacing.y = unit(0, "mm"),
    legend.key.spacing.y = unit(0.3, "mm"),
    legend.justification = "center",
    legend.text = element_text(
      family = FONT_FAMILY,
      size = FS_LEGEND,
      colour = "black"
    ),
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    legend.key = element_blank(),
    legend.key.height = unit(
      2.4,
      "mm"
    ),
    legend.key.width = unit(
      3.6,
      "mm"
    ),
    legend.spacing.x = unit(
      0.8,
      "mm"
    ),
    legend.margin = margin(
      0, 0, 0, 0
    ),
    legend.box.margin = margin(
      0, 0, 0, 0
    )
  )

p_extfig6ghi_legend <- cowplot::get_legend(
  legend_source
)

save(
  p_extfig6ghi_legend,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig6ghi_legend.RData"
  )
)
