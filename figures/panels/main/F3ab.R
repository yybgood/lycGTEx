ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig3_common.R"))

DIR_A <- file.path(ROOT, "data", "lycgtexplot", "variant_enrichment")
DIR_B <- file.path(ROOT, "data", "lycgtexplot", "atac_enrichment", "atacrnrichout", "renew")

tissues_a <- c(
  "splenic",
  "muscle",
  "liver",
  "brain",
  "intestine",
  "kidney"
)

qtltype_a <- c(
  "3utr",
  "leafcutterSqtl",
  "PCGsAndLncRNAalleqtl"
)

type_map_a <- c(
  "3utr" = "Cis-3'aQTL",
  "leafcutterSqtl" = "Cis-sQTL",
  "PCGsAndLncRNAalleqtl" = "Cis-eQTL"
)

t_map_a <- c(
  "splenic" = "Spleen",
  "muscle" = "Muscle",
  "liver" = "Liver",
  "brain" = "Brain",
  "intestine" = "Intestine",
  "kidney" = "Kidney"
)

all_list_a <- list()

for (qt in qtltype_a) {

  res_a <- fread(
    file.path(
      DIR_A,
      paste0(qt, ".result.txt")
    )
  )

  colnames(res_a)[1] <- "atactype"

  res_a$atactype <- res_a$atactype %>%
    gsub("_d$", "", .) %>%
    gsub("_", " ", .) %>%
    gsub("\\s+variant$", "", .) %>%
    tools::toTitleCase()

  replace_labels_a <- c(
    "5 Prime UTR Premature Start Codon Gain" =
      "5 Prime UTR Premature\nStart Codon Gain",
    "Disruptive Inframe Deletion" =
      "Disruptive Inframe\nDeletion",
    "Disruptive Inframe Insertion" =
      "Disruptive Inframe\nInsertion",
    "Conservative Inframe Deletion" =
      "Conservative Inframe\nDeletion",
    "Conservative Inframe Insertion" =
      "Conservative Inframe\nInsertion"
  )

  res_a$atactype <- recode(
    res_a$atactype,
    !!!replace_labels_a
  )

  cols_a <- colnames(res_a)
  tissue_names_a <- cols_a[
    seq(
      2,
      length(cols_a),
      by = 3
    )
  ]

  tmp_list_a <- list()

  for (ii in seq_along(tissue_names_a)) {

    tissue_a <- tissue_names_a[ii]

    col_mean_a <- cols_a[2 + (ii - 1) * 3]

    tmp_a <- data.frame(
      atactype = res_a$atactype,
      Tissue = t_map_a[tissue_a],
      mean = res_a[[col_mean_a]],
      qtl = type_map_a[qt]
    )

    tmp_a <- tmp_a[
      is.finite(tmp_a$mean),
    ]

    tmp_list_a[[ii]] <- tmp_a
  }

  df_a <- rbindlist(tmp_list_a)

  ext_a <- fread(
    file.path(
      DIR_A,
      paste0(qt, ".prop.txt")
    )
  )

  colnames(ext_a) <- c(
    "tissue",
    "atactype",
    "count1",
    "total",
    "prop"
  )

  ext_a$atactype <- ext_a$atactype %>%
    gsub("_d$", "", .) %>%
    gsub("_", " ", .) %>%
    gsub("\\s+variant$", "", .) %>%
    tools::toTitleCase()

  ext_a$atactype <- recode(
    ext_a$atactype,
    !!!replace_labels_a
  )

  ext_a[, prop := {
    x <- trimws(as.character(prop))
    fifelse(
      grepl("%", x),
      as.numeric(sub("%", "", x)) / 100,
      as.numeric(x)
    )
  }]

  ext_a$Tissue <- t_map_a[ext_a$tissue]
  ext_a$qtl <- type_map_a[qt]

  df_a <- df_a %>%
    left_join(
      ext_a,
      by = c(
        "Tissue",
        "atactype",
        "qtl"
      )
    )

  all_list_a[[qt]] <- df_a
}

all_df_a <- rbindlist(all_list_a)

all_df_a <- all_df_a %>%
  mutate(
    Tissue = factor(
      Tissue,
      levels = t_map_a[tissues_a]
    ),
    qtl = factor(
      qtl,
      levels = QTL_LEVELS
    )
  )

sum_df_a <- all_df_a %>%
  group_by(
    atactype,
    qtl
  ) %>%
  summarise(
    mean_val = mean(mean, na.rm = TRUE),
    sd_val = sd(mean, na.rm = TRUE),
    lower = mean_val - sd_val,
    upper = mean_val + sd_val,
    prop_mean = mean(prop, na.rm = TRUE),
    prop_sd = sd(prop, na.rm = TRUE),
    prop_lower = prop_mean - prop_sd,
    prop_upper = prop_mean + prop_sd,
    n = sum(!is.na(mean)),
    .groups = "drop"
  ) %>%
  mutate(
    sd_val = ifelse(
      is.na(sd_val),
      0,
      sd_val
    ),
    prop_sd = ifelse(
      is.na(prop_sd),
      0,
      prop_sd
    )
  ) %>%
  group_by(atactype) %>%
  filter(!any(mean_val < -5)) %>%
  ungroup()

order_df_a <- sum_df_a %>%
  group_by(atactype) %>%
  summarise(
    order_score = mean(
      mean_val,
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  arrange(order_score)

sum_df_a$atactype <- factor(
  sum_df_a$atactype,
  levels = order_df_a$atactype
)

sum_df_a <- sum_df_a %>%
  mutate(
    type_id = as.numeric(atactype)
  )

bg_df_a <- sum_df_a %>%
  distinct(
    atactype,
    type_id
  ) %>%
  mutate(
    ymin = type_id - 0.5,
    ymax = type_id + 0.5,
    fill = ifelse(
      type_id %% 2 == 0,
      "grey95",
      "white"
    )
  )

p_a1 <- ggplot() +

  geom_rect(
    data = bg_df_a,
    aes(
      xmin = -Inf,
      xmax = Inf,
      ymin = ymin,
      ymax = ymax
    ),
    fill = bg_df_a$fill,
    inherit.aes = FALSE
  ) +

  geom_point(
    data = sum_df_a,
    aes(
      y = atactype,
      x = mean_val,
      colour = qtl,
      group = qtl
    ),
    position = position_dodge(
      width = 0.6
    ),
    size = 1.25
  ) +

  geom_errorbarh(
    data = sum_df_a,
    aes(
      y = atactype,
      xmin = lower,
      xmax = upper,
      colour = qtl,
      group = qtl
    ),
    position = position_dodge(
      width = 0.6
    ),
    height = 0.20,
    linewidth = LINE_DATA
  ) +

  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.30
  ) +

  scale_colour_manual(
    values = QTL_COLORS,
    breaks = QTL_LEVELS
  ) +

  scale_x_continuous(
    limits = c(NA, 5),
    breaks = c(
      -5,
      -2.5,
      0,
      2.5,
      5
    )
  ) +
  scale_y_discrete(
    limits = levels(sum_df_a$atactype),
    drop = FALSE,
    expand = expansion(add = c(0.6, 0.6))
  ) +

  labs(
    x = expression(log[2]~"(Odds ratio)"),
    y = NULL
  ) +

  theme_ng() +

  theme(
    plot.margin = margin(
      2, 2, 2, 2,
      unit = "pt"
    ),
    legend.position = "none"
  )

break_low_a  <- 0.001
break_high_a <- 0.005
xmax_a       <- 0.45

left_end_a   <- 0.30
right_start_a <- 0.36

transform_x_a <- function(x) {

  ifelse(
    x <= break_low_a,

    x / break_low_a * left_end_a,

    ifelse(
      x >= break_high_a,

      right_start_a +
        (x - break_high_a) /
        (xmax_a - break_high_a) *
        (1 - right_start_a),

      NA_real_
    )
  )
}
sum_df_a <- sum_df_a %>%
  mutate(
    prop_mean_plot  = transform_x_a(prop_mean),
    prop_lower_plot = transform_x_a(prop_lower),
    prop_upper_plot = transform_x_a(prop_upper)
  )

p_a2 <- ggplot() +

  geom_rect(
    data = bg_df_a,
    aes(
      xmin = -Inf,
      xmax = Inf,
      ymin = ymin,
      ymax = ymax
    ),
    fill = bg_df_a$fill,
    inherit.aes = FALSE
  ) +

  geom_col(
    data = sum_df_a,
    aes(
      y = atactype,
      x = prop_mean_plot,
      fill = qtl
    ),
    position = position_dodge(
      width = 0.6
    ),
    width = 0.7
  ) +

  geom_errorbarh(
    data = sum_df_a,
    aes(
      y = atactype,
      xmin = prop_lower_plot,
      xmax = prop_upper_plot,
      group = qtl
    ),
    position = position_dodge(
      width = 0.6
    ),
    height = 0.20,
    linewidth = LINE_DATA
  ) +
  geom_rect(
    data = data.frame(
      xmin = left_end_a,
      xmax = right_start_a
    ),
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = -Inf,
      ymax = Inf
    ),
    inherit.aes = FALSE,
    fill = "white",
    colour = NA
  )  +
  scale_fill_manual(
    values = QTL_COLORS,
    breaks = QTL_LEVELS
  ) +

  labs(
    x = "Proportion of variants",
    y = NULL
  ) +

  scale_x_continuous(
    limits = c(0, 1),

    breaks = c(
      transform_x_a(0),
      transform_x_a(0.001),
      transform_x_a(0.2),
      transform_x_a(0.4)
    ),

    labels = c(
      "0",
      "0.001",
      "0.2",
      "0.4"
    ),

    expand = c(0, 0)
  ) +
  scale_y_discrete(
    limits = levels(sum_df_a$atactype),
    drop = FALSE,
    expand = expansion(add = c(0.6, 0.6))
  ) +

  annotate(
    "segment",
    x = left_end_a - 0.008,
    xend = left_end_a + 0.008,
    y = 0.40,
    yend = 0.52,
    linewidth = LINE_AXIS,
    colour = "black"
  ) +

  annotate(
    "segment",
    x = right_start_a - 0.008,
    xend = right_start_a + 0.008,
    y = 0.40,
    yend = 0.52,
    linewidth = LINE_AXIS,
    colour = "black"
  ) +
  coord_cartesian(clip = "off") +
  theme_ng() +

  theme(
    legend.position = "none",
    axis.line.x.bottom = element_line(
      colour = "black",
      linewidth = LINE_AXIS
    ),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.x.top = element_blank(),
    axis.text.x.top = element_blank(),
    axis.ticks.x.top = element_blank(),
    plot.margin = margin(
      2, 2, 2, 2,
      unit = "pt"
    )
  )

p_a_core <- p_a1 +
  p_a2 +
  plot_layout(
    widths = c(
      15,
      10
    )
  )
p_a_core

tissues_b <- c(
  "spleen", "muscle", "liver",
  "brain", "intestine", "kidney"
)

tys_b <- c(
  "active_enhancer",
  "active_promoter",
  "heterochromatin",
  "weak_promoter",
  "TFBS"
)

qtltype_b <- c(
  "3utr",
  "leafcutterSqtl",
  "PCGsAndLncRNAalleqtl"
)

type_map_b <- c(
  "3utr" = "Cis-3'aQTL",
  "leafcutterSqtl" = "Cis-sQTL",
  "PCGsAndLncRNAalleqtl" = "Cis-eQTL"
)

t_map_b <- c(
  "spleen" = "Spleen",
  "muscle" = "Muscle",
  "liver" = "Liver",
  "brain" = "Brain",
  "intestine" = "Intestine",
  "kidney" = "Kidney"
)

format_atac_b <- function(x) {
  x <- gsub("_", " ", x)
  x <- ifelse(
    x == "TFBS",
    "TF Bindings",
    x
  )
  tools::toTitleCase(x)
}

tys_new_b <- format_atac_b(tys_b)

all_qtl_list_b <- list()

for (qt in qtltype_b) {

  resultpath_b <- file.path(
    DIR_B,
    paste0("nominal_", qt)
  )

  df_b <- data.frame()

  for (tissue in tissues_b) {

    for (ty in tys_b) {

      file_b <- file.path(
        resultpath_b,
        paste0(
          ty, ".", tissue, ".txt"
        )
      )

      if (!file.exists(file_b)) {
        next()
      }

      a_b <- fread(file_b)
      OR_b <- a_b$od[2:101]

      tmp_b <- data.frame(
        Tissue = t_map_b[tissue],
        atactype = ty,
        log2OR = log2(OR_b),
        qtl = type_map_b[qt]
      )

      df_b <- rbind(
        df_b,
        tmp_b
      )
    }
  }

  all_qtl_list_b[[qt]] <- df_b
}

all_qtl_df_b <- rbindlist(all_qtl_list_b)
all_qtl_df_b$atactype <- format_atac_b(
  all_qtl_df_b$atactype
)

sum_qtl_b <- all_qtl_df_b %>%
  group_by(
    qtl,
    atactype
  ) %>%
  summarise(
    mean = mean(log2OR, na.rm = TRUE),
    sd_val = sd(log2OR, na.rm = TRUE),
    lower = mean - sd_val,
    upper = mean + sd_val,
    .groups = "drop"
  )

sum_qtl_b$atactype <- factor(
  sum_qtl_b$atactype,
  levels = tys_new_b
)

sum_qtl_b$qtl <- factor(
  sum_qtl_b$qtl,
  levels = QTL_LEVELS
)

sum_qtl_b <- sum_qtl_b %>%
  arrange(atactype) %>%
  mutate(
    id = as.numeric(atactype)
  )

bg_df_b <- sum_qtl_b %>%
  distinct(
    atactype,
    id
  ) %>%
  mutate(
    xmin = id - 0.5,
    xmax = id + 0.5,
    fill = ifelse(
      id %% 2 == 0,
      "grey95",
      "white"
    )
  )

p_b <- ggplot() +

  geom_rect(
    data = bg_df_b,
    aes(
      xmin = -Inf,
      xmax = Inf,
      ymin = xmin,
      ymax = xmax
    ),
    fill = bg_df_b$fill,
    inherit.aes = FALSE
  ) +

  geom_point(
    data = sum_qtl_b,
    aes(
      y = atactype,
      x = mean,
      colour = qtl
    ),
    position = position_dodge(
      width = 0.65
    ),
    size = 1.25,
    alpha = 0.90
  ) +

  geom_errorbarh(
    data = sum_qtl_b,
    aes(
      y = atactype,
      xmin = lower,
      xmax = upper,
      colour = qtl
    ),
    position = position_dodge(
      width = 0.65
    ),
    height = 0.18,
    linewidth = LINE_DATA
  ) +

  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey40",
    linewidth = 0.30
  ) +

  scale_colour_manual(
    values = QTL_COLORS,
    breaks = QTL_LEVELS,
    drop = FALSE
  ) +

  labs(
    x = expression(log[2]~"(Fold enrichment)"),
    y = NULL
  ) +

  theme_ng() +

  theme(
    legend.position = "none",

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "black"
    ),

    plot.margin = margin(
      2, 9, 2, 2, # Reserve room for the rightmost 0.5 tick in the narrow panel.
      unit = "pt"
    )
  )

ab_legend_source <- ggplot(
  data.frame(
    qtl = factor(
      QTL_LEVELS,
      levels = QTL_LEVELS
    ),
    x = seq_along(QTL_LEVELS),
    y = 1
  ),
  aes(
    x = x,
    y = y,
    colour = qtl
  )
) +
  geom_point(
    size = 1.7
  ) +
  scale_colour_manual(
    values = QTL_COLORS,
    breaks = QTL_LEVELS,
    drop = FALSE
  ) +
  guides(
    colour = guide_legend(
      title = NULL,
      nrow = 1,
      byrow = TRUE,
      override.aes = list(
        linewidth = LINE_DATA,
        size = 1.7
      )
    )
  ) +
  theme_void(
    base_family = FONT_FAMILY
  ) +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.text = element_text(
      family = FONT_FAMILY,
      size = FS_LEGEND,
      colour = "black"
    ),
    legend.key.width = unit(
      3.0,
      "mm"
    ),
    legend.key.height = unit(
      2.2,
      "mm"
    ),
    legend.spacing.x = unit(
      1.3,
      "mm"
    ),
    legend.margin = margin(
      0, 0, 0, 0
    )
  )

shared_ab_legend <- cowplot::get_legend(
  ab_legend_source
)

shared_ab_legend_wrap <- ggdraw() +
  draw_grob(
    shared_ab_legend,
    x = 0.10,
    y = 0,
    width = 0.90,
    height = 1
  )

p_a <- plot_grid(
  shared_ab_legend_wrap,
  ggdraw() + draw_plot(p_a_core, x = 0, width = 1),
  ncol = 1,
  rel_heights = c(
    0.075,
    0.925
  )
)

p_fig3a <- p_a
p_fig3b <- p_b

save(
  p_fig3a,
  p_fig3b,
  file = file.path(OBJECT_DIR, "Fig3ab.RData")
)
