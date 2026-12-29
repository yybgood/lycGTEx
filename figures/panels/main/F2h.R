ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig2_common.R"))

DIR_H <- file.path(ROOT, "data", "lycgtexplot", "independent_qtl", "re")

tissues_h <- TISSUES_FILE
blue_palette_h <- c(
  "1" = "#C6DBEF",
  "2" = "#6BAED6",
  "3" = "#2171B5",
  ">=4" = "#08306B"
)

tmp_list_h <- vector("list", length(tissues_h))
tmp2_h <- data.frame(
  tissue = tissues_h,
  mean = numeric(length(tissues_h)),
  stringsAsFactors = FALSE
)

for (ii in seq_along(tissues_h)) {
  tissue <- tissues_h[ii]

  a_h <- fread(
    file.path(
      DIR_H,
      paste0("PCGsAndLncRNAalleqtl.", tissue, ".log2aFC.txt.gz")
    ),
    select = "phenotype_id",
    showProgress = FALSE
  )

  count_h <- a_h[, .N, by = phenotype_id][, Freq := pmin(N, 4)]

  tmp_list_h[[ii]] <- data.frame(
    gene = count_h$phenotype_id,
    Freq = count_h$Freq,
    tissue = tissue,
    stringsAsFactors = FALSE
  )

  tmp2_h$mean[ii] <- mean(pmin(count_h$N, 4))
}

tmp_h <- rbindlist(tmp_list_h)
tmp_h$Freq <- ifelse(tmp_h$Freq >= 4, ">=4", as.character(tmp_h$Freq))
tmp_h$Frequency <- factor(tmp_h$Freq, levels = c("1", "2", "3", ">=4"))
tmp_h$tissue_label <- factor(
  TISSUE_MAP[tmp_h$tissue],
  levels = TISSUE_ORDER
)
tmp2_h$tissue_label <- factor(
  TISSUE_MAP[tmp2_h$tissue],
  levels = TISSUE_ORDER
)

decor_h <- data.frame(
  tissue_label = factor(TISSUE_ORDER, levels = TISSUE_ORDER),
  y = rep(-0.045, length(TISSUE_ORDER)),
  tissue_color = unname(TISSUE_COLORS[TISSUE_ORDER])
)

fixed_right_max_h <- 4

p_h <- ggplot(
  tmp_h,
  aes(x = tissue_label, fill = Frequency)
) +
  geom_bar(position = "fill", width = 0.92) +
  scale_x_discrete(expand = expansion(mult = c(0.02, 0.02))) +
  scale_fill_manual(
    values = blue_palette_h,
    breaks = c("1", "2", "3", ">=4"),
    name = "Independent\nsignals"
  ) +
  geom_point(
    data = tmp2_h,
    aes(x = tissue_label, y = mean / fixed_right_max_h),
    inherit.aes = FALSE,
    colour = "red",
    size = 1.0
  ) +
  geom_point(
    data = decor_h,
    aes(
      x = tissue_label,
      y = y,
      colour = tissue_color
    ),
    inherit.aes = FALSE,
    size = 1.6,
    shape = 16,
    show.legend = FALSE
  ) +
  scale_colour_identity() +
  scale_y_continuous(
    name = "Proportion",
    labels = percent_format(accuracy = 1),
    expand = c(0, 0),
    sec.axis = sec_axis(
      ~ . * fixed_right_max_h,
      name = "Average number",
      breaks = 0:4
    )
  ) +
  coord_cartesian(
    ylim = c(0, 1),
    clip = "off"
  ) +
  labs(x = NULL) +
  theme_ng() +
  theme(
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
    axis.ticks.length.x = unit(1.0, "mm"),
    axis.title.y.right = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TITLE,
      colour = "red",
      margin = margin(l = 2)
    ),
    axis.text.y.right = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "red"
    ),
    axis.line.y.right = element_line(
      colour = "red",
      linewidth = LINE_AXIS
    ),
    axis.ticks.y.right = element_line(
      colour = "red",
      linewidth = LINE_AXIS
    ),
    legend.position = "inside",
    legend.position.inside = c(0.97, 0.97),
    legend.justification = c(1, 1),
    legend.title = element_text(
      family = FONT_FAMILY,
      size = FS_LEGEND,
      lineheight = 0.9
    ),
    legend.text = element_text(
      family = FONT_FAMILY,
      size = FS_LEGEND
    ),
    legend.key.height = unit(2.3, "mm"),
    legend.key.width = unit(2.5, "mm"),
    legend.background = element_rect(
      fill = "white",
      colour = "black",
      linewidth = 0.20
    ),
    plot.margin = margin(2, 4, 7, 2, unit = "pt")
  )

p_fig2h <- p_h

save(
  p_fig2h,
  file = file.path(OBJECT_DIR, "Fig2h.RData")
)
