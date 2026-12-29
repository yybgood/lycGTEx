source("figures/common/values.R", encoding="UTF-8")

ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig5_common.R"))
source(file.path(ROOT,"figures/common/labels.R"), encoding="UTF-8")

DIR_GHI <- "data/figures/mashr/eqtl"

data_g <- data.frame()

for (ii in 1:8) {

  filename <- file.path(
    DIR_GHI,
    paste0(
      "tss_merged_all_strong_sum_",
      ii,
      ".txt"
    )
  )

  if (file.exists(filename)) {

    tmp <- read.table(
      filename,
      header = FALSE,
      stringsAsFactors = FALSE
    )

    abs_values <- abs(tmp[, 3]) / 1000

    temp_df <- data.frame(
      Group = factor(ii),
      Distance = abs_values
    )

    data_g <- rbind(
      data_g,
      temp_df
    )
  }
}

if (nrow(data_g) == 0) {
  stop("No g-panel files were found in DIR_GHI.")
}

box_colors_g <- colorRampPalette(
  c("#1B4F72", "#AED6F1")
)(8)

p_g <- ggplot(
  data_g,
  aes(
    x = Group,
    y = Distance
  )
) +
  geom_boxplot(
    aes(fill = Group),
    color = "#2C3E50",
    width = 0.55,
    outlier.shape = NA,
    alpha = 0.85,
    linewidth = 0.22
  ) +
  geom_smooth(
    aes(
      x = as.numeric(as.character(Group)),
      y = Distance,
      group = 1
    ),
    method = "lm",
    se = FALSE,
    color = "#E74C3C",
    linewidth = 0.45
  ) +
  scale_fill_manual(
    values = box_colors_g
  ) +
  annotate(
    "label",
    x = 8.42,
    y = 1000,
    label = ng_text(sprintf("r = %s\np = %s", fig_values("cor_F5g", 2, FALSE)[1], fig_values("cor_F5g", 2, FALSE)[2])),
    size = FS_ANNOT / ggplot2::.pt,
    fontface = "plain",
    family = "Calibri",
    color = "#2C3E50",
    hjust = 1,
    label.size = LINE_FINE,
    label.r = unit(0.20, "lines"),
    fill = "white",
    alpha = 0.85
  ) +
  labs(
    x = "Tissues with LFSR < 0.05",
    y = "|Distance to TSS| (kb)"
  ) +
  scale_y_continuous(
    limits = c(0, 1050),
    breaks = seq(0, 1000, 250),
    expand = expansion(
      mult = c(0.02, 0.05)
    )
  ) +
  theme_ng() +
  theme(
    legend.position = "none",
    panel.background = element_rect(
      fill = "#FDFEFE",
      color = NA
    ),
    panel.grid.major.y = element_line(
      color = "#D5D8DC",
      linewidth = 0.40,
      linetype = "dashed"
    ),
    axis.line = element_line(
      linewidth = 0.16,
      color = "black"
    ),
    axis.ticks = element_line(
      linewidth = 0.16,
      color = "black"
    ),
    plot.margin = margin(
      3, 3, 3, 3,
      unit = "pt"
    )
  )

p_fig5g <- p_g

save(
  p_fig5g,
  file = file.path(OBJECT_DIR, "Fig5g.RData")
)
