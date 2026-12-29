source("figures/common/values.R", encoding="UTF-8")

ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig5_common.R"))
source(file.path(ROOT,"figures/common/labels.R"), encoding="UTF-8")

DIR_GHI <- "data/figures/mashr/eqtl"

data_h <- data.frame()

for (ii in 1:8) {

  filename <- file.path(
    DIR_GHI,
    paste0(
      "output_maf_sum_",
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

    temp_df <- data.frame(
      Group = factor(ii),
      MAF = tmp[, 1]
    )

    data_h <- rbind(
      data_h,
      temp_df
    )
  }
}

if (nrow(data_h) == 0) {
  stop("No h-panel files were found in DIR_GHI.")
}

main_color_h <- "#3B4992"

box_colors_h <- colorRampPalette(
  c(main_color_h, "#D6DDF2")
)(8)

p_h <- ggplot(
  data_h,
  aes(
    x = Group,
    y = MAF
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
      y = MAF,
      group = 1
    ),
    method = "lm",
    se = FALSE,
    color = "#E74C3C",
    linewidth = 0.45,
    formula = y ~ x
  ) +
  scale_fill_manual(
    values = box_colors_h
  ) +
  annotate(
    "label",
    x = 8.42,
    y = 0.53,
    label = ng_text(sprintf("r = %s\np = %s", fig_values("cor_F5h", 2, FALSE)[1], fig_values("cor_F5h", 2, FALSE)[2])),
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
    y = "MAF"
  ) +
  scale_y_continuous(
    limits = c(0, 0.55),
    breaks = seq(0, 0.5, 0.1),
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

p_fig5h <- p_h

save(
  p_fig5h,
  file = file.path(OBJECT_DIR, "Fig5h.RData")
)
