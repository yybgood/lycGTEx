source("figures/common/values.R", encoding="UTF-8")

ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig5_common.R"))
source(file.path(ROOT,"figures/common/labels.R"), encoding="UTF-8")

DIR_GHI <- "data/figures/mashr/eqtl"

data_i <- data.frame()

for (ii in 1:8) {

  filename <- file.path(
    DIR_GHI,
    paste0(
      "output_aFC_sum_",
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

    afc_values <- abs(
      tmp[, 1]
    )

    temp_df <- data.frame(
      Group = factor(ii),
      aFC = afc_values
    )

    data_i <- rbind(
      data_i,
      temp_df
    )
  }
}

if (nrow(data_i) == 0) {
  stop("No i-panel files were found in DIR_GHI.")
}

box_colors_i <- colorRampPalette(
  c("#2A7862", "#B8D8CC")
)(8)

p_i <- ggplot(
  data_i,
  aes(
    x = Group,
    y = aFC
  )
) +
  geom_boxplot(
    aes(fill = Group),
    color = "#1B4332",
    width = 0.55,
    outlier.shape = NA,
    alpha = 0.85,
    linewidth = 0.22
  ) +
  geom_smooth(
    aes(
      x = as.numeric(as.character(Group)),
      y = aFC,
      group = 1
    ),
    method = "lm",
    se = FALSE,
    color = "#E74C3C",
    linewidth = 0.45,
    formula = y ~ x
  ) +
  scale_fill_manual(
    values = box_colors_i
  ) +
  annotate(
    "label",
    x = 8.42,
    y = 1.40,
    label = ng_text(sprintf("r = %s\np = %s", fig_values("cor_F5i", 2, FALSE)[1], fig_values("cor_F5i", 2, FALSE)[2])),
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
    y = expression("|aFC (" ~ log[2] ~ ")|")
  ) +
  coord_cartesian(
    ylim = c(0, 1.5)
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

p_fig5i <- p_i

save(
  p_fig5i,
  file = file.path(OBJECT_DIR, "Fig5i.RData")
)
