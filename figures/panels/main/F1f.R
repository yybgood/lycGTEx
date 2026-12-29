ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig1_common.R"))

F_COUNT_FILE <- "data/lycgtexplot/chromosome_counts/count.txt"

label_km <- function(x) {
  ifelse(
    abs(x) >= 1e6,
    paste0(scales::number(x / 1e6, accuracy = 0.1), "M"),
    ifelse(
      abs(x) >= 1e3,
      paste0(scales::number(x / 1e3, accuracy = 1), "K"),
      scales::number(x)
    )
  )
}
data_f <- read.table(F_COUNT_FILE, header = TRUE)

data_long_f <- pivot_longer(
  data_f,
  cols = c(snp_count, indel_count),
  names_to = "type",
  values_to = "count"
)

data_long_f$type <- factor(
  data_long_f$type,
  levels = c("snp_count", "indel_count")
)

p_f <- ggplot(
  data_long_f,
  aes(
    x = factor(chromosome, levels = 1:24),
    y = count,
    fill = type
  )
) +
  geom_col(width = 0.80) +
  geom_point(
    data = data_f,
    aes(
      x = factor(chromosome, levels = 1:24),
      y = gene_count * 500
    ),
    inherit.aes = FALSE,
    colour = "red",
    size = 0.9
  ) +
  scale_y_continuous(
  name = "Variant count",
  labels = label_km,
  expand = expansion(mult = c(0, 0.05)),
  sec.axis = sec_axis(
    ~ . / 500,
    name = "Gene count"
  )
) +
  scale_x_discrete(
    breaks = as.character(c(1, 5, 10, 15, 20, 24))
  ) +
  scale_fill_manual(
    values = c(
      "snp_count" = "skyblue",
      "indel_count" = "grey"
    ),
    labels = c("SNP", "INDEL"),
    name = NULL
  ) +
  guides(
    fill = guide_legend(
      nrow = 1,
      byrow = TRUE
    )
  ) +
  labs(
    x = "Chromosomes",
    y = "Variant count"
  ) +
  theme_ng() +
  theme(
    axis.title.y.right = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TITLE,
      colour = "red"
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
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",

    legend.text = element_text(
      family = FONT_FAMILY,
      size = 5
    ),

    legend.key.height = unit(2.2, "mm"),
    legend.key.width = unit(3.5, "mm"),

    legend.spacing.x = unit(1, "mm"),

    legend.margin = margin(
      0, 0, 0, 0
    )
  )

p_fig1f <- p_f

save(
  p_fig1f,
  file = file.path(OBJECT_DIR, "Fig1f.RData")
)
