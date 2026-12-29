source("figures/common/values.R", encoding="UTF-8")

ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig1_common.R"))

DIR_B <- "data/lycgtexplot/2.RNAreadnum/"

tissues_b <- c(
  "splenic", "muscle", "liver", "brain", "intestine", "kidney",
  "sequenceskin", "gill", "downloadskin",
  "olfactoryepithelium", "gonad", "heart"
)

t_map_b <- c(
  "splenic" = "Spleen",
  "muscle" = "Muscle",
  "liver" = "Liver",
  "brain" = "Brain",
  "intestine" = "Intestine",
  "kidney" = "Kidney",
  "gill" = "Gill",
  "sequenceskin" = "sSkin",
  "downloadskin" = "dSkin",
  "olfactoryepithelium" = "Olfactory Epithelium",
  "gonad" = "Gonad",
  "heart" = "Heart"
)

source_map_b <- c(
  "Spleen" = "Sequencing Data",
  "Muscle" = "Sequencing Data",
  "Liver" = "Sequencing Data",
  "Brain" = "Sequencing Data",
  "Intestine" = "Sequencing Data",
  "Kidney" = "Sequencing Data",
  "sSkin" = "Sequencing Data",
  "Gill" = "Downloaded Data",
  "dSkin" = "Downloaded Data",
  "Olfactory Epithelium" = "Downloaded Data",
  "Gonad" = "Downloaded Data",
  "Heart" = "Downloaded Data"
)

source_colors_b <- c(
  "Sequencing Data" = "#4CAF50",
  "Downloaded Data" = "#2196F3"
)

tissuesnum_b <- data.frame(
  tissue = tissues_b,
  sampleNum = fig_values("n_12", 12)
)

tissuesnum_b$tissue <- t_map_b[tissuesnum_b$tissue]

tissue_colors_b <- c(
  "Spleen" = "#8D7451",
  "Muscle" = "#7E227E",
  "Liver" = "#374E5A",
  "Brain" = "#45BA74",
  "Intestine" = "#EA7E11",
  "Kidney" = "#EF5142",
  "Gill" = "#E2758C",
  "sSkin" = "#F29B80",
  "dSkin" = "#F29B80",
  "Olfactory Epithelium" = "#EF027E",
  "Gonad" = "#F89ACD",
  "Heart" = "#C00000"
)

newdata_b <- data.frame()

for (tissue in tissues_b) {

  tmp1 <- read.table(
    file.path(
      DIR_B,
      paste0(tissue, ".Total.all.read.txt")
    )
  )

  tissue_name <- t_map_b[tissue]

  numeric_cols <- Filter(is.numeric, tmp1)

  if (length(numeric_cols) == 0) {
    stop(
      paste0(
        "No numeric read-count column found in: ",
        tissue, ".Total.all.read.txt"
      )
    )
  }

  read_values <- unlist(numeric_cols, use.names = FALSE)

  tmp2 <- data.frame(
    tissue = rep(tissue_name, length(read_values)),
    readnum = read_values,
    source = rep(
      source_map_b[tissue_name],
      length(read_values)
    )
  )

  newdata_b <- rbind(newdata_b, tmp2)
}

newdata_b$tissue <- factor(
  newdata_b$tissue,
  levels = unname(t_map_b[tissues_b])
)

tissuesnum_b$tissue <- factor(
  tissuesnum_b$tissue,
  levels = levels(newdata_b$tissue)
)

max_reads_b <- max(
  newdata_b$readnum,
  na.rm = TRUE
)

max_samples_b <- max(
  tissuesnum_b$sampleNum,
  na.rm = TRUE
)

scale_factor_b <- max_reads_b / max_samples_b

tissuesnum_b$readnum_scaled <-
  tissuesnum_b$sampleNum * scale_factor_b

dot_position_b <- -0.035 * max_reads_b

decor_b <- data.frame(
  tissue = factor(
    levels(newdata_b$tissue),
    levels = levels(newdata_b$tissue)
  ),
  y = dot_position_b,
  tissue_color = unname(
    tissue_colors_b[levels(newdata_b$tissue)]
  )
)

y_lower_b <- -0.075 * max_reads_b
y_upper_b <-  1.15  * max_reads_b  # Leave 15% headroom above the maximum read count.

p_b <- ggplot(
  newdata_b,
  aes(
    x = tissue,
    y = readnum
  )
) +

  geom_violin(
    aes(fill = source, colour = unname(source_colors_b[source])),
    width = 1.05,
    trim = FALSE,
    alpha = 0.50,
    linewidth = 0.25,
    show.legend = TRUE,
    key_glyph = draw_key_rect
  ) +

  geom_boxplot(
    aes(fill = source, colour = unname(source_colors_b[source])),
    width = 0.10,
    outlier.shape = NA,
    alpha = 0.75,
    linewidth = 0.25,
    show.legend = FALSE
  ) +

  geom_point(
    position = position_jitter(
      width = 0.08,
      height = 0
    ),
    size = 0.42,
    alpha = 0.40,
    aes(colour = unname(source_colors_b[source])),
    show.legend = FALSE
  ) +

  geom_point(
    data = tissuesnum_b,
    aes(
      x = tissue,
      y = readnum_scaled
    ),
    inherit.aes = FALSE,
    colour = "red",
    size = 1.25,
    shape = 16
  ) +

  geom_point(
    data = decor_b,
    aes(
      x = tissue,
      y = y,
      colour = tissue_color
    ),
    inherit.aes = FALSE,
    size = 1.65,
    shape = 16
  ) +

  scale_fill_manual(
    values = source_colors_b,
    name = NULL,
    guide = guide_legend(
      override.aes = list(
        shape = 22,
        size = 2.4,
        alpha = 1,
        colour = NA,
        linewidth = 0
      )
    )
  ) +

  scale_colour_identity() +

  scale_y_continuous(
    breaks = pretty(
      c(0, max_reads_b),
      n = 5
    ),
    labels = function(x) {
      ifelse(
        x < 0,
        "",
        scales::number(
          x / 1e6,
          accuracy = 1
        )
      )
    },
    limits = c(
      y_lower_b,
      y_upper_b
    ),
    expand = expansion(mult = c(0, 0)),
    name = "Reads count (million)",
    sec.axis = sec_axis(
      ~ . / scale_factor_b,
      name = "Sample size"
    )
  ) +

  coord_cartesian(
    ylim = c(
      0,
      y_upper_b
    ),
    clip = "off"
  ) +

  labs(
    x = NULL
  ) +

  theme_ng() +

  theme(
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
    axis.ticks.x = element_line(
      colour = "black",
      linewidth = LINE_AXIS
    ),
    axis.ticks.length.x = unit(
      1.2,
      "mm"
    ),

    axis.title.y.left = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TITLE,
      face = "plain",
      colour = "black",
      margin = margin(r = 3)
    ),
    axis.text.y.left = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      face = "plain",
      colour = "black"
    ),

    axis.title.y.right = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TITLE,
      face = "plain",
      colour = "red",
      margin = margin(l = 3)
    ),
    axis.text.y.right = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      face = "plain",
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

    legend.position = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.direction = "vertical",

    legend.text = element_text(
      family = FONT_FAMILY,
      size = FS_LEGEND,
      face = "plain"
    ),
    legend.key.height = unit(2.4, "mm"),
    legend.key.width = unit(2.8, "mm"),
    legend.spacing.x = unit(1.2, "mm"),
    legend.margin = margin(0, 0, 0, 0),

    plot.margin = margin(
      t = 2,
      r = 3,
      b = 7,
      l = 3,
      unit = "pt"
    )
  )

p_fig1b <- p_b

save(
  p_fig1b,
  file = file.path(OBJECT_DIR, "Fig1b.RData")
)
