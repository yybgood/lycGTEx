source("figures/common/values.R", encoding="UTF-8")

options(scipen = 999)

library(ggplot2)
library(dplyr)
library(tidyr)
library(data.table)
library(scales)
library(grid)
library(cowplot)
library(Rmpfr)
library(ragg)

ROOT <- "."

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
dir.create(OBJECT_DIR, recursive = TRUE, showWarnings = FALSE)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_LEGEND     <- 6
FS_ANNOT      <- 6
FS_PANEL      <- 9

LINE_AXIS <- 0.35
LINE_DATA <- 0.45

TISSUE_ORDER <- c(
  "Spleen", "Muscle", "Liver", "Brain",
  "Intestine", "Kidney", "Gill", "Skin"
)

TISSUES_FILE <- c(
  "spleen", "muscle", "liver", "brain",
  "intestine", "kidney", "gill", "skin"
)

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

GROUP_COLORS <- c(
  "All" = "#EE3110",
  "Unexpressed" = "#E4E41A"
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
        2, 2, 2, 2,
        unit = "pt"
      )
    )
}

calc_wilcox_mpfr <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]

  if (length(x) < 2 || length(y) < 2) {
    return("p=NA")
  }

  wr <- wilcox.test(
    x, y,
    exact = FALSE,
    correct = FALSE
  )

  n1 <- length(x)
  n2 <- length(y)
  T_val <- as.numeric(wr$statistic)

  mu <- n1 * n2 / 2
  sigma <- sqrt(
    n1 * n2 *
      (n1 + n2 + 1) / 12
  )

  z <- (T_val - mu) / sigma
  z_mpfr <- mpfr(z, precBits = 200)
  p_mpfr <- 2 * pnorm(
    -abs(z_mpfr),
    lower.tail = TRUE
  )

  paste0(
    "p=",
    formatMpfr(
      p_mpfr,
      digits = 2
    )
  )
}

df_c <- data.frame(
  Tissue = c(
    "Spleen", "Muscle", "Liver", "Brain",
    "Intestine", "Kidney", "Gill", "Skin"
  ),
  Gene = fig_values("genes", 8)
)

df_c$Tissue <- factor(
  df_c$Tissue,
  levels = TISSUE_ORDER
)

dot_df_c <- data.frame(
  Tissue = factor(
    TISSUE_ORDER,
    levels = TISSUE_ORDER
  ),
  y = -700,
  colour = unname(
    TISSUE_COLORS[TISSUE_ORDER]
  )
)

p_extfig1c <- ggplot(
  df_c,
  aes(
    x = Tissue,
    y = Gene,
    fill = Tissue
  )
) +
  geom_col(
    width = 0.72,
    colour = "black",
    linewidth = 0.30
  ) +
  geom_text(
    aes(label = Gene),
    vjust = -0.35,
    family = FONT_FAMILY,
    size = FS_ANNOT / ggplot2::.pt
  ) +
  geom_point(
    data = dot_df_c,
    aes(
      x = Tissue,
      y = y,
      colour = colour
    ),
    inherit.aes = FALSE,
    shape = 16,
    size = 1.5
  ) +
  scale_fill_manual(
    values = TISSUE_COLORS,
    guide = "none"
  ) +
  scale_colour_identity() +
  scale_y_continuous(
    limits = c(-1200, 19500),
    expand = expansion(
      mult = c(0, 0.03)
    ),
    labels = scales::comma
  ) +
  coord_cartesian(
    ylim = c(0, 19500),
    clip = "off"
  ) +
  labs(
    x = NULL,
    y = "Number of expressed genes"
  ) +
  theme_ng() +
  theme(
    legend.position = "none",
    axis.text.x = element_blank(),
    axis.ticks.x = element_line(
      colour = "black",
      linewidth = LINE_AXIS
    ),
    axis.ticks.length.x = unit(
      1,
      "mm"
    ),
    plot.margin = margin(
      2, 3, 7, 3,
      unit = "pt"
    )
  )

save(
  p_extfig1c,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig1c.RData"
  )
)
