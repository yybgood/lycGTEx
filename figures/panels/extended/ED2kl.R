options(scipen = 999)

library(ggplot2)
library(dplyr)
library(tidyr)
library(data.table)
library(scales)
library(grid)
library(cowplot)
library(ggpubr)
library(qvalue)
library(ggpointdensity)
library(ggsignif)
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
  "splenic", "muscle", "liver", "brain",
  "intestine", "kidney", "gill", "skin"
)

TISSUE_MAP <- c(
  "splenic" = "Spleen",
  "muscle" = "Muscle",
  "liver" = "Liver",
  "brain" = "Brain",
  "intestine" = "Intestine",
  "kidney" = "Kidney",
  "gill" = "Gill",
  "skin" = "Skin"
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

theme_ng <- function() {
  theme_classic(base_family = FONT_FAMILY, base_size = FS_AXIS_TEXT) +
    theme(
      axis.title = element_text(
        family = FONT_FAMILY, size = FS_AXIS_TITLE,
        colour = "black", face = "plain"
      ),
      axis.text = element_text(
        family = FONT_FAMILY, size = FS_AXIS_TEXT,
        colour = "black", face = "plain"
      ),
      legend.title = element_text(
        family = FONT_FAMILY, size = FS_LEGEND,
        colour = "black", face = "plain"
      ),
      legend.text = element_text(
        family = FONT_FAMILY, size = FS_LEGEND,
        colour = "black", face = "plain"
      ),
      plot.title = element_text(
        family = FONT_FAMILY, size = FS_AXIS_TITLE,
        colour = "black", face = "plain"
      ),
      axis.line = element_line(linewidth = LINE_AXIS, colour = "black"),
      axis.ticks = element_line(linewidth = LINE_AXIS, colour = "black"),
      panel.grid = element_blank(),
      plot.margin = margin(2, 2, 2, 2, unit = "pt")
    )
}

DIR_H <- file.path(ROOT, "data", "lycgtexplot", "independent_qtl", "re")

QTL_SIGNAL_PREFIX <- c(
  "Cis-eQTL"   = "PCGsAndLncRNAalleqtl",
  "Cis-sQTL"   = "leafcutterSqtl",
  "Cis-3'aQTL" = "3utr"
)

blue_palette_h <- c(
  "1" = "#C6DBEF",
  "2" = "#6BAED6",
  "3" = "#2171B5",
  ">=4" = "#08306B"
)

build_independent_signal_plot <- function(qtl_label) {
  prefix <- unname(QTL_SIGNAL_PREFIX[qtl_label])

  tmp_list <- vector(
    "list",
    length(TISSUES_FILE)
  )

  tmp2 <- data.frame(
    tissue = TISSUES_FILE,
    mean = numeric(length(TISSUES_FILE)),
    stringsAsFactors = FALSE
  )

  for (ii in seq_along(TISSUES_FILE)) {
    tissue <- TISSUES_FILE[ii]

    a <- fread(
      file.path(
        DIR_H,
        paste0(
          prefix,
          ".",
          tissue,
          ".log2aFC.txt.gz"
        )
      ),
      select = "phenotype_id",
      showProgress = FALSE
    )

    count_dt <- a[
      ,
      .N,
      by = phenotype_id
    ][
      ,
      Freq := pmin(N, 4)
    ]

    tmp_list[[ii]] <- data.frame(
      gene = count_dt$phenotype_id,
      Freq = count_dt$Freq,
      tissue = tissue,
      stringsAsFactors = FALSE
    )

    tmp2$mean[ii] <- mean(
      pmin(count_dt$N, 4)
    )
  }

  tmp <- rbindlist(tmp_list)

  tmp$Freq <- ifelse(
    tmp$Freq >= 4,
    ">=4",
    as.character(tmp$Freq)
  )

  tmp$Frequency <- factor(
    tmp$Freq,
    levels = c("1", "2", "3", ">=4")
  )

  tmp$tissue_label <- factor(
    TISSUE_MAP[tmp$tissue],
    levels = TISSUE_ORDER
  )

  tmp2$tissue_label <- factor(
    TISSUE_MAP[tmp2$tissue],
    levels = TISSUE_ORDER
  )

  decor <- data.frame(
    tissue_label = factor(
      TISSUE_ORDER,
      levels = TISSUE_ORDER
    ),
    y = rep(
      -0.045,
      length(TISSUE_ORDER)
    ),
    tissue_color = unname(
      TISSUE_COLORS[TISSUE_ORDER]
    )
  )

  fixed_right_max <- 4

  ggplot(
    tmp,
    aes(
      x = tissue_label,
      fill = Frequency
    )
  ) +
    geom_bar(
      position = "fill",
      width = 0.92
    ) +
    scale_x_discrete(
      expand = expansion(
        mult = c(0.02, 0.02)
      )
    ) +
    scale_fill_manual(
      values = blue_palette_h,
      breaks = c(
        "1", "2", "3", ">=4"
      ),
      name = "Independent\nsignals"
    ) +
    geom_point(
      data = tmp2,
      aes(
        x = tissue_label,
        y = mean / fixed_right_max
      ),
      inherit.aes = FALSE,
      colour = "red",
      size = 1.0
    ) +
    geom_point(
      data = decor,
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
      labels = percent_format(
        accuracy = 1
      ),
      expand = c(0, 0),
      sec.axis = sec_axis(
        ~ . * fixed_right_max,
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

      plot.margin = margin(
        2, 4, 7, 2,
        unit = "pt"
      )
    )
}

p_extfig2k <- build_independent_signal_plot(
  "Cis-sQTL"
)

p_extfig2l <- build_independent_signal_plot(
  "Cis-3'aQTL"
)

save(
  p_extfig2k,
  file = file.path(OBJECT_DIR, "ExtendedDataFig2k.RData")
)

save(
  p_extfig2l,
  file = file.path(OBJECT_DIR, "ExtendedDataFig2l.RData")
)
