options(scipen = 999)

library(ggplot2)
library(ggrepel)
library(cowplot)
library(grid)
library(dplyr)

ROOT <- "."

DATA_DIR <- "data/ext/sex_specific_locus"

MALE_FILE <- file.path(
  DATA_DIR,
  "LYC14102.eqtl_r2.1.txt"
)

FEMALE_FILE <- file.path(
  DATA_DIR,
  "LYC14102.eqtl_r2.0.txt"
)

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")

dir.create(
  OBJECT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

gene <- "pdzd8"
gene_name <- ""
tissue <- "Brain"

target_snp <- "chr21_1365705"
target_chr <- "chr21"
target_pos <- 1365705

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_LEGEND     <- 6
FS_ANNOT      <- 6

LINE_AXIS   <- 0.35
LINE_DATA   <- 0.45
LINE_BORDER <- 0.35

LD_COLORS <- c(
  "0.2" = "blue4",
  "0.4" = "skyblue",
  "0.6" = "darkgreen",
  "0.8" = "orange",
  "1"   = "red"
)

read_eqtl_file <- function(file) {

  x <- read.table(
    file,
    header = FALSE,
    stringsAsFactors = FALSE
  )

  colnames(x) <- c(
    "chr",
    "BP",
    "logp",
    "r2"
  )

  x <- x[
    is.finite(x$logp),
    ,
    drop = FALSE
  ]

  x$col <- NA_real_

  x$col[x$r2 <= 0.2] <- 0.2
  x$col[x$r2 > 0.2 & x$r2 <= 0.4] <- 0.4
  x$col[x$r2 > 0.4 & x$r2 <= 0.6] <- 0.6
  x$col[x$r2 > 0.6 & x$r2 <= 0.8] <- 0.8
  x$col[x$r2 > 0.8 & x$r2 <= 1] <- 1

  x
}

male_df <- read_eqtl_file(MALE_FILE)
female_df <- read_eqtl_file(FEMALE_FILE)

start_bp <- min(
  min(male_df$BP, na.rm = TRUE),
  min(female_df$BP, na.rm = TRUE)
)

end_bp <- max(
  max(male_df$BP, na.rm = TRUE),
  max(female_df$BP, na.rm = TRUE)
)

ymax <- ceiling(
  max(
    male_df$logp,
    female_df$logp,
    na.rm = TRUE
  )
)

build_sex_locus_plot <- function(
    dat,
    title_text,
    show_x_axis = FALSE,
    point_colour = "#597F9E",
    label_lead = FALSE
) {

  target_df <- dat %>%
    filter(BP == target_pos)

  p <- ggplot(
    dat,
    aes(
      x = BP / 1e6,
      y = logp
    )
  ) +
    geom_point(
      shape = 21,
      size = 1.55,
      fill = point_colour,
      colour = point_colour,
      stroke = 0.18
    ) +
    geom_point(
      data = target_df,
      aes(
        x = BP / 1e6,
        y = logp
      ),
      inherit.aes = FALSE,
      shape = 23,
      size = 2.6,
      fill = "purple",
      colour = "black",
      stroke = 0.22
    ) +
    geom_vline(xintercept=target_pos/1e6, colour="grey35",
               linewidth=0.3, linetype="dashed") +
    scale_x_continuous(
      limits = c(start_bp, end_bp) / 1e6,
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      limits = c(0, ymax * 1.20),
      expand = expansion(mult = c(0, 0.04))
    ) +
    labs(
      x = if (show_x_axis) "Chr21 position (Mb)" else NULL,
      y = expression(-log[10](italic(P))),
      title = NULL
    ) +
    theme_classic(
      base_family = FONT_FAMILY,
      base_size = FS_AXIS_TEXT
    ) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = LINE_BORDER
      ),
      axis.line = element_blank(),
      legend.position = "none",
      plot.title = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TITLE,
        colour = "black",
        face = "plain",
        hjust = 0
      ),
      axis.title.y = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TITLE,
        colour = "black",
        face = "plain",
        margin = margin(r = 2)
      ),
      axis.text.y = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TEXT,
        colour = "black"
      ),
      axis.ticks.y = element_line(
        linewidth = LINE_AXIS,
        colour = "black"
      ),
      axis.title.x = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TITLE,
        colour = "black",
        face = "plain",
        margin = margin(t = 2)
      ),
      axis.text.x = if (show_x_axis) {
        element_text(
          family = FONT_FAMILY,
          size = FS_AXIS_TEXT,
          colour = "black"
        )
      } else {
        element_blank()
      },
      axis.ticks.x = if (show_x_axis) {
        element_line(
          linewidth = LINE_AXIS,
          colour = "black"
        )
      } else {
        element_blank()
      },
      plot.margin = margin(
        0, 3, 0, 3,
        unit = "pt"
      )
    )

  p <- p + annotate("text", x = -Inf, y = Inf, label = title_text,
    hjust = -0.08, vjust = 1.2, family = FONT_FAMILY, size = FS_AXIS_TITLE / ggplot2::.pt)

  if (label_lead && nrow(target_df) > 0) {
    panel_top <- ymax * 1.20 * 1.04
    p <- p +
      annotate("text", x = target_pos/1e6, y = panel_top * 0.80, label = target_snp,
        hjust = 0.5, vjust = 0.5,
        family = FONT_FAMILY, size = FS_ANNOT / ggplot2::.pt, colour = "purple")
  }

  p
}

p_male <- build_sex_locus_plot(
  male_df,
  title_text = "Male",
  show_x_axis = FALSE,
  label_lead = TRUE
)

p_female <- build_sex_locus_plot(
  female_df,
  title_text = "Female",
  show_x_axis = TRUE,
  point_colour = "#C78283"
)

p_extfig6d <- patchwork::wrap_plots(p_male, p_female, ncol=1, heights=c(1,1))

save(
  p_extfig6d,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig6d.RData"
  )
)
