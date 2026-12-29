source("figures/common/values.R", encoding="UTF-8")

options(scipen = 999)

library(ggplot2)
library(dplyr)
library(cowplot)
library(grid)

ROOT <- "."

DATA_DIR <- file.path(ROOT, "data", "lycgtexplot", "loci", "chr16")

GWAS_FILE <- file.path(
  DATA_DIR,
  "liver_LYC08640_chr16_16992137_16992318_clu_75635_+.gwas_r2plot.txt"
)

SQTL_FILE <- file.path(
  DATA_DIR,
  "liver_LYC08640_chr16_16992137_16992318_clu_75635_+.eqtl_r2plot.txt"
)

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
dir.create(OBJECT_DIR, recursive = TRUE, showWarnings = FALSE)

LEAD_CHR <- "chr16"
LEAD_BP  <- 16984949

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_LEGEND     <- 6
FS_ANNOT      <- 6

LINE_AXIS <- 0.35
LINE_DATA <- 0.45

LD_COLORS <- c(
  "0.2" = "blue4",
  "0.4" = "skyblue",
  "0.6" = "darkgreen",
  "0.8" = "orange",
  "1"   = "red"
)

add_ld_color <- function(df) {
  df$col <- NA_character_
  df$col[df$r2 <= 0.2] <- "0.2"
  df$col[df$r2 > 0.2 & df$r2 <= 0.4] <- "0.4"
  df$col[df$r2 > 0.4 & df$r2 <= 0.6] <- "0.6"
  df$col[df$r2 > 0.6 & df$r2 <= 0.8] <- "0.8"
  df$col[df$r2 > 0.8] <- "1"
  df
}

gwas <- read.table(GWAS_FILE, header = FALSE)
colnames(gwas) <- c("chr", "BP", "logp", "r2")
gwas <- add_ld_color(gwas)

sqtl <- read.table(SQTL_FILE, header = FALSE)
colnames(sqtl) <- c("chr", "BP", "logp", "r2")

dat <- merge(
  gwas,
  sqtl,
  by = c("chr", "BP"),
  suffixes = c(".GWAS", ".SQTL")
)

lead_dat <- dat[
  dat$chr == LEAD_CHR &
    dat$BP == LEAD_BP,
  ,
  drop = FALSE
]

p_main <- ggplot(
  dat,
  aes(
    x = logp.GWAS,
    y = logp.SQTL
  )
) +
  geom_point(
    aes(fill = col),
    shape = 21,
    size = 0.82,
    colour = "black",
    stroke = 0.16
  ) +
  scale_fill_manual(
    values = LD_COLORS,
    drop = FALSE
  ) +
  labs(
    x = expression(GWAS ~ -log[10](P)),
    y = expression(Cis-sQTL ~ -log[10](P))
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    label = sprintf("PP.H4 = %.2f", fig_values("pp_ED7b", 1)),
    hjust = -0.08,
    vjust = 1.25,
    family = FONT_FAMILY,
    size = FS_ANNOT / ggplot2::.pt,
    colour = "black"
  ) +
  theme_classic(
    base_family = FONT_FAMILY,
    base_size = FS_AXIS_TEXT
  ) +
  theme(
    axis.title = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TITLE,
      colour = "black"
    ),
    axis.text = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "black"
    ),
    axis.ticks = element_line(
      linewidth = LINE_AXIS
    ),
    panel.border = element_rect(
      fill = NA,
      colour = "black",
      linewidth = LINE_AXIS
    ),
    axis.line = element_blank(),
    legend.position = "none",
    plot.margin = margin(2, 1, 2, 2, unit = "pt")
  )

legend_df <- data.frame(
  ymin = 0:4,
  ymax = 1:5,
  col = factor(
    c("0.2", "0.4", "0.6", "0.8", "1"),
    levels = c("0.2", "0.4", "0.6", "0.8", "1")
  )
)

p_legend <- ggplot() +
  geom_rect(
    data = legend_df,
    aes(
      xmin = 0,
      xmax = 1,
      ymin = ymin,
      ymax = ymax,
      fill = col
    ),
    colour = "black",
    linewidth = 0.22
  ) +
  annotate(
    "text",
    x = 1.08,
    y = c(1, 2, 3, 4),
    label = c("0.2", "0.4", "0.6", "0.8"),
    hjust = 0,
    family = FONT_FAMILY,
    size = 5.3 / ggplot2::.pt
  ) +
  annotate(
    "text",
    x = 0.50,
    y = 5.36,
    label = expression(r^2),
    family = FONT_FAMILY,
    size = 5.8 / ggplot2::.pt
  ) +
  scale_fill_manual(
    values = LD_COLORS,
    guide = "none"
  ) +
  coord_cartesian(
    xlim = c(-0.03, 1.42),
    ylim = c(-0.05, 5.55),
    clip = "off"
  ) +
  theme_void(base_family = FONT_FAMILY) +
  theme(
    panel.background = element_rect(
      fill = "transparent",
      colour = NA
    ),
    plot.background = element_rect(
      fill = "transparent",
      colour = NA
    ),
    plot.margin = margin(0, 0, 0, 0, unit = "pt")
  )

p_extfig7b <- ggdraw() +
  draw_plot(
    p_main,
    x = 0,
    y = 0,
    width = 0.86,
    height = 1
  ) +
  draw_plot(
    p_legend,
    x = 0.845,
    y = 0.25,
    width = 0.15,
    height = 0.52
  )

save(
  p_extfig7b,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig7b.RData"
  )
)
