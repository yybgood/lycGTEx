options(scipen = 999)

library(ggplot2)
library(dplyr)
library(cowplot)

ROOT <- "."

INPUT_FILE <- "data/figures/locus_examples/wgs.tpm.txt"

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
dir.create(OBJECT_DIR, recursive = TRUE, showWarnings = FALSE)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_ANNOT      <- 6

LINE_AXIS <- 0.35

df <- read.table(
  INPUT_FILE,
  header = FALSE
)

colnames(df) <- c(
  "Sample",
  "Genotype",
  "Expression"
)

df$Genotype <- factor(
  df$Genotype,
  levels = c("A/A", "A/G", "G/G")
)

comparisons <- list(
  c("A/A", "A/G"),
  c("A/G", "G/G"),
  c("A/A", "G/G")
)

y_max <- max(df$Expression,na.rm=TRUE)
y_span <- diff(range(df$Expression,na.rm=TRUE))
if (!is.finite(y_span) || y_span <= 0) y_span <- max(abs(y_max)*0.1,0.01)
y_pos <- y_max + y_span*c(0.10,0.24,0.38)
P_TEXT_GAP <- 0.025*y_span

wilcox_log_p <- function(x,y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  nx <- as.double(length(x)); ny <- as.double(length(y)); n <- nx+ny
  if (nx == 0 || ny == 0) return(NA_real_)
  ranks <- rank(c(x,y),ties.method="average")
  u <- sum(ranks[seq_len(nx)])-nx*(nx+1)/2
  ties <- as.double(table(ranks))
  variance <- nx*ny/12*((n+1)-sum(ties^3-ties)/(n*(n-1)))
  if (!is.finite(variance) || variance <= 0) return(NA_real_)
  z <- (u-nx*ny/2)/sqrt(variance)
  min(0,log(2)+stats::pnorm(-abs(z),log.p=TRUE))
}
format_log_p <- function(lp) {
  if (!is.finite(lp)) return("NA")
  exponent <- floor(lp/log(10))
  mantissa <- round(exp(lp-exponent*log(10)),2)
  if (mantissa >= 10) {mantissa <- 1; exponent <- exponent+1}
  sprintf("%.2fe%+03d",mantissa,as.integer(exponent))
}

pval_df <- bind_rows(
  lapply(
    seq_along(comparisons),
    function(k) {
      cmp <- comparisons[[k]]

      x1 <- df$Expression[
        df$Genotype == cmp[1]
      ]

      x2 <- df$Expression[
        df$Genotype == cmp[2]
      ]

      log_pv <- wilcox_log_p(x1,x2)

      data.frame(
        group1 = cmp[1],
        group2 = cmp[2],
        x1 = match(cmp[1], levels(df$Genotype)),
        x2 = match(cmp[2], levels(df$Genotype)),
        y = y_pos[k],
        label = paste0(
          "P=",
          format_log_p(log_pv)
        )
      )
    }
  )
)

cap <- 0.018 * y_span

p_extfig7c <- ggplot(
  df,
  aes(
    x = Genotype,
    y = Expression,
    fill = Genotype
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.8,
    linewidth = 0.25
  ) +
  geom_boxplot(
    width = 0.10,
    fill = "white",
    colour = "black",
    outlier.shape = NA,
    linewidth = 0.25
  ) +
  geom_segment(
    data = pval_df,
    aes(
      x = x1,
      xend = x2,
      y = y,
      yend = y
    ),
    inherit.aes = FALSE,
    linewidth = 0.25
  ) +
  geom_segment(
    data = pval_df,
    aes(
      x = x1,
      xend = x1,
      y = y,
      yend = y - cap
    ),
    inherit.aes = FALSE,
    linewidth = 0.25
  ) +
  geom_segment(
    data = pval_df,
    aes(
      x = x2,
      xend = x2,
      y = y,
      yend = y - cap
    ),
    inherit.aes = FALSE,
    linewidth = 0.25
  ) +
  geom_text(
    data = pval_df,
    aes(
      x = (x1 + x2) / 2,
      y = y + P_TEXT_GAP,
      label = label
    ),
    inherit.aes = FALSE,
    family = FONT_FAMILY,
    size = FS_ANNOT / ggplot2::.pt,
    vjust = 0
  ) +
  scale_fill_manual(
    values = c(
      "A/A" = "#e74c3c",
      "A/G" = "#2ecc71",
      "G/G" = "#3498db"
    )
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0.03, 0.08)
    )
  ) +
  labs(
    x = "Genotype",
    y = "PSI1"
  ) +
  theme_classic(
    base_family = FONT_FAMILY,
    base_size = FS_AXIS_TEXT
  ) +
  theme(
    legend.position = "none",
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
    axis.text.x = element_text(size = 5.5),
    axis.ticks = element_line(
      linewidth = LINE_AXIS
    ),
    axis.line = element_line(
      linewidth = LINE_AXIS
    ),
    panel.grid = element_blank(),
    plot.margin = margin(2, 2, 2, 2, unit = "pt")
  )

save(
  p_extfig7c,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig7c.RData"
  )
)
