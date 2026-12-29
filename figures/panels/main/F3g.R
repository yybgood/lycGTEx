ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig3_common.R"))

G_FILE <- "data/figures/coregulated_clusters/3.gene_cluster_violin_pcg.all.tissue.txt"

data_g <- read.table(
  G_FILE,
  header = FALSE
)

colnames(data_g) <- c(
  "Sample",
  "Group",
  "Value"
)

data_g$Group <- as.numeric(
  data_g$Group
)

data_g$Group3 <- ifelse(
  data_g$Group == 1,
  "1",
  ifelse(
    data_g$Group == 2,
    "2",
    ">2"
  )
)

data_g$Group3 <- factor(
  data_g$Group3,
  levels = c(
    "1",
    "2",
    ">2"
  )
)

wilcox_log_p_g <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  nx <- length(x); ny <- length(y)
  if (nx == 0 || ny == 0) return(NA_real_)
  ranks <- rank(c(x, y))
  ties <- as.numeric(table(ranks))
  n <- nx + ny
  variance <- nx*ny/12 * ((n+1) - sum(ties^3-ties)/(n*(n-1)))
  if (!is.finite(variance) || variance <= 0) return(NA_real_)
  centered <- sum(ranks[seq_len(nx)]) - nx*(nx+1)/2 - nx*ny/2
  z <- (centered - sign(centered)*0.5)/sqrt(variance)
  min(0, log(2) + stats::pnorm(-abs(z), log.p=TRUE))
}

comparisons_g <- list(c("1", "2"), c("2", ">2"), c("1", ">2"))
raw_log_p_g <- vapply(comparisons_g, function(groups) {
  wilcox_log_p_g(data_g$Value[data_g$Group3 == groups[1]],
                data_g$Value[data_g$Group3 == groups[2]])
}, numeric(1))
adjusted_log_p_g <- rep(NA_real_, length(raw_log_p_g))
valid_g <- which(!is.na(raw_log_p_g))
order_g <- valid_g[order(raw_log_p_g[valid_g], decreasing=TRUE)]
if (length(order_g)) {
  adjusted_log_p_g[order_g] <- pmin(0, cummin(raw_log_p_g[order_g] +
    log(length(raw_log_p_g)/rev(seq_along(order_g)))))
}
p12_g <- adjusted_log_p_g[1]
p2gt_g <- adjusted_log_p_g[2]
p1gt_g <- adjusted_log_p_g[3]

format_p_sci_g <- function(log_p) {
  if (is.na(log_p)) return("NA")
  if (!is.finite(log_p)) return("below numerical range")
  log10_p <- log_p/log(10)
  exponent <- floor(log10_p)
  mantissa <- round(10^(log10_p-exponent), 1)
  if (mantissa >= 10) {mantissa <- 1; exponent <- exponent+1}
  sprintf("%.1fe%+.0f", mantissa, exponent)
}

ymax_g <- max(
  data_g$Value,
  na.rm = TRUE
)

yrange_g <- diff(
  range(
    data_g$Value,
    na.rm = TRUE
  )
)

if (
  !is.finite(yrange_g) ||
  yrange_g == 0
) {
  yrange_g <- 1
}

pair_y_g <- c(
  ymax_g + 0.13 * yrange_g,
  ymax_g + 0.31 * yrange_g,
  ymax_g + 0.49 * yrange_g
)

pair_annotations_g <- c(
  paste0(
    "P = ",
    format_p_sci_g(p12_g)
  ),
  paste0(
    "P = ",
    format_p_sci_g(p2gt_g)
  ),
  paste0(
    "P = ",
    format_p_sci_g(p1gt_g)
  )
)

p_g <- ggplot(
  data_g,
  aes(
    x = Group3,
    y = Value,
    fill = Group3
  )
) +

  geom_violin(
    trim = FALSE,
    linewidth = 0.25
  ) +

  geom_boxplot(
    width = 0.10,
    outlier.shape = NA,
    colour = "black",
    fill = "white",
    linewidth = 0.25
  ) +

  scale_fill_manual(
    values = c(
      "1" = "#A3DAC9",
      "2" = "#FDBBA1",
      ">2" = "#BBC6E0"
    )
  ) +

  labs(
    x = "Co‑regulated eGenes per cis‑eQTL",
    y = expression("|aFC(" * log[2] * ")|")
  ) +

  ggpubr::stat_pvalue_manual(
    data.frame(
      group1 = c(
        "1",
        "2",
        "1"
      ),
      group2 = c(
        "2",
        ">2",
        ">2"
      ),
      y.position = pair_y_g,
      label = pair_annotations_g
    ),
    label = "label",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.01,
    bracket.size = 0.30,
    vjust = -0.5,  # Keep P-value text above the bracket line.
    size = FS_ANNOT / ggplot2::.pt,
    family = FONT_FAMILY
  ) +

  coord_cartesian(
    ylim = c(
      NA,
      ymax_g + 0.66 * yrange_g
    ),
    clip = "off"
  ) +

  theme_ng() +

  theme(
    legend.position = "none",
    plot.margin = margin(
      3, 3, 2, 2,
      unit = "pt"
    )
  )

p_fig3g <- p_g

save(
  p_fig3g,
  file = file.path(OBJECT_DIR, "Fig3g.RData")
)
