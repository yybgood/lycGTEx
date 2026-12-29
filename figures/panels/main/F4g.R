ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig4_common.R"))

G_FILE <- "data/figures/locus_examples/WSD.tpm.txt"

g_df <- read.table(
  G_FILE,
  header = FALSE
)

colnames(g_df) <- c(
  "Sample",
  "Genotype",
  "Expression"
)

g_df$Genotype <- factor(
  g_df$Genotype,
  levels = c("C/C", "T/C", "T/T")
)

g_comparisons <- list(
  c("C/C", "T/C"),
  c("T/C", "T/T"),
  c("C/C", "T/T")
)

g_y_max <- max(
  g_df$Expression,
  na.rm = TRUE
)

g_y_pos <- c(
  g_y_max * 1.10,
  g_y_max * 1.32,
  g_y_max * 1.54
)

g_pval_df <- bind_rows(
  lapply(
    seq_along(g_comparisons),
    function(k) {

      cmp <- g_comparisons[[k]]

      x1 <- g_df$Expression[
        g_df$Genotype == cmp[1]
      ]

      x2 <- g_df$Expression[
        g_df$Genotype == cmp[2]
      ]

      pv <- wilcox.test(
        x1,
        x2,
        exact = FALSE,
        correct = FALSE
      )$p.value

      data.frame(
        group1 = cmp[1],
        group2 = cmp[2],
        x1 = match(cmp[1], levels(g_df$Genotype)),
        x2 = match(cmp[2], levels(g_df$Genotype)),
        y = g_y_pos[k],
        label = paste0(
          "P=",
          formatC(
            pv,
            format = "e",
            digits = 2
          )
        )
      )
    }
  )
)

g_cap <- 0.018 * g_y_max

p_g <- ggplot(
  g_df,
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
    data = g_pval_df,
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
    data = g_pval_df,
    aes(
      x = x1,
      xend = x1,
      y = y,
      yend = y - g_cap
    ),
    inherit.aes = FALSE,
    linewidth = 0.25
  ) +
  geom_segment(
    data = g_pval_df,
    aes(
      x = x2,
      xend = x2,
      y = y,
      yend = y - g_cap
    ),
    inherit.aes = FALSE,
    linewidth = 0.25
  ) +
  geom_text(
    data = g_pval_df,
    aes(
      x = (x1 + x2) / 2,
      y = y + 0.08 * g_y_max,
      label = label
    ),
    inherit.aes = FALSE,
    family = FONT_FAMILY,
    size = 4.6 / ggplot2::.pt,
    vjust = 0
  ) +
  scale_fill_manual(
    values = c(
      "C/C" = "#e74c3c",
      "T/C" = "#2ecc71",
      "T/T" = "#3498db"
    )
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0.05, 0.10)
    )
  ) +
  labs(
    x = "Genotypes",
    y = "PSI"
  ) +
  theme_ng() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 5.5),
    axis.title.x = element_text(size = FS_AXIS_TITLE),
    plot.margin = margin(2, 2, 2, 2, unit = "pt")
  )

p_fig4g <- p_g

save(
  p_fig4g,
  file = file.path(OBJECT_DIR, "Fig4g.RData")
)
