ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig1_common.R"))

DIR_E <- "data/figures/features/LYC_plot/gene/gene_length/"

tissues_order_e <- c(
  "Spleen", "Muscle", "Liver", "Brain",
  "Intestine", "Kidney", "Gill", "Skin"
)

tissues_files_e <- c(
  "spleen", "muscle", "liver", "brain",
  "intestine", "kidney", "gill", "skin"
)

read_and_process_e <- function(file) {
  x <- read.table(file, header = FALSE, sep = "")
  v <- x[, 2]
  v[v > 0]
}

combined_e <- data.frame()
signif_e <- data.frame()

for (ii in seq_along(tissues_order_e)) {
  tissue_name <- tissues_order_e[ii]
  tissue_file <- tissues_files_e[ii]

  all_values <- read_and_process_e(
    file.path(DIR_E, paste0(tissue_file, "_express.txt"))
  )
  unex_values <- read_and_process_e(
    file.path(DIR_E, paste0(tissue_file, "_unexpress.txt"))
  )

  combined_e <- bind_rows(
    combined_e,
    data.frame(
      Value = c(all_values, unex_values),
      Group = factor(
        rep(
          c("All", "Unexpressed"),
          c(length(all_values), length(unex_values))
        ),
        levels = c("All", "Unexpressed")
      ),
      Tissue = factor(
        tissue_name,
        levels = tissues_order_e
      )
    )
  )

  wr <- wilcox.test(
    all_values,
    unex_values,
    exact = FALSE,
    correct = FALSE
  )

  n1 <- length(all_values)
  n2 <- length(unex_values)
  T_val <- as.numeric(wr$statistic)
  mu <- n1 * n2 / 2
  sigma <- sqrt(n1 * n2 * (n1 + n2 + 1) / 12)
  z <- (T_val - mu) / sigma

  z_mpfr <- mpfr(z, precBits = 200)
  p_mpfr <- 2 * pnorm(-abs(z_mpfr), lower.tail = TRUE)

  signif_e <- bind_rows(
    signif_e,
    data.frame(
      Tissue = tissue_name,
      p_string = paste0(
        "p=",
        formatMpfr(p_mpfr, digits = 2)
      )
    )
  )
}

signif_e <- signif_e %>%
  mutate(
    x = match(Tissue, tissues_order_e),
    xmin = x - 0.28,
    xmax = x + 0.28,
    y_bracket = 70000,
    y_label = 76000
  )

decor_e <- data.frame(
  Tissue = tissues_order_e,
  x = seq_along(tissues_order_e),
  y = -4500,
  col = tissue_colors[tissues_order_e]
)

p_e <- ggplot() +
  geom_boxplot(
    data = combined_e,
    aes(x = Tissue, y = Value, fill = Group),
    width = 0.68,
    outlier.shape = NA,
    linewidth = 0.30
  ) +
  geom_segment(
    data = signif_e,
    aes(
      x = xmin, xend = xmax,
      y = y_bracket, yend = y_bracket
    ),
    linewidth = 0.25
  ) +
  geom_text(
    data = signif_e,
    aes(
      x = x,
      y = y_label,
      label = p_string
    ),
    angle = 90,
    size = FS_ANNOT / ggplot2::.pt,
    family = FONT_FAMILY
  ) +
  geom_point(
    data = decor_e,
    aes(x = x, y = y, colour = col),
    size = 1.5,
    inherit.aes = FALSE
  ) +
  scale_colour_identity() +
  scale_fill_manual(
    values = c(
      "All" = "#EE3110",
      "Unexpressed" = "#E4E41A"
    ),
    name = NULL
  ) +
  scale_y_continuous(
    breaks = c(0, 25000, 50000, 75000, 100000),
    labels = c("0", "25", "50", "75", "100"),
    limits = c(-9000, 100000),
    expand = expansion(mult = c(0, 0))
  ) +

  coord_cartesian(
    ylim = c(0, 100000),
    clip = "off"
  ) +
  labs(
    x = NULL,
    y = "Gene length (kb)"
  ) +
  theme_ng() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_line(
      colour = "black",
      linewidth = LINE_AXIS
    ),

    legend.position = c(0.5, 0.98),
    legend.justification = c(0.5, 1),
    legend.direction = "horizontal",

    legend.key.height = unit(2.5, "mm"),
    legend.key.width = unit(4, "mm"),
    legend.margin = margin(0, 0, 0, 0)

  )

p_fig1e <- p_e

save(
  p_fig1e,
  file = file.path(OBJECT_DIR, "Fig1e.RData")
)
