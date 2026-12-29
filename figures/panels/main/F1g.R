ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig1_common.R"))

G_MAF_FILE <- "data/lycgtexplot/4.DNAmaf/ID.SNP.AF.txt"

data_g <- fread(G_MAF_FILE, header = FALSE)
colnames(data_g) <- c("snp", "ref", "alt", "MAF")

maf_g <- as.numeric(data_g$MAF)
maf_g <- maf_g[!is.na(maf_g)]
maf_g <- ifelse(maf_g > 0.5, 1 - maf_g, maf_g)
maf_g <- maf_g[maf_g > 0.05]

median_g <- median(maf_g)
mean_g   <- mean(maf_g)
ci_g     <- quantile(maf_g, c(0.025, 0.975))

dens_g <- density(maf_g, adjust = 2)

p_g <- ggplot(data.frame(MAF = maf_g), aes(x = MAF)) +
  annotate(
    "rect",
    xmin = ci_g[1], xmax = ci_g[2],
    ymin = -Inf, ymax = Inf,
    alpha = 0.15,
    fill = "skyblue"
  ) +
  geom_density(
    colour = "black",
    linewidth = LINE_DATA,
    adjust = 2,
    trim = TRUE
  ) +
  geom_vline(
    xintercept = median_g,
    colour = "red",
    linewidth = 0.35,
    linetype = "dashed"
  ) +
  geom_vline(
    xintercept = mean_g,
    colour = "blue",
    linewidth = 0.35,
    linetype = "dashed"
  ) +
  annotate(
    "text",
    x = median_g,
    y = max(dens_g$y) * 0.80,
    label = paste0("Median=", round(median_g, 3)),
    family = FONT_FAMILY,
    size = FS_ANNOT / ggplot2::.pt,
    colour = "red",
    hjust = -0.10
  ) +
  annotate(
    "text",
    x = mean_g,
    y = max(dens_g$y) * 0.60,
    label = paste0("Mean=", round(mean_g, 3)),
    family = FONT_FAMILY,
    size = FS_ANNOT / ggplot2::.pt,
    colour = "blue",
    hjust = -0.10
  ) +
  scale_x_continuous(
    breaks = c(0.1, 0.2, 0.3, 0.4, 0.5),
    limits = c(0.05, 0.50),
    expand = expansion(add = c(0.005, 0.015))
  ) +
  labs(
    x = "MAF",
    y = "Frequency"
  ) +
  theme_ng() +
  theme(
    plot.margin = margin(
      2, 6, 2, 2,
      unit = "pt"
    )
  )

p_fig1g <- p_g

save(
  p_fig1g,
  file = file.path(OBJECT_DIR, "Fig1g.RData")
)
