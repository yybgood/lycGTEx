source("figures/common/values.R", encoding="UTF-8")

ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig2_common.R"))

DIR_G <- file.path(ROOT, "data", "lycgtexplot", "ase", "src")

tissue_g <- "muscle"
n_sample_g <- fig_values("n_8", 8)[2]

ase_g <- fread(file.path(DIR_G, paste0(tissue_g, ".permu.results.txt")))
ase_g <- ase_g[
  var_het_n >= 10 &
    var_het_pval < 0.05
]

aseafc_g <- ase_g[, .(
  id = paste(gene, var_id, sep = "_"),
  ASEafc = var_het_afc,
  ASEafc_lower = var_het_afc_lower,
  ASEafc_upper = var_het_afc_upper,
  CI_width = var_het_afc_upper - var_het_afc_lower
)]

slope_g <- fread(
  file.path(DIR_G, paste0(tissue_g, ".cis_qtl.mark.perm.txt.gz"))
)
slope_g <- slope_g[, c(1, 7, 14), with = FALSE]
slope_g$id <- paste0(slope_g[[1]], "_", slope_g[[2]])

afc_g <- fread(
  file.path(
    DIR_G,
    paste0("PCGsAndLncRNAalleqtl.", tissue_g, ".log2aFC.txt.gz")
  )
)
afc_g <- afc_g[, c(1, 7, 20), with = FALSE]
afc_g$id <- paste0(afc_g[[1]], "_", afc_g[[2]])

if (!"slope" %in% names(slope_g)) {
  setnames(slope_g, names(slope_g)[3], "slope")
}
if (!"log2_aFC" %in% names(afc_g)) {
  setnames(afc_g, names(afc_g)[3], "log2_aFC")
}

df_g <- merge(aseafc_g, slope_g[, .(id, slope)], by = "id")
df_g <- merge(df_g, afc_g[, .(id, log2_aFC)], by = "id")

ct_g <- cor.test(
  df_g$ASEafc,
  df_g$slope,
  method = "spearman",
  exact = FALSE
)

rho_g <- unname(ct_g$estimate)
p_g_value <- ct_g$p.value

format_p_g <- function(p) {
  if (p == 0) return("<1e-308")
  if (p < 1e-308) return("<1e-308")
  if (p < 0.001) return(formatC(p, format = "e", digits = 1))
  sprintf("%.3f", p)
}

stats_label_g <- paste0(
  "ρ = ", sprintf("%.2f", rho_g),
  ", P = ", format_p_g(p_g_value)
)

m_g <- sum(complete.cases(df_g$ASEafc, df_g$slope))

p_g <- ggplot(
  df_g,
  aes(x = slope, y = ASEafc)
) +
  geom_pointdensity(
    size = 0.75,
    alpha = 0.70,
    adjust = 0.3
  ) +
  scale_color_viridis_c(
    option = "inferno",
    breaks = scales::pretty_breaks(n = 4),
    guide = guide_colorbar(
      title.position = "top",
      barwidth = unit(2, "mm"),
      barheight = unit(13, "mm"),
      title.theme = element_text(
        family = FONT_FAMILY,
        size = FS_LEGEND
      ),
      label.theme = element_text(
        family = FONT_FAMILY,
        size = FS_LEGEND
      )
    )
  ) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    colour = "red",
    linewidth = LINE_DATA,
    se = TRUE,
    fill = "grey80"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "grey65",
    linewidth = 0.30
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey65",
    linewidth = 0.30
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    label = stats_label_g,
    hjust = -0.05,
    vjust = 1.4,
    family = FONT_FAMILY,
    size = FS_ANNOT / ggplot2::.pt
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    label = paste0("N = ", n_sample_g),
    hjust = -0.05,
    vjust = 2.8,
    family = FONT_FAMILY,
    size = FS_ANNOT / ggplot2::.pt
  ) +
  labs(
    x = "TensorQTL slope",
    y = "Muscle ASE aFC",
    colour = "Density"
  ) +
  theme_ng() +
  theme(
      legend.ticks = element_line(colour = "white", linewidth = 0.3),
      legend.axis.line = element_line(colour = NA),
    legend.position = "right",
    legend.justification = "top",
    legend.title = element_text(hjust = 0.5),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(2, 5, 2, 2, unit = "pt")
  )

p_fig2g <- p_g

save(
  p_fig2g,
  file = file.path(OBJECT_DIR, "Fig2g.RData")
)
