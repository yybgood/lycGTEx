source("figures/common/values.R", encoding="UTF-8")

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

DIR_G <- file.path(ROOT, "data", "lycgtexplot", "ase", "src")

ASE_SAMPLE_NUMBER <- setNames(fig_values("n_8", 8)[c(3,5,6,2,1)],
  c("liver","intestine","kidney","muscle","splenic"))

ASE_TISSUE_LABEL <- c(
  liver = "Liver",
  intestine = "Intestine",
  kidney = "Kidney",
  muscle = "Muscle",
  splenic = "Spleen"
)

format_p_ase <- function(p) {
  if (p == 0) return("<1e-308")
  if (p < 1e-308) return("<1e-308")
  if (p < 0.001) return(formatC(p, format = "e", digits = 1))
  sprintf("%.3f", p)
}

build_ase_plot <- function(tissue) {
  n_sample <- unname(ASE_SAMPLE_NUMBER[tissue])
  tissue_label <- unname(ASE_TISSUE_LABEL[tissue])

  ase <- fread(
    file.path(DIR_G, paste0(tissue, ".permu.results.txt"))
  )

  ase <- ase[
    var_het_n >= 10 &
      var_het_pval < 0.05
  ]

  aseafc <- ase[, .(
    id = paste(gene, var_id, sep = "_"),
    ASEafc = var_het_afc,
    ASEafc_lower = var_het_afc_lower,
    ASEafc_upper = var_het_afc_upper,
    CI_width = var_het_afc_upper - var_het_afc_lower
  )]

  slope <- fread(
    file.path(
      DIR_G,
      paste0(tissue, ".cis_qtl.mark.perm.txt.gz")
    )
  )
  slope <- slope[, c(1, 7, 14), with = FALSE]
  slope$id <- paste0(slope[[1]], "_", slope[[2]])

  afc <- fread(
    file.path(
      DIR_G,
      paste0(
        "PCGsAndLncRNAalleqtl.",
        tissue,
        ".log2aFC.txt.gz"
      )
    )
  )
  afc <- afc[, c(1, 7, 20), with = FALSE]
  afc$id <- paste0(afc[[1]], "_", afc[[2]])

  if (!"slope" %in% names(slope)) {
    setnames(slope, names(slope)[3], "slope")
  }

  if (!"log2_aFC" %in% names(afc)) {
    setnames(afc, names(afc)[3], "log2_aFC")
  }

  df <- merge(
    aseafc,
    slope[, .(id, slope)],
    by = "id"
  )

  df <- merge(
    df,
    afc[, .(id, log2_aFC)],
    by = "id"
  )

  ct <- cor.test(
    df$ASEafc,
    df$slope,
    method = "spearman",
    exact = FALSE
  )

  rho <- unname(ct$estimate)
  p_value <- ct$p.value

  stats_label <- paste0(
    "ρ = ",
    sprintf("%.2f", rho),
    ", P = ",
    format_p_ase(p_value)
  )

  m <- sum(
    complete.cases(
      df$ASEafc,
      df$slope
    )
  )

  x_mean <- mean(df$slope, na.rm = TRUE)
  y_mean <- mean(df$ASEafc, na.rm = TRUE)

  slope_val <- rho * (
    sd(df$ASEafc, na.rm = TRUE) /
      sd(df$slope, na.rm = TRUE)
  )

  intercept_val <- y_mean - slope_val * x_mean

  ggplot(
    df,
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
      label = stats_label,
      hjust = -0.05,
      vjust = 1.4,
      family = FONT_FAMILY,
      size = FS_ANNOT / ggplot2::.pt
    ) +
    annotate(
      "text",
      x = -Inf,
      y = Inf,
      label = paste0(
        "N = ",
        n_sample
      ),
      hjust = -0.05,
      vjust = 2.8,
      family = FONT_FAMILY,
      size = FS_ANNOT / ggplot2::.pt
    ) +
    labs(
      x = "TensorQTL slope",
      y = paste0(tissue_label, " ASE aFC"),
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
}

p_extfig2f <- build_ase_plot("liver")
p_extfig2g <- build_ase_plot("intestine")
p_extfig2h <- build_ase_plot("kidney")
p_extfig2i <- build_ase_plot("splenic")

save(
  p_extfig2f,
  file = file.path(OBJECT_DIR, "ExtendedDataFig2f.RData")
)
save(
  p_extfig2g,
  file = file.path(OBJECT_DIR, "ExtendedDataFig2g.RData")
)
save(
  p_extfig2h,
  file = file.path(OBJECT_DIR, "ExtendedDataFig2h.RData")
)
save(
  p_extfig2i,
  file = file.path(OBJECT_DIR, "ExtendedDataFig2i.RData")
)
