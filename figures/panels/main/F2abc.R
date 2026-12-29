source("figures/common/values.R", encoding="UTF-8")

ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig2_common.R"))

DIR_ABC <- file.path(ROOT, "data", "lycgtexplot", "cis_gene_counts", "re")

sample_number_abc <- data.frame(
  tissue = TISSUE_ORDER,
  sampleNum = fig_values("n_8", 8)
)

abc_type_dir <- c(
  "Cis-eQTL"  = "gene",
  "Cis-sQTL"  = "PSI",
  "Cis-3'aQTL" = "3a"
)

build_abc_data <- function(qtl_label) {
  type_dir <- unname(abc_type_dir[qtl_label])
  dat_dir <- file.path(DIR_ABC, type_dir)

  genesrcCount <- fread(
    file.path(dat_dir, "exp.upset.txt"),
    header = TRUE,
    sep = "\t"
  )

  geneCount <- fread(
    file.path(dat_dir, "qtl.eGene.upset.txt"),
    header = TRUE,
    sep = "\t"
  )

  genesrc_mat <- as.data.frame(genesrcCount[, -1, with = FALSE])
  gene_mat    <- as.data.frame(geneCount[, -1, with = FALSE])

  colnames(genesrc_mat) <- unname(TISSUE_MAP[colnames(genesrc_mat)])
  colnames(gene_mat)    <- unname(TISSUE_MAP[colnames(gene_mat)])

  genesrcnum <- data.frame(
    tissue = colnames(genesrc_mat),
    srcgenenum = colSums(genesrc_mat)
  )

  geneNum <- data.frame(
    tissue = colnames(gene_mat),
    geneNum = colSums(gene_mat)
  )

  out <- sample_number_abc %>%
    left_join(geneNum, by = "tissue") %>%
    left_join(genesrcnum, by = "tissue") %>%
    mutate(
      ratio = geneNum / srcgenenum,
      tissue = factor(tissue, levels = TISSUE_ORDER),
      colour = unname(TISSUE_COLORS[as.character(tissue)])
    )

  out
}

build_abc_plot <- function(qtl_label) {
  dat <- build_abc_data(qtl_label)

  panel_title <- dplyr::recode(
    qtl_label,
    "Cis-eQTL" = "cis-eGenes",
    "Cis-sQTL" = "cis-sGenes",
    "Cis-3'aQTL" = "cis-3’aGenes"
  )

  ggpubr::ggscatter(
    dat,
    x = "sampleNum",
    y = "ratio",
    color = "colour",
    fill = "colour",
    shape = 21,
    size = 2.0,
    conf.int = TRUE,
    cor.method = "spearman",
    xlab = "Sample size",
    ylab = "Proportion"
  ) +
    ggtitle(panel_title) +
    ggpubr::stat_cor(
      method = "spearman",
      aes(
        label = paste(
          gsub("R", "rho", after_stat(r.label)),
          after_stat(p.label),
          sep = "~`,`~"
        )
      ),
      label.x.npc = "left",
      label.y.npc = "top",
      size = FS_ANNOT / ggplot2::.pt
    ) +
    scale_color_identity() +
    scale_fill_identity() +
    theme_ng() +
    theme(
      legend.position = "none",
      plot.title = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TITLE,
        face = "plain",
        colour = "black",
        hjust = 0.5
      ),
      plot.margin = margin(2, 2, 2, 2, unit = "pt")
    )
}

p_a <- build_abc_plot("Cis-eQTL")
p_b <- build_abc_plot("Cis-sQTL")
p_c <- build_abc_plot("Cis-3'aQTL")

legend_df <- data.frame(
  tissue = factor(
    TISSUE_ORDER,
    levels = TISSUE_ORDER
  ),
  x = 1,
  y = 1
)

legend_plot <- ggplot(
  legend_df,
  aes(
    x = x,
    y = y,
    fill = tissue
  )
) +
  geom_point(
    shape = 22,
    size = 2.4,
    colour = NA

  ) +
  scale_fill_manual(
    values = TISSUE_COLORS,
    breaks = TISSUE_ORDER
  ) +
  guides(
    fill = guide_legend(
      title = NULL,
      ncol = 1,
      byrow = TRUE,
      override.aes = list(
        shape = 22,
        size = 3.2

      )
    )
  ) +
  theme_void(base_family = FONT_FAMILY) +
  theme(
    legend.position = "right",
    legend.text = element_text(
      family = FONT_FAMILY,
      size = FS_LEGEND,
      colour = "black"
    ),
    legend.key.width = unit(2.8, "mm"),
    legend.key.height = unit(2.8, "mm"),
    legend.spacing.y = unit(0, "mm"),
    legend.key.spacing.y = unit(0, "mm"),
    legend.margin = margin(0, 0, 0, 0)
  )

shared_tissue_legend <- cowplot::get_legend(legend_plot)

p_tissue_legend <- ggdraw() +
  draw_grob(
    shared_tissue_legend,
    x = 0,
    y = 0.08,
    width = 1,
    height = 0.84
  )

p_fig2a <- p_a
p_fig2b <- p_b
p_fig2c <- p_c
p_fig2_tissue_legend <- p_tissue_legend

save(
  p_fig2a,
  p_fig2b,
  p_fig2c,
  p_fig2_tissue_legend,
  file = file.path(OBJECT_DIR, "Fig2abc.RData")
)
