ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig2_common.R"))

DIR_F <- file.path(ROOT, "data", "lycgtexplot", "lead_qtl", "re")

read_eqtl_top_data <- function(data_dir) {
  tmp_list <- vector("list", length(TISSUES_FILE))

  for (ii in seq_along(TISSUES_FILE)) {
    tissue <- TISSUES_FILE[ii]

    a <- fread(
      file.path(
        data_dir,
        paste0("PCGsAndLncRNAalleqtl.", tissue, ".log2aFC.txt.gz")
      )
    )

    a <- a[, .(
      gene = phenotype_id,
      TSS = start_distance,
      maf = af,
      log2_aFC = log2_aFC,
      slope = slope
    )]

    a[, maf := ifelse(maf > 0.5, 1 - maf, maf)]
    a[, abs_log2_aFC := abs(log2_aFC)]
    a[, abs_slope := abs(slope)]

    gene_list <- fread(
      file.path(
        data_dir,
        "PCGsAndLncRNAalleqtl",
        paste0(tissue, ".cis_qtl.perm.eGene.list")
      ),
      header = FALSE
    )
    setnames(gene_list, 1, "gene")

    fa <- merge(a, gene_list[, .(gene)], by = "gene")
    fa[, tissue := TISSUE_MAP[tissue]]
    tmp_list[[ii]] <- fa
  }

  tmp <- rbindlist(tmp_list, use.names = TRUE, fill = TRUE)
  tmp[, tissue := factor(tissue, levels = TISSUE_ORDER)]
  tmp
}

dat_f <- read_eqtl_top_data(DIR_F)
label_frequency <- function(x) scales::number(x * 1e5, accuracy=0.01)

p_f <- ggplot(
  dat_f,
  aes(
    x = TSS,
    colour = tissue
  )
) +
  geom_density(
    linewidth = LINE_DATA,
    adjust = 1.5,
    show.legend = FALSE
  ) +
  scale_colour_manual(
    values = TISSUE_COLORS
  ) +
  scale_x_continuous(
    breaks = c(
      -1000000,
      -750000,
      -500000,
      -250000,
      0,
      250000,
      500000,
      750000,
      1000000
    ),
    labels = c(
      "-1M",
      "-750",
      "-500",
      "-250",
      "0",
      "250",
      "500",
      "750",
      "1M"
    ),
    expand = expansion(
      mult = c(0.01, 0.03)
    )
  ) +
  scale_y_continuous(
  labels = label_frequency
) +
  labs(
    x = "Cis-eQTL Distance to TSS (kb)",
    y = expression(Frequency~(10^{-5}))
  ) +
  theme_ng() +
  theme(
    legend.position = "none",
    plot.margin = margin(2, 9, 2, 2, unit = "pt")
  )

p_fig2f <- p_f

save(
  p_fig2f,
  file = file.path(OBJECT_DIR, "Fig2f.RData")
)
