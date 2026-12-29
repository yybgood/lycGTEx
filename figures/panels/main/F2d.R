ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig2_common.R"))

DIR_D <- file.path(ROOT, "data", "lycgtexplot", "lead_qtl", "src")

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

remove_outliers_iqr_d <- function(df, column) {
  out <- lapply(split(df, df$tissue), function(d) {
    x <- d[[column]]
    q1 <- quantile(x, 0.25, na.rm = TRUE)
    q3 <- quantile(x, 0.75, na.rm = TRUE)
    iqr <- q3 - q1
    lower <- q1 - 1.5 * iqr
    upper <- q3 + 1.5 * iqr
    d[x >= lower & x <= upper, , drop = FALSE]
  })
  bind_rows(out)
}

get_smooth_cdf_d <- function(df, var = "abs_log2_aFC") {

  tissues <- unique(df$tissue)

  all_cdfs <- lapply(tissues, function(tis) {

    vec <- df[
      tissue == tis,
      ..var
    ][[1]]

    vec <- vec[
      is.finite(vec)
    ]

    if (length(vec) < 2) {
      return(NULL)
    }

    d <- density(
      vec,
      n = 512,
      from = min(vec, na.rm = TRUE),
      to = max(vec, na.rm = TRUE),
      bw = "nrd0"
    )

    cdf <- cumsum(d$y)
    cdf <- cdf / max(cdf)

    data.frame(
      x = d$x,
      y = cdf,
      tissue = tis
    )
  })

  all_cdfs <- all_cdfs[
    !vapply(all_cdfs, is.null, logical(1))
  ]

  do.call(
    rbind,
    all_cdfs
  )
}

dat_d <- read_eqtl_top_data(DIR_D)
afc_d <- dat_d[dat_d$abs_log2_aFC > 0, ]
afc_d <- remove_outliers_iqr_d(afc_d, "abs_log2_aFC")
cdf_d <- get_smooth_cdf_d(afc_d)

p_d <- ggplot(
  cdf_d,
  aes(x = x, y = y, colour = tissue)
) +
  geom_line(linewidth = LINE_DATA) +
  scale_colour_manual(
    values = TISSUE_COLORS,
    breaks = TISSUE_ORDER,
    drop = FALSE
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  labs(
    x = "Cis-eQTL |aFC (log₂)|",
    y = "Cumulative proportion"
  ) +
  theme_ng() +
  theme(legend.position = "none")

p_fig2d <- p_d

save(
  p_fig2d,
  file = file.path(OBJECT_DIR, "Fig2d.RData")
)
