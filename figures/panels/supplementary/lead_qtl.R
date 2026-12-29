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

DIR_AFC <- file.path(ROOT, "data", "lycgtexplot", "lead_qtl", "src")
DIR_TSS_MAF <- file.path(ROOT, "data", "lycgtexplot", "lead_qtl", "re")

QTL_FILE_PREFIX <- c(
  "Cis-eQTL"   = "PCGsAndLncRNAalleqtl",
  "Cis-sQTL"   = "leafcutterSqtl",
  "Cis-3'aQTL" = "3utr"
)

read_top_data <- function(data_dir, qtl_label) {
  prefix <- unname(QTL_FILE_PREFIX[qtl_label])
  tmp_list <- vector("list", length(TISSUES_FILE))

  for (ii in seq_along(TISSUES_FILE)) {
    tissue <- TISSUES_FILE[ii]

    x <- fread(
      file.path(
        data_dir,
        paste0(prefix, ".", tissue, ".log2aFC.txt.gz")
      )
    )

    gene_col <- if (qtl_label == "Cis-eQTL") {
      "phenotype_id"
    } else {
      "group_id"
    }

    x <- x[, .(
      gene = get(gene_col),
      TSS = start_distance,
      maf = af,
      log2_aFC = log2_aFC,
      slope = slope
    )]

    x[, maf := ifelse(maf > 0.5, 1 - maf, maf)]
    x[, abs_log2_aFC := abs(log2_aFC)]
    x[, abs_slope := abs(slope)]

    gene_list <- fread(
      file.path(
        data_dir,
        prefix,
        paste0(tissue, ".cis_qtl.perm.eGene.list")
      ),
      header = FALSE
    )
    setnames(gene_list, 1, "gene")

    fa <- merge(x, gene_list[, .(gene)], by = "gene")
    fa[, tissue := TISSUE_MAP[tissue]]
    tmp_list[[ii]] <- fa
  }

  tmp <- rbindlist(tmp_list, use.names = TRUE, fill = TRUE)
  tmp[, tissue := factor(tissue, levels = TISSUE_ORDER)]
  tmp
}

remove_outliers_iqr <- function(df, column) {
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

get_smooth_cdf <- function(df, var = "abs_log2_aFC") {
  tissues <- unique(df$tissue)

  all_cdfs <- lapply(tissues, function(tis) {
    vec <- df[df$tissue == tis, var, drop = TRUE]
    vec <- vec[is.finite(vec)]

    if (length(vec) < 2) return(NULL)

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

  all_cdfs <- all_cdfs[!vapply(all_cdfs, is.null, logical(1))]
  do.call(rbind, all_cdfs)
}

build_afc_cdf <- function(qtl_label) {
  dat <- read_top_data(DIR_AFC, qtl_label)
  dat <- dat[dat$abs_log2_aFC > 0, ]
  dat <- remove_outliers_iqr(dat, "abs_log2_aFC")
  cdf <- get_smooth_cdf(dat)

  ggplot(
    cdf,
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
      x = paste0(qtl_label, " |aFC (log₂)|"),
      y = "Cumulative proportion"
    ) +
    theme_ng() +
    theme(legend.position = "none")
}

build_tss_density <- function(qtl_label) {
  dat <- read_top_data(DIR_TSS_MAF, qtl_label)

  ggplot(
    dat,
    aes(x = TSS, colour = tissue)
  ) +
    geom_density(
      linewidth = LINE_DATA,
      adjust = 1.5,
      show.legend = FALSE
    ) +
    scale_colour_manual(
      values = TISSUE_COLORS,
      breaks = TISSUE_ORDER,
      drop = FALSE
    ) +
    scale_x_continuous(
      breaks = c(
        -1000000, -750000, -500000, -250000,
        0,
        250000, 500000, 750000, 1000000
      ),
      labels = c(
        "-1M", "-750K", "-500K", "-250K",
        "0",
        "250K", "500K", "750K", "1M"
      ),
      expand = expansion(mult = c(0.01, 0.01))
    ) +
    scale_y_continuous(labels = scales::percent) +
    labs(
      x = paste0(qtl_label, " Distance to TSS (bp)"),
      y = "Density"
    ) +
    theme_ng() +
    theme(legend.position = "none")
}

build_maf_density <- function(qtl_label) {
  dat <- read_top_data(DIR_TSS_MAF, qtl_label)

  ggplot(
    dat,
    aes(x = maf, colour = tissue)
  ) +
    geom_density(
      linewidth = LINE_DATA,
      adjust = 1.5,
      show.legend = FALSE
    ) +
    scale_colour_manual(
      values = TISSUE_COLORS,
      breaks = TISSUE_ORDER,
      drop = FALSE
    ) +
    labs(
      x = paste0(qtl_label, " MAF"),
      y = "Density"
    ) +
    theme_ng() +
    theme(legend.position = "none")
}

p_sup_pending_eqtl_maf <- build_maf_density("Cis-eQTL")
p_sup_pending_sqtl_tss <- build_tss_density("Cis-sQTL")
p_sup_pending_sqtl_maf <- build_maf_density("Cis-sQTL")
p_sup_pending_3aqtl_tss <- build_tss_density("Cis-3'aQTL")
p_sup_pending_3aqtl_maf <- build_maf_density("Cis-3'aQTL")

save(
  p_sup_pending_eqtl_maf,
  file = file.path(
    OBJECT_DIR,
    "SupFig_pending_Cis-eQTL_MAF_topQTL.RData"
  )
)
save(
  p_sup_pending_sqtl_tss,
  file = file.path(
    OBJECT_DIR,
    "SupFig_pending_Cis-sQTL_TSS_topQTL.RData"
  )
)
save(
  p_sup_pending_sqtl_maf,
  file = file.path(
    OBJECT_DIR,
    "SupFig_pending_Cis-sQTL_MAF_topQTL.RData"
  )
)
save(
  p_sup_pending_3aqtl_tss,
  file = file.path(
    OBJECT_DIR,
    "SupFig_pending_Cis-3aQTL_TSS_topQTL.RData"
  )
)
save(
  p_sup_pending_3aqtl_maf,
  file = file.path(
    OBJECT_DIR,
    "SupFig_pending_Cis-3aQTL_MAF_topQTL.RData"
  )
)
