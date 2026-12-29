options(scipen = 999)

library(ggplot2)
library(dplyr)
library(cowplot)

ROOT <- "."

MASHR_ROOT <- file.path(ROOT, "data", "lycgtexplot", "mashr_afc")

MATRIX_BASE_DIR <- file.path(
  MASHR_ROOT,
  "PCGsAndLncRNA_shared_groups"
)

STATS_BASE_DIR <- file.path(
  MASHR_ROOT,
  "eqtl_tpm"
)

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")

dir.create(
  OBJECT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

TARGET_GENE <- "LYC20345"
TARGET_SNP  <- "chr5_3861817"

tissues <- c(
  "liver",
  "muscle",
  "splenic",
  "intestine",
  "kidney",
  "brain",
  "skin",
  "gill"
)

tissue_labels <- c(
  "splenic"   = "Spleen",
  "muscle"    = "Muscle",
  "liver"     = "Liver",
  "brain"     = "Brain",
  "intestine" = "Intestine",
  "kidney"    = "Kidney",
  "gill"      = "Gill",
  "skin"      = "Skin"
)

tissue_colors <- c(
  "Spleen"    = "#8D7451",
  "Muscle"    = "#7E227E",
  "Liver"     = "#374E5A",
  "Brain"     = "#45BA74",
  "Intestine" = "#EA7E11",
  "Kidney"    = "#EF5142",
  "Gill"      = "#E2758C",
  "Skin"      = "#F29B80"
)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_LEGEND     <- 6
FS_ANNOT      <- 6

LINE_AXIS <- 0.18
LINE_DATA <- 0.26

expr_mean <- setNames(
  rep(NA_real_, length(tissues)),
  tissues
)

for (tiss in tissues) {

  stats_path <- file.path(
    STATS_BASE_DIR,
    paste0(
      tiss,
      "_gene_stats.txt"
    )
  )

  if (!file.exists(stats_path)) {
    stop(
      "Required expression stats file missing: ",
      stats_path
    )
  }

  tiss_stats <- read.table(
    stats_path,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  hit <- tiss_stats[
    tiss_stats$Geneid == TARGET_GENE,
    ,
    drop = FALSE
  ]

  if (nrow(hit) > 0) {
    expr_mean[tiss] <- as.numeric(
      hit$Mean[1]
    )
  }
}

target_row <- NULL
target_group <- NA_integer_
target_matrix_file <- NA_character_

for (g in 1:8) {

  matrix_file <- file.path(
    MATRIX_BASE_DIR,
    paste0(
      "shared_",
      g,
      "_afc_matrix_geneNamed.txt"
    )
  )

  if (!file.exists(matrix_file)) {
    matrix_file <- file.path(
      MATRIX_BASE_DIR,
      paste0(
        "shared_",
        g,
        "_afc_matrix.txt"
      )
    )
  }

  if (!file.exists(matrix_file)) {
    next
  }

  afc_data <- read.table(
    matrix_file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    na.strings = "NA",
    stringsAsFactors = FALSE
  )

  if (
    !all(
      c(
        "phenotype_id",
        "variant_id"
      ) %in% colnames(afc_data)
    )
  ) {
    next
  }

  hit <- afc_data[
    afc_data$phenotype_id == TARGET_GENE &
      afc_data$variant_id == TARGET_SNP,
    ,
    drop = FALSE
  ]

  if (nrow(hit) > 0) {
    target_row <- hit[1, , drop = FALSE]
    target_group <- g
    target_matrix_file <- matrix_file
    break
  }
}

if (is.null(target_row)) {
  stop(
    "Target gene-SNP pair not found in shared_1 ... shared_8 matrices: ",
    TARGET_GENE,
    " / ",
    TARGET_SNP
  )
}

missing_tissue_cols <- setdiff(
  tissues,
  colnames(target_row)
)

if (length(missing_tissue_cols) > 0) {
  stop(
    "Target matrix is missing tissue column(s): ",
    paste(
      missing_tissue_cols,
      collapse = ", "
    )
  )
}

raw_afc <- as.numeric(
  target_row[
    1,
    tissues
  ]
)

plot_df <- data.frame(
  Tissue_raw = tissues,
  Mean_TPM = as.numeric(
    expr_mean[tissues]
  ),
  aFC = raw_afc,
  stringsAsFactors = FALSE
) %>%
  filter(
    is.finite(Mean_TPM),
    is.finite(aFC)
  ) %>%
  mutate(
    Tissue = unname(
      tissue_labels[
        Tissue_raw
      ]
    ),
    Tissue = factor(
      Tissue,
      levels = c(
        "Spleen",
        "Muscle",
        "Liver",
        "Brain",
        "Intestine",
        "Kidney",
        "Gill",
        "Skin"
      )
    )
  )

if (nrow(plot_df) < 3) {
  stop(
    "Fewer than 3 valid tissues are available for ",
    TARGET_GENE,
    " / ",
    TARGET_SNP
  )
}

cor_res <- cor.test(
  plot_df$Mean_TPM,
  plot_df$aFC,
  method = "spearman",
  exact = FALSE
)

rho_value <- as.numeric(
  cor_res$estimate
)

p_value <- as.numeric(
  cor_res$p.value
)

format_p <- function(p) {
  if (is.na(p)) {
    return("NA")
  }

  if (p < 0.001) {
    return(
      formatC(
        p,
        format = "e",
        digits = 1
      )
    )
  }

  sprintf(
    "%.3f",
    p
  )
}

stat_label <- paste0(
  "\u03c1 = ",
  sprintf(
    "%.2f",
    rho_value
  ),
  ", P = ",
  format_p(
    p_value
  )
)

p_extfig8g <- ggplot(
  plot_df,
  aes(
    x = Mean_TPM,
    y = aFC
  )
) +

  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    colour = "black",
    fill = "grey80",
    linetype = "dashed",
    linewidth = LINE_DATA
  ) +

  geom_point(
    aes(
      fill = Tissue
    ),
    shape = 21,
    size = 1.8,
    colour = "black",
    stroke = 0.18,
    alpha = 0.95
  ) +

  scale_fill_manual(
    values = tissue_colors,
    drop = FALSE
  ) +

  annotate(
    "text",
    x = -Inf,
    y = Inf,
    label = stat_label,
    hjust = -0.05,
    vjust = 1.25,
    family = FONT_FAMILY,
    size = FS_ANNOT / ggplot2::.pt,
    colour = "black"
  ) +

  labs(
    x = "Gene expression level\n(mean TPM)",
    y = "Effect size (aFC)",
    title = NULL
  ) +

  theme_classic(
    base_family = FONT_FAMILY,
    base_size = FS_AXIS_TEXT
  ) +

  theme(
    axis.title = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TITLE,
      colour = "black",
      face = "plain"
    ),

    axis.text = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "black",
      face = "plain"
    ),

    axis.line = element_line(
      linewidth = LINE_AXIS,
      colour = "black"
    ),

    axis.ticks = element_line(
      linewidth = LINE_AXIS,
      colour = "black"
    ),

    legend.position = "none",

    panel.grid = element_blank(),

    plot.margin = margin(
      2, 2, 2, 2,
      unit = "pt"
    )
  )

save(
  p_extfig8g,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig8g.RData"
  )
)

extfig8g_source <- list(
  gene = TARGET_GENE,
  snp = TARGET_SNP,
  shared_group = target_group,
  matrix_file = target_matrix_file,
  plot_data = plot_df,
  rho = rho_value,
  p_value = p_value
)

save(
  extfig8g_source,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig8g_sourceData.RData"
  )
)
