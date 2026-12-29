source("figures/common/values.R", encoding="UTF-8")

options(scipen = 999)

library(dplyr)
library(data.table)
library(ggplot2)
library(ggpubr)
library(scales)
library(grid)
library(cowplot)

ROOT <- "."

DATA_DIR <- file.path(ROOT, "data", "lycgtexplot", "19.trancount")

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")

dir.create(
  OBJECT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_LEGEND     <- 6
FS_ANNOT      <- 6

LINE_AXIS <- 0.35
LINE_DATA <- 0.45

TISSUE_ORDER <- c(
  "Spleen",
  "Muscle",
  "Liver",
  "Brain",
  "Intestine",
  "Kidney"
)

TISSUE_MAP <- c(
  "splenic"   = "Spleen",
  "muscle"    = "Muscle",
  "liver"     = "Liver",
  "brain"     = "Brain",
  "intestine" = "Intestine",
  "kidney"    = "Kidney"
)

TISSUE_COLORS <- c(
  "Spleen"    = "#8D7451",
  "Muscle"    = "#7E227E",
  "Liver"     = "#374E5A",
  "Brain"     = "#45BA74",
  "Intestine" = "#EA7E11",
  "Kidney"    = "#EF5142"
)

SAMPLE_NUMBER <- data.frame(
  Tissue = TISSUE_ORDER,
  sampleNum = fig_values("n_8", 8)[1:6]
)

QTL_MAP <- c(
  "e" = "trans-eQTL",
  "s" = "trans-sQTL",
  "u" = "trans-3'aQTL"
)

theme_ng <- function() {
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
      legend.title = element_text(
        family = FONT_FAMILY,
        size = FS_LEGEND,
        colour = "black",
        face = "plain"
      ),
      legend.text = element_text(
        family = FONT_FAMILY,
        size = FS_LEGEND,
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
      panel.grid = element_blank(),
      plot.margin = margin(
        2, 2, 2, 2,
        unit = "pt"
      )
    )
}

format_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p == 0) return("<1e-308")
  if (p < 0.001) {
    return(
      formatC(
        p,
        format = "e",
        digits = 1
      )
    )
  }
  sprintf("%.3f", p)
}

all_data <- data.frame()

for (ts in names(QTL_MAP)) {

  gene_file <- file.path(
    DATA_DIR,
    "trans_gene_number",
    paste0(
      "trans_",
      ts,
      ".gene.txt"
    )
  )

  snp_file <- file.path(
    DATA_DIR,
    "trans_snp_number",
    paste0(
      "trans_",
      ts,
      ".txt"
    )
  )

  if (
    !file.exists(gene_file) ||
      !file.exists(snp_file)
  ) {
    next
  }

  df_gene <- fread(gene_file)
  colnames(df_gene) <- c(
    "tissue",
    "Gene"
  )

  df_snp <- fread(snp_file)
  colnames(df_snp) <- c(
    "tissue",
    "SNP"
  )

  df <- merge(
    df_gene,
    df_snp,
    by = "tissue"
  ) %>%
    transmute(
      Tissue = unname(
        TISSUE_MAP[tissue]
      ),
      Gene = Gene,
      SNP = SNP,
      QTL = unname(
        QTL_MAP[ts]
      )
    )

  all_data <- bind_rows(
    all_data,
    df
  )
}

all_data <- all_data %>%
  filter(
    !is.na(Tissue),
    !is.na(Gene)
  ) %>%
  left_join(
    SAMPLE_NUMBER,
    by = "Tissue"
  ) %>%
  mutate(
    Tissue = factor(
      Tissue,
      levels = TISSUE_ORDER
    )
  )

build_trans_gene_plot <- function(
    df,
    qtl_type,
    ylab_text
) {

  d <- df %>%
    filter(
      QTL == qtl_type
    )

  cor_test <- cor.test(
    d$sampleNum,
    d$Gene,
    method = "spearman",
    exact = FALSE
  )

  label_text <- paste0(
    "ρ = ",
    sprintf(
      "%.2f",
      unname(cor_test$estimate)
    ),
    ", P = ",
    format_p(
      cor_test$p.value
    )
  )

  ggplot(
    d,
    aes(
      x = sampleNum,
      y = Gene
    )
  ) +
    geom_point(
      aes(
        fill = Tissue,
        colour = Tissue
      ),
      shape = 21,
      size = 2.0,
      stroke = 0.25
    ) +
    geom_smooth(
      method = "lm",
      formula = y ~ x,
      se = TRUE,
      colour = "grey35",
      fill = "grey80",
      linewidth = LINE_DATA
    ) +
    annotate(
      "text",
      x = -Inf,
      y = Inf,
      label = label_text,
      hjust = -0.05,
      vjust = 1.35,
      family = FONT_FAMILY,
      size = FS_ANNOT / ggplot2::.pt
    ) +
    scale_colour_manual(
      values = TISSUE_COLORS,
      breaks = TISSUE_ORDER,
      drop = FALSE
    ) +
    scale_fill_manual(
      values = TISSUE_COLORS,
      breaks = TISSUE_ORDER,
      drop = FALSE
    ) +
    scale_x_continuous(
      expand = expansion(
        mult = c(
          0.04,
          0.04
        )
      )
    ) +
    scale_y_continuous(
      labels = scales::comma,
      expand = expansion(
        mult = c(
          0.04,
          0.08
        )
      )
    ) +
    labs(
      x = "Sample size",
      y = ylab_text
    ) +
    theme_ng() +
    theme(
      legend.position = "none",
      plot.margin = margin(
        2, 3, 2, 2,
        unit = "pt"
      )
    )
}

p_extfig3l <- build_trans_gene_plot(
  all_data,
  "trans-eQTL",
  "Number of trans-eGenes"
)

p_extfig3m <- build_trans_gene_plot(
  all_data,
  "trans-sQTL",
  "Number of trans-sGenes"
)

p_extfig3n <- build_trans_gene_plot(
  all_data,
  "trans-3'aQTL",
  "Number of trans-3'aGenes"
)

save(
  p_extfig3l,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig3l.RData"
  )
)

save(
  p_extfig3m,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig3m.RData"
  )
)

save(
  p_extfig3n,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig3n.RData"
  )
)
