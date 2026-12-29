source("figures/common/values.R", encoding="UTF-8")

options(scipen = 999)

library(dplyr)
library(ggplot2)
library(data.table)
library(readxl)
library(scales)
library(grid)
library(cowplot)

ROOT <- "."

DATA_DIR <- file.path(ROOT, "data", "lycgtexplot", "20.sex")

EXCEL_FILE <- file.path(
  DATA_DIR,
  "sexbias.xlsx"
)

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
  tissue = TISSUE_ORDER,
  sampleNum = fig_values("n_8", 8)[1:6]
)

SHEET_MAP <- c(
  "eqtl"  = "Cis-eQTL",
  "sqtl"  = "Cis-sQTL",
  "3aqtl" = "Cis-3'aQTL"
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
        2, 3, 2, 2,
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

all_list <- list()

for (sheet_name in names(SHEET_MAP)) {

  df <- read_excel(
    EXCEL_FILE,
    sheet = sheet_name,
    col_names = FALSE
  )

  colnames(df)[1:3] <- c(
    "tissue",
    "geneID",
    "geneName"
  )

  df <- df %>%
    mutate(
      tissue = unname(
        TISSUE_MAP[
          as.character(tissue)
        ]
      )
    )

  sum_df <- df %>%
    filter(
      !is.na(tissue),
      !is.na(geneID)
    ) %>%
    distinct(
      tissue,
      geneID
    ) %>%
    count(
      tissue,
      name = "Count"
    ) %>%
    mutate(
      QTL = unname(
        SHEET_MAP[
          sheet_name
        ]
      )
    )

  all_list[[sheet_name]] <- sum_df
}

df_long <- bind_rows(
  all_list
) %>%
  left_join(
    SAMPLE_NUMBER,
    by = "tissue"
  ) %>%
  mutate(
    tissue = factor(
      tissue,
      levels = TISSUE_ORDER
    ),
    QTL = factor(
      QTL,
      levels = c(
        "Cis-eQTL",
        "Cis-sQTL",
        "Cis-3'aQTL"
      )
    )
  )

build_interaction_plot <- function(
    data,
    qtl_type,
    ylab_text
) {

  d <- data %>%
    filter(
      QTL == qtl_type
    )

  cor_res <- cor.test(
    d$sampleNum,
    d$Count,
    method = "spearman",
    exact = FALSE
  )

  stats_label <- paste0(
    "\u03c1 = ",
    sprintf(
      "%.2f",
      unname(cor_res$estimate)
    ),
    ", P = ",
    format_p(
      cor_res$p.value
    )
  )

  ggplot(
    d,
    aes(
      x = sampleNum,
      y = Count
    )
  ) +

    geom_point(
      aes(
        fill = tissue,
        colour = tissue
      ),
      shape = 21,
      size = 2.0,
      stroke = 0.25
    ) +

    annotate(
      "text",
      x = -Inf,
      y = Inf,
      label = stats_label,
      hjust = -0.05,
      vjust = 1.35,
      family = FONT_FAMILY,
      size = FS_ANNOT / ggplot2::.pt,
      colour = "black"
    ) +

    scale_colour_manual(
      values = TISSUE_COLORS,
      breaks = setdiff(TISSUE_ORDER, c("Gill", "Skin")),
      drop = FALSE
    ) +

    scale_fill_manual(
      values = TISSUE_COLORS,
      breaks = setdiff(TISSUE_ORDER, c("Gill", "Skin")),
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
          0.10
        )
      )
    ) +

    labs(
      x = "Sample size",
      y = if (qtl_type == "Cis-eQTL") "Count" else NULL,
      title = paste("Sex-biased", sub("Cis", "cis", qtl_type, fixed = TRUE))
    ) +

    theme_ng() +

    theme(
      plot.title = element_text(family = FONT_FAMILY, size = FS_AXIS_TITLE, face = "plain", hjust = 0.5),
      legend.position = "none"
    )
}

p_extfig6a <- build_interaction_plot(
  df_long,
  "Cis-eQTL",
  "Cis-eQTL interaction gene count"
)

p_extfig6b <- build_interaction_plot(
  df_long,
  "Cis-sQTL",
  "Cis-sQTL interaction gene count"
)

p_extfig6c <- build_interaction_plot(
  df_long,
  "Cis-3'aQTL",
  "Cis-3'aQTL interaction gene count"
)

save(
  p_extfig6a,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig6a.RData"
  )
)

save(
  p_extfig6b,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig6b.RData"
  )
)

save(
  p_extfig6c,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig6c.RData"
  )
)
