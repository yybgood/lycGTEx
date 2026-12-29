ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig5_common.R"))
source(file.path(ROOT,"figures/common/labels.R"), encoding="UTF-8")

E_DIR <- "data/figures/sharing_coloc"
E_3A_MASHR     <- file.path(E_DIR, "3utr.mashr.coloc.allqtl.txt")
E_3A_NOMASHR   <- file.path(E_DIR, "3utr.nomashr.coloc.allqtl.txt")
E_EQTL_MASHR   <- file.path(E_DIR, "eqtl.mashr.coloc.allqtl.txt")
E_EQTL_NOMASHR <- file.path(E_DIR, "eqtl.nomashr.coloc.allqtl.txt")
E_SQTL_MASHR   <- file.path(E_DIR, "sqtl.mashr.coloc.allqtl.txt")
E_SQTL_NOMASHR <- file.path(E_DIR, "sqtl.nomashr.coloc.allqtl.txt")

read_qtl_data_e <- function(
  file_path,
  qtl_type,
  share_status
) {

  df <- read.table(
    file_path,
    header = FALSE,
    stringsAsFactors = FALSE,
    col.names = c("Gene", "Coloc")
  )

  df$QTL_Type <- qtl_type
  df$Sharing_Status <- share_status

  df
}

eqtl_shared_e <- read_qtl_data_e(
  E_EQTL_MASHR,
  "Cis-eQTL",
  "Shared"
)

eqtl_non_e <- read_qtl_data_e(
  E_EQTL_NOMASHR,
  "Cis-eQTL",
  "Non-shared"
)

sqtl_shared_e <- read_qtl_data_e(
  E_SQTL_MASHR,
  "Cis-sQTL",
  "Shared"
)

sqtl_non_e <- read_qtl_data_e(
  E_SQTL_NOMASHR,
  "Cis-sQTL",
  "Non-shared"
)

aqtl_shared_e <- read_qtl_data_e(
  E_3A_MASHR,
  "Cis-3'aQTL",
  "Shared"
)

aqtl_non_e <- read_qtl_data_e(
  E_3A_NOMASHR,
  "Cis-3'aQTL",
  "Non-shared"
)

all_data_e <- bind_rows(
  eqtl_shared_e,
  eqtl_non_e,
  sqtl_shared_e,
  sqtl_non_e,
  aqtl_shared_e,
  aqtl_non_e
)

all_data_e$QTL_Type <- factor(
  all_data_e$QTL_Type,
  levels = c(
    "Cis-eQTL",
    "Cis-sQTL",
    "Cis-3'aQTL"
  )
)

all_data_e$Coloc <- factor(
  all_data_e$Coloc,
  levels = c(1, 0),
  labels = c("Coloc", "No Coloc")
)

all_data_e$Sharing_Status <- factor(
  all_data_e$Sharing_Status,
  levels = c("Shared", "Non-shared"),
  labels = c("Shared tissues", "Non-shared")
)

qtl_types_e <- c(
  "Cis-eQTL",
  "Cis-sQTL",
  "Cis-3'aQTL"
)

p_texts_e <- list()

for (qtl in qtl_types_e) {

  sub_data <- all_data_e %>%
    filter(QTL_Type == qtl)

  tab <- table(
    factor(
      sub_data$Sharing_Status,
      levels = c("Shared tissues", "Non-shared")
    ),
    factor(
      sub_data$Coloc,
      levels = c("Coloc", "No Coloc")
    )
  )

  chisq_stat <- as.numeric(
    chisq.test(tab)$statistic
  )

  z_val <- sqrt(chisq_stat)

  z_mpfr <- mpfr(
    z_val,
    precBits = 200
  )

  pval_mpfr <- 2 * pnorm(
    -abs(z_mpfr)
  )

  p_str <- trimws(
    format(
      pval_mpfr,
      scientific = TRUE,
      digits = 3
    )
  )

  p_texts_e[[qtl]] <- paste0(
    qtl,
    " P = ",
    p_str
  )
}

p_labels_e <- c(
  "Cis-eQTL"   = sub("^.*P = ", "", p_texts_e[["Cis-eQTL"]]),
  "Cis-sQTL"   = sub("^.*P = ", "", p_texts_e[["Cis-sQTL"]]),
  "Cis-3'aQTL" = sub("^.*P = ", "", p_texts_e[["Cis-3'aQTL"]])
)

p_labels_e <- setNames(gsub(" × ", "×", ng_text(unname(p_labels_e)), fixed=TRUE), names(p_labels_e))
facet_labels_e <- c(
  "Cis-eQTL"   = paste0(p_labels_e[["Cis-eQTL"]], "\nCis-eQTL"),
  "Cis-sQTL"   = paste0(p_labels_e[["Cis-sQTL"]], "\nCis-sQTL"),
  "Cis-3'aQTL" = paste0(p_labels_e[["Cis-3'aQTL"]], "\nCis-3'aQTL")
)

strip_bg_e <- list(
  element_rect(
    fill = "#D9E8F5",
    colour = "black",
    linewidth = 0.10
  ),
  element_rect(
    fill = "#FBE3C4",
    colour = "black",
    linewidth = 0.10
  ),
  element_rect(
    fill = "#F6D6D6",
    colour = "black",
    linewidth = 0.10
  )
)

p_e_base <- ggplot(
  all_data_e,
  aes(
    x = Sharing_Status,
    fill = Coloc
  )
) +
  geom_bar(
    position = "fill",
    color = "black",
    linewidth = 0.10,
    width = 0.60
  ) +
  ggh4x::facet_wrap2(
    ~ QTL_Type,
    nrow = 1,
    labeller = as_labeller(facet_labels_e),
    strip = ggh4x::strip_themed(
      background_x = strip_bg_e
    )
  ) +
  scale_y_continuous(
    labels = scales::percent_format(),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_fill_manual(
    name = NULL,
    values = c(
      "Coloc" = "#E64B35",
      "No Coloc" = "#E0E0E0"
    ),
    guide = guide_legend(
      nrow = 1,
      byrow = TRUE,
      title = NULL
    )
  ) +
  labs(
    x = NULL,
    y = "Proportion of total cis-xQTLs"
  ) +
  theme_ng() +
  theme(
    strip.text = element_text(
      family = "Calibri",
      size = 5.05,
      face = "plain",
      colour = "black",
      lineheight = 0.95
    ),
    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "black",
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "black"
    ),
    legend.text = element_text(
      family = FONT_FAMILY,
      size = FS_LEGEND
    ),
    legend.key.height = unit(2.4, "mm"),
    legend.key.width = unit(3.3, "mm"),
    panel.spacing.x = unit(0.95, "mm"),
    plot.margin = margin(2, 2, 2, 3, unit = "pt")
  )

e_legend <- cowplot::get_legend(
  p_e_base +
    theme(
      legend.position = "top",
      legend.direction = "horizontal",
      legend.justification = "center",
      legend.box.just = "center",
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0)
    )
)

p_e_body <- p_e_base +
  theme(
    legend.position = "none"
  )

p_e_note <- ggdraw() +
  draw_label(
    "Chi-square test P values",
    x = 0.5,
    y = 0.50,
    hjust = 0.5,
    vjust = 0.5,
    fontfamily = FONT_FAMILY,
    fontface = "plain",
    size = FS_ANNOT,
    colour = "black"
  )

p_e <- plot_grid(
  e_legend,
  p_e_note,
  p_e_body,
  ncol = 1,
  rel_heights = c(0.095, 0.065, 0.84)
)

p_fig5e <- p_e

save(
  p_fig5e,
  file = file.path(OBJECT_DIR, "Fig5e.RData")
)
