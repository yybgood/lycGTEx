ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig3_common.R"))

DIR_CD <- "data/figures/cisQTL_finemap_overlap"

eqtl_cd <- readLines(
  file.path(
    DIR_CD,
    "out_PCGsAndLncRNAalleqtl_re.uniq.list"
  )
)

sqtl_cd <- readLines(
  file.path(
    DIR_CD,
    "out_leafcuttersqtl_re.uniq.list"
  )
)

utrqtl_cd <- readLines(
  file.path(
    DIR_CD,
    "out_3utr_re.uniq.list"
  )
)

all_three_cd <- intersect(
  intersect(
    eqtl_cd,
    sqtl_cd
  ),
  utrqtl_cd
)

eqtl_sqtl_only_cd <- setdiff(
  intersect(
    eqtl_cd,
    sqtl_cd
  ),
  all_three_cd
)

eqtl_utr_only_cd <- setdiff(
  intersect(
    eqtl_cd,
    utrqtl_cd
  ),
  all_three_cd
)

sqtl_utr_only_cd <- setdiff(
  intersect(
    sqtl_cd,
    utrqtl_cd
  ),
  all_three_cd
)

eqtl_only_cd <- setdiff(
  setdiff(
    eqtl_cd,
    sqtl_cd
  ),
  utrqtl_cd
)

sqtl_only_cd <- setdiff(
  setdiff(
    sqtl_cd,
    eqtl_cd
  ),
  utrqtl_cd
)

utrqtl_only_cd <- setdiff(
  setdiff(
    utrqtl_cd,
    eqtl_cd
  ),
  sqtl_cd
)

df2_cd <- data.frame(
  QTL = c(
    rep(
      "Cis-eQTL",
      4
    ),
    rep(
      "Cis-sQTL",
      4
    ),
    rep(
      "Cis-3'aQTL",
      4
    )
  ),
  Type = c(
    "Cis-eQTL Specific",
    "Cis-eQTL & Cis-sQTL",
    "Cis-eQTL & Cis-3'aQTL",
    "All Three",
    "Cis-sQTL Specific",
    "Cis-eQTL & Cis-sQTL",
    "Cis-sQTL & Cis-3'aQTL",
    "All Three",
    "Cis-3'aQTL Specific",
    "Cis-eQTL & Cis-3'aQTL",
    "Cis-sQTL & Cis-3'aQTL",
    "All Three"
  ),
  Count = c(
    length(eqtl_only_cd),
    length(eqtl_sqtl_only_cd),
    length(eqtl_utr_only_cd),
    length(all_three_cd),
    length(sqtl_only_cd),
    length(eqtl_sqtl_only_cd),
    length(sqtl_utr_only_cd),
    length(all_three_cd),
    length(utrqtl_only_cd),
    length(eqtl_utr_only_cd),
    length(sqtl_utr_only_cd),
    length(all_three_cd)
  )
)

df2_cd$QTL <- factor(
  df2_cd$QTL,
  levels = QTL_LEVELS
)

df2_cd$Type <- factor(
  df2_cd$Type,
  levels = c(
    "Cis-eQTL Specific",
    "Cis-sQTL Specific",
    "Cis-3'aQTL Specific",
    "Cis-eQTL & Cis-sQTL",
    "Cis-eQTL & Cis-3'aQTL",
    "Cis-sQTL & Cis-3'aQTL",
    "All Three"
  )
)

total_labels_cd <- data.frame(
  QTL = factor(
    QTL_LEVELS,
    levels = QTL_LEVELS
  ),
  Total = c(
    length(eqtl_cd),
    length(sqtl_cd),
    length(utrqtl_cd)
  )
)

p_d <- ggplot(
  df2_cd,
  aes(
    x = QTL,
    y = Count,
    fill = Type
  )
) +

  geom_col(
    width = 0.55,
    colour = "#333333",
    linewidth = 0.25
  ) +

  geom_text(
    data = total_labels_cd,
    aes(
      x = QTL,
      y = Total,
      label = comma(Total)
    ),
    inherit.aes = FALSE,
    vjust = -0.45,
    family = FONT_FAMILY,
    size = FS_ANNOT / ggplot2::.pt
  ) +

  scale_fill_manual(
    values = c(
      "Cis-eQTL Specific" = "#4D70AB",
      "Cis-sQTL Specific" = "#F58231",
      "Cis-3'aQTL Specific" = "#A3042B",
      "Cis-eQTL & Cis-sQTL" = "#DDCC77",
      "Cis-eQTL & Cis-3'aQTL" = "#CC6677",
      "Cis-sQTL & Cis-3'aQTL" = "#AA4499",
      "All Three" = "#332288"
    )
  ) +

  scale_y_continuous(
    labels = comma,
    expand = expansion(
      mult = c(
        0,
        0.10
      )
    )
  ) +

  labs(
    x = NULL,
    y = "Fine‑mapped cis‑xQTL variant count",
    fill = "Overlap category"
  ) +

  theme_ng() +

  theme(
    axis.text.x = element_text(
      angle = 0,
      hjust = 0.5
    ),
    legend.position = "inside",
    legend.position.inside = c(
      0.98,
      0.97
    ),
    legend.justification = c(
      1,
      1
    ),
    legend.direction = "vertical",
    legend.background = element_rect(
      fill = scales::alpha(
        "white",
        0.85
      ),
      colour = NA
    ),
    legend.key.height = unit(
      2.0,
      "mm"
    ),
    legend.key.width = unit(
      2.6,
      "mm"
    )
  )

p_fig3d <- p_d

save(
  p_fig3d,
  file = file.path(OBJECT_DIR, "Fig3d.RData")
)
