source("figures/common/values.R", encoding="UTF-8")

ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig5_common.R"))

tissues_f <- c(
  "1","2","3","4","5","6","7","8"
)

prop_eqtl_f <- fig_values("prop_eqtl_f", 8)

prop_sqtl_f <- fig_values("prop_sqtl_f", 8)

prop_3aqtl_f <- fig_values("prop_3aqtl_f", 8)

df_f <- data.frame(
  Tissue = rep(
    tissues_f,
    times = 3
  ),
  Fraction = c(
    prop_eqtl_f,
    prop_sqtl_f,
    prop_3aqtl_f
  ),
  Group = factor(
    rep(
      c(
        "Cis-eQTL",
        "Cis-sQTL",
        "Cis-3'aQTL"
      ),
      each = length(tissues_f)
    ),
    levels = c(
      "Cis-eQTL",
      "Cis-sQTL",
      "Cis-3'aQTL"
    )
  )
)

p_f <- ggplot(
  df_f,
  aes(
    x = Tissue,
    y = Fraction,
    fill = Group
  )
) +
  geom_bar(
    stat = "identity",
    position = position_dodge(width = 0.70),
    width = 0.65
  ) +
  scale_fill_manual(
    values = c(
      "Cis-eQTL"   = "#4D70AB",
      "Cis-sQTL"   = "#F58231",
      "Cis-3'aQTL" = "#A3042B"
    ),
    name = NULL
  ) +
  scale_y_continuous(
    limits = c(0, 0.70),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = "Tissues (LFSR < 0.05)",
    y = "Fraction of total QTLs"
  ) +
  theme_ng() +
  theme(
    legend.position = c(0.72, 0.72),
    legend.justification = c(0, 1),
    legend.direction = "vertical",
    legend.title = element_blank(),
    legend.text = element_text(
      family = FONT_FAMILY,
      size = FS_LEGEND
    ),
    legend.key.height = unit(2.5, "mm"),
    legend.key.width = unit(3.5, "mm"),
    plot.margin = margin(4, 4, 4, 4, unit = "pt")
  )

p_fig5f <- p_f

save(
  p_fig5f,
  file = file.path(OBJECT_DIR, "Fig5f.RData")
)
