ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig4_common.R"))

B_FILE <- "data/figures/coloc/upset.txt"

b_df <- read.table(
  B_FILE,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

b_long <- b_df %>%
  pivot_longer(
    cols = everything(),
    names_to = "method",
    values_to = "snp"
  ) %>%
  filter(snp != "" & !is.na(snp))

b_binary <- b_long %>%
  distinct(method, snp) %>%
  mutate(value = 1L) %>%
  pivot_wider(
    names_from = method,
    values_from = value,
    values_fill = 0L
  ) %>%
  dplyr::rename(SNP = snp)

colnames(b_binary) <- sub("coloc", "COLOC", colnames(b_binary), fixed = TRUE)
colnames(b_binary) <- sub("susie", "SUSIE", colnames(b_binary), fixed = TRUE)
b_methods <- colnames(b_binary)[-1]

b_theme <- theme(
  text = element_text(
    family = FONT_FAMILY,
    size = FS_AXIS_TEXT,
    face = "plain",
    colour = "black"
  ),
  axis.text = element_text(
    family = FONT_FAMILY,
    size = FS_AXIS_TEXT,
    face = "plain",
    colour = "black"
  ),
  axis.title = element_text(
    family = FONT_FAMILY,
    size = FS_AXIS_TITLE,
    face = "plain",
    colour = "black"
  ),
  axis.line = element_line(
    colour = "black",
    linewidth = LINE_AXIS
  ),
  axis.ticks = element_line(
    colour = "black",
    linewidth = LINE_AXIS
  ),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank()
)

p_b <- b_binary %>%
  dplyr::select(-SNP) %>%
  ComplexUpset::upset(
    intersect = b_methods,
    keep_empty_groups = TRUE,
    stripes = "white",
    width_ratio = 0.23,

    matrix = intersection_matrix(
      geom = geom_point(size = 1.25, stroke = 0)
    ),

    base_annotations = list(
      "Intersection size" =
        intersection_size(
          bar_number_threshold = 1,
          text = list(
            colour = "#D73027", vjust = -0.35,
            size = FS_ANNOT / ggplot2::.pt,
            family = FONT_FAMILY,
            fontface = "plain"
          )
        ) +
        scale_y_continuous(expand=expansion(mult=c(0,0.20))) + b_theme
    ),

    set_sizes =
      upset_set_size() +
      scale_y_continuous(breaks = scales::breaks_pretty(n = 3),
                         expand=expansion(mult=c(0,0.51))) +
      geom_text(
        stat = "count",
        aes(label = after_stat(count)),
        hjust = -0.15,
        size = FS_ANNOT / ggplot2::.pt,
        family = FONT_FAMILY,
        colour = "#D73027"
      ) +
      b_theme +
      theme(
        axis.text.y = element_blank()
      ),

    themes = upset_modify_themes(
      list(
        "intersections_matrix" =
          b_theme +
          theme(
            axis.title.x = element_blank(),
            axis.text.x = element_blank(),
            axis.ticks.x = element_blank()
          )
      )
    )
  ) &
  theme(
    text = element_text(family = FONT_FAMILY),
    plot.margin = margin(2, 2, 2, 2, unit = "pt")
  )

p_fig4b <- p_b

save(
  p_fig4b,
  file = file.path(OBJECT_DIR, "Fig4b.RData")
)
