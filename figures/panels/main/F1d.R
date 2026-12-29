ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig1_common.R"))

D_LYC_FILE   <- "data/figures/human_orthologs/1.human_lyc_heatmap_lyc.txt"
D_HUMAN_FILE <- "data/figures/human_orthologs/1.human_lyc_heatmap_human.txt"
D_FISH_ICON  <- "data/figures/human_orthologs/fish.png"
D_HUMAN_ICON <- "data/figures/human_orthologs/human.png"

categorize_organism_d <- function(col_name) {

  col_name <- tolower(col_name)

  if (grepl("splenic", col_name)) {
    "splenic"

  } else if (grepl("muscle", col_name)) {
    "muscle"

  } else if (grepl("liver", col_name)) {
    "liver"

  } else if (grepl("brain", col_name)) {
    "brain"

  } else if (grepl("intestine", col_name)) {
    "intestine"

  } else if (grepl("kidney", col_name)) {
    "kidney"

  } else if (grepl("gill", col_name)) {
    "gill"

  } else if (grepl("skin", col_name)) {
    "skin"

  } else if (grepl("heart", col_name)) {
    "heart"

  } else if (grepl("female", col_name)) {
    "femalegonad"

  } else if (grepl("male", col_name)) {
    "malegonad"

  } else if (
    grepl("olfactory", col_name) |
    grepl("nerve", col_name)
  ) {
    "olfactoryepithelium"

  } else {
    "other"
  }
}

organism_colors_d <- c(
  "splenic" = "#8D7451",
  "muscle" = "#7E227E",
  "liver" = "#374E5A",
  "brain" = "#45BA74",
  "intestine" = "#EA7E11",
  "kidney" = "#EF5142",
  "gill" = "#E2758C",
  "skin" = "#F29B80",
  "heart" = "#C00000",
  "malegonad" = "#F89ACD",
  "femalegonad" = "#7BC6DF",
  "olfactoryepithelium" = "#EF027E"
)

target_orgs_d <- c(
  "splenic",
  "muscle",
  "liver",
  "brain",
  "intestine",
  "kidney",
  "gill",
  "skin",
  "heart",
  "malegonad",
  "femalegonad",
  "olfactoryepithelium"
)

lyc_df_d <- read.delim(
  D_LYC_FILE,
  sep = "\t",
  check.names = FALSE
)
human_df_d <- read.delim(
  D_HUMAN_FILE,
  sep = "\t",
  check.names = FALSE
)

lyc_values_d   <- lyc_df_d[, 3:ncol(lyc_df_d)]
human_values_d <- human_df_d[, 3:ncol(human_df_d)]
stopifnot(ncol(lyc_values_d)==12, ncol(human_values_d)==49,
          identical(lyc_df_d[,1:2], human_df_d[,1:2]))

lyc_values_d[is.na(lyc_values_d)] <- 0
human_values_d[is.na(human_values_d)] <- 0

lyc_org_d   <- sapply(colnames(lyc_values_d), categorize_organism_d)
human_org_d <- sapply(colnames(human_values_d), categorize_organism_d)

lyc_values_d <- lyc_values_d[, lyc_org_d %in% target_orgs_d, drop = FALSE]
human_values_d <- human_values_d[, human_org_d %in% target_orgs_d, drop = FALSE]

cor_matrix_d <- cor(
  lyc_values_d,
  human_values_d,
  method = "pearson"
)

cor_matrix_d[cor_matrix_d < 0] <- 0
cor_matrix_d[cor_matrix_d > 0.5] <- 0.5

annotation_matrix_d <- ifelse(cor_matrix_d >= 0.3, "*", "")

lyc_org_final_d <- sapply(
  colnames(lyc_values_d),
  categorize_organism_d
)
human_org_final_d <- sapply(
  colnames(human_values_d),
  categorize_organism_d
)

lyc_annotation_d <- data.frame(
  Tissue = factor(
    lyc_org_final_d,
    levels = names(organism_colors_d)
  )
)
rownames(lyc_annotation_d) <- colnames(lyc_values_d)

human_annotation_d <- data.frame(
  Tissue = factor(
    human_org_final_d,
    levels = names(organism_colors_d)
  )
)
rownames(human_annotation_d) <- colnames(human_values_d)

ph_d <- pheatmap(
  cor_matrix_d,
  color = colorRampPalette(
    c("#2E75B6", "white", "#C00000")
  )(100),
  breaks = seq(0, 0.5, length.out = 101),
  legend_breaks = c(0, 0.25, 0.5),
  legend_labels = c("0", "0.25", "0.5"),
  display_numbers = annotation_matrix_d,
  number_color = "black",
  fontsize_number = 4.5,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  treeheight_row = 18,
  treeheight_col = 18,
  show_rownames = FALSE,
  show_colnames = FALSE,
  border_color = NA,
  annotation_col = human_annotation_d,
  annotation_row = lyc_annotation_d,
  annotation_colors = list(Tissue = organism_colors_d),
  annotation_legend = FALSE,
  annotation_names_row = FALSE,
  annotation_names_col = FALSE,
  fontsize = 4.5,
  legend = FALSE,
  silent = TRUE
)

p_d_heatmap <- ggplotify::as.ggplot(ph_d$gtable)
d_cor_legend_data <- expand.grid(
  x = seq(0, 0.5, length.out = 120),
  y = seq(0, 1, length.out = 8)
)

p_d_cor_legend <- ggplot(
  d_cor_legend_data,
  aes(x = x, y = y, fill = x)
) +
  geom_tile() +

  scale_fill_gradient2(
    low = "#2E75B6",
    mid = "white",
    high = "#C00000",
    midpoint = 0.25,
    limits = c(0, 0.5)
  ) +

  scale_x_continuous(
    breaks = c(0, 0.25, 0.5),
    labels = c("0", "0.25", "0.5"),
    expand = c(0, 0)
  ) +

  scale_y_continuous(
    expand = c(0, 0)
  ) +

  theme_classic(
    base_family = FONT_FAMILY,
    base_size = 5
  ) +

  theme(
    legend.position = "none",

    axis.title = element_blank(),

    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),

    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = 5,
      colour = "black",
      margin = margin(t = 1)
    ),

    axis.ticks.x = element_line(
      linewidth = 0.25,
      colour = "black"
    ),

    axis.ticks.length.x = unit(0.8, "mm"),

    axis.line.x = element_line(
      linewidth = 0.25,
      colour = "black"
    ),

    plot.margin = margin(
      t = 1,
      r = 5,
      b = 0,
      l = 5,
      unit = "pt"
    )
  )
p_d_core <- plot_grid(
  p_d_heatmap,
  p_d_cor_legend,
  ncol = 1,
  rel_heights = c(0.8, 0.13)
)
p_d <- p_d_core
if (file.exists(D_FISH_ICON) && file.exists(D_HUMAN_ICON)) {
  p_d <- ggdraw(p_d) +
    draw_image(
      D_FISH_ICON,
      x = 0.00, y = 0.84,
      width = 0.055, height = 0.065
    ) +
    draw_image(
      D_HUMAN_ICON,
      x = 0.055, y = 0.84,
      width = 0.028, height = 0.065
    )
}

p_fig1d <- p_d

save(
  p_fig1d,
  file = file.path(OBJECT_DIR, "Fig1d.RData")
)
