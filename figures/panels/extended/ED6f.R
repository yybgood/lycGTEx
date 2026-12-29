options(scipen = 999)

library(circlize)
library(dplyr)
library(cowplot)
library(grid)
library(ragg)
library(magick)

ROOT <- "."

DATA_DIR <- file.path(ROOT, "data", "ext", "ef6f.CMT_cir")

INPUT_FILE <- file.path(
  DATA_DIR,
  "cise_m_transe_annotated_cis_trans_gene.txt"
)

CHR_SIZE_FILE <- file.path(
  DATA_DIR,
  "chr_length.txt"
)

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")

dir.create(
  OBJECT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

FONT_FAMILY <- "Arial"

max_genes_per_chr <- 40
sample_mode <- "head"
max_links <- 40

cex_gene <- 0.62
cex_chr  <- 0.72

LINK_LWD <- 2.2

LABEL_CONNECTION_HEIGHT <- 2.2
LABEL_HEIGHT <- 10

CANVAS_LIM <- 1.08

TMP_WIDTH_PX  <- 2400
TMP_HEIGHT_PX <- 2400
TMP_DPI       <- 600

df <- read.table(
  INPUT_FILE,
  header = FALSE,
  stringsAsFactors = FALSE
)

colnames(df) <- c(
  "ID1",
  "Chr1",
  "Gene1",
  "Start1",
  "End1",
  "ID2",
  "Chr2",
  "Gene2",
  "Start2",
  "End2"
)

chr_size <- read.table(
  CHR_SIZE_FILE,
  header = FALSE,
  stringsAsFactors = FALSE
)

colnames(chr_size) <- c(
  "chr",
  "length"
)

chr_size$chr <- factor(
  chr_size$chr,
  levels = paste0(
    "chr",
    1:24
  )
)

chr_size <- chr_size[
  order(chr_size$chr),
  ,
  drop = FALSE
]

label_prep <- bind_rows(
  df %>%
    transmute(
      chr = Chr1,
      start = Start1,
      end = End1,
      gene = Gene1
    ),
  df %>%
    transmute(
      chr = Chr2,
      start = Start2,
      end = End2,
      gene = Gene2
    )
) %>%
  distinct(
    gene,
    .keep_all = TRUE
  ) %>%
  mutate(
    pos = floor(
      (start + end) / 2
    )
  ) %>%
  transmute(
    chr = chr,
    start = pos,
    end = pos,
    gene = gene
  ) %>%
  group_by(chr)

if (sample_mode == "random") {
  label_df <- label_prep %>%
    slice_sample(
      n = max_genes_per_chr
    ) %>%
    ungroup()
} else {
  label_df <- label_prep %>%
    slice_head(
      n = max_genes_per_chr
    ) %>%
    ungroup()
}

color_pal <- c(
  "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3",
  "#FF7F00", "#E6AB02", "#A65628", "#F781BF",
  "#1B9E77", "#D95F02", "#7570B3", "#E7298A",
  "#66A61E", "#000000", "#A6761D", "#666666",
  "#8DD3C7", "#BEBADA", "#FB8072", "#80B1D3",
  "#FDB462", "#B3DE69", "#FCCDE5", "#BC80BD"
)

names(color_pal) <- levels(
  chr_size$chr
)

label_df$color <- color_pal[
  as.character(
    label_df$chr
  )
]

df_links <- df

if (
  sample_mode == "random" &&
    max_links < nrow(df_links)
) {
  df_links <- df_links %>%
    slice_sample(
      n = max_links
    )
} else if (
  max_links < nrow(df_links)
) {
  df_links <- df_links %>%
    slice_head(
      n = max_links
    )
}

draw_circos_extfig6f <- function() {

  old_par <- par(
    mar = c(0, 0, 0, 0),
    oma = c(0, 0, 0, 0),
    xpd = NA,
    family = FONT_FAMILY
  )

  on.exit(
    par(old_par),
    add = TRUE
  )

  circos.clear()

  circos.par(
    start.degree = 90,
    gap.degree = 1.1,

    track.margin = c(
      0.002,
      0.002
    ),

    cell.padding = c(
      0,
      0,
      0,
      0
    ),

    canvas.xlim = c(
      -CANVAS_LIM,
      CANVAS_LIM
    ),

    canvas.ylim = c(
      -CANVAS_LIM,
      CANVAS_LIM
    )
  )

  circos.initialize(
    factors = as.character(
      chr_size$chr
    ),
    xlim = cbind(
      rep(
        0,
        nrow(chr_size)
      ),
      chr_size$length
    )
  )

  circos.genomicLabels(
    label_df,
    labels.column = 4,
    side = "outside",
    cex = cex_gene,
    font = 1,
    col = label_df$color,
    line_col = label_df$color,
    connection_height = mm_h(
      LABEL_CONNECTION_HEIGHT
    ),
    labels_height = mm_h(
      LABEL_HEIGHT
    ),
    padding = 0.002
  )

  circos.trackPlotRegion(
    ylim = c(
      0,
      1
    ),
    track.height = 0.065,
    bg.border = NA,

    panel.fun = function(x, y) {

      xlim <- CELL_META$xlim
      chr <- CELL_META$sector.index

      chr_num <- gsub(
        "chr",
        "",
        chr
      )

      circos.rect(
        xlim[1],
        0,
        xlim[2],
        0.48,
        col = "grey40",
        border = NA
      )

      circos.text(
        mean(xlim),
        0.93,
        chr_num,
        facing = "outside",
        niceFacing = TRUE,
        cex = cex_chr,
        font = 1,
        col = "black"
      )
    }
  )

  for (
    ii in seq_len(
      nrow(df_links)
    )
  ) {

    pos1 <- mean(
      c(
        df_links$Start1[ii],
        df_links$End1[ii]
      )
    )

    pos2 <- mean(
      c(
        df_links$Start2[ii],
        df_links$End2[ii]
      )
    )

    circos.link(
      sector.index1 = df_links$Chr1[ii],
      point1 = pos1,
      sector.index2 = df_links$Chr2[ii],
      point2 = pos2,
      col = adjustcolor(
        color_pal[
          df_links$Chr1[ii]
        ],
        alpha.f = 0.55
      ),
      border = NA,
      lwd = LINK_LWD
    )
  }

  circos.clear()
}

TMP_PNG <- file.path(
  OBJECT_DIR,
  "ExtendedDataFig6f_CMTcircos_tmp.png"
)

ragg::agg_png(
  filename = TMP_PNG,
  width = TMP_WIDTH_PX,
  height = TMP_HEIGHT_PX,
  units = "px",
  res = TMP_DPI,
  background = "white"
)

par(
  mar = c(0, 0, 0, 0),
  oma = c(0, 0, 0, 0),
  xpd = NA,
  family = FONT_FAMILY
)

draw_circos_extfig6f()

dev.off()

circos_img <- magick::image_read(
  TMP_PNG
)

circos_img <- magick::image_trim(
  circos_img
)

circos_img <- magick::image_border(
  circos_img,
  color = "white",
  geometry = "18x18"
)

circos_raster <- as.raster(
  circos_img
)

circos_grob <- grid::rasterGrob(
  circos_raster,
  interpolate = TRUE
)

p_extfig6f <- cowplot::ggdraw() +
  cowplot::draw_grob(
    circos_grob,
    x = 0,
    y = 0,
    width = 1,
    height = 1
  ) +
  theme(
    plot.margin = margin(
      0,
      0,
      0,
      0,
      unit = "pt"
    )
  )

save(
  p_extfig6f,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig6f.RData"
  )
)
