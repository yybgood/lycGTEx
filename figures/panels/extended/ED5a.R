options(scipen = 999)

library(ggplot2)
library(data.table)
library(cowplot)
library(dplyr)
library(scales)
library(stringr)
library(rtracklayer)
library(grid)

ROOT <- "."

DATA_DIR <- "data/ext/ef5a.chr19_22672610_cluster_plot"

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

LINE_AXIS   <- 0.18
LINE_DATA   <- 0.26
LINE_BORDER <- 0.12
LINE_FINE   <- 0.06

target_chrom <- "chr19"
center_bp <- 22672610
target_snp_name <- "chr19_22672610"

ne_files <- c(
  "neLYC12021.r2.txt",
  "neLYC12032.r2.txt",
  "neLYC12034.r2.txt"
)

pos_files <- c(
  "posLYC12062.r2.txt",
  "posLYC12065.r2.txt"
)

txt_path <- file.path(
  DATA_DIR,
  "chr19_22672610_GWASbeta.txt"
)

gff_path <- "data/reference/lyc.bestGeneModels.gff3"

chrom_convert <- function(x) sub("^Corrected_scaffold_", "chr", as.character(x))

r2_cols <- c(
  "0-0.2"   = "navy",
  "0.2-0.4" = "skyblue",
  "0.4-0.6" = "green4",
  "0.6-0.8" = "orange",
  "0.8-1.0" = "red"
)

global_xlims <- c(
  22000000,
  23200000
)

x_breaks <- c(
  22000000,
  22400000,
  22800000,
  23200000
)

x_labels <- c(
  "22 Mb",
  "22.4 Mb",
  "22.8 Mb",
  "23.2 Mb"
)

gene_map <- c(
  "LYC12021" = "zbtb22",
  "LYC12032" = "lipe",
  "LYC12034" = "ddx6",
  "LYC12062" = "tekt2",
  "LYC12065" = "zbtb22"
)

plot_qtl_track <- function(
    df,
    title_text,
    is_first_track = FALSE,
    group_tag = ""
) {

  final_title <- tolower(
    paste0(
      title_text,
      group_tag
    )
  )

  df_filtered <- df %>%
    filter(LogP >= 10)

  target_point <- df %>%
    filter(BP == center_bp)

  max_logp <- max(
    df_filtered$LogP,
    na.rm = TRUE
  )

  y_min_val <- 10
  y_max_val <- max_logp +
    (max_logp - y_min_val) * 0.35

  y_breaks_3 <- round(
    c(
      y_min_val,
      (y_min_val + max_logp) / 2,
      max_logp
    ),
    1
  )

  p <- ggplot(
    df_filtered,
    aes(
      x = BP,
      y = LogP
    )
  ) +

    geom_vline(
      xintercept = center_bp,
      linetype = "dashed",
      colour = "purple",
      linewidth = LINE_DATA,
      alpha = 0.65
    ) +

    geom_point(
      aes(fill = R2_bin),
      shape = 21,
      size = 1.55,
      colour = "black",
      stroke = 0.18
    ) +

    geom_point(
      data = target_point,
      aes(
        x = BP,
        y = LogP
      ),
      shape = 23,
      size = 2.5,
      fill = "purple",
      colour = "black",
      stroke = 0.22
    ) +

    annotate(
      "text",
      x = global_xlims[1] +
        diff(global_xlims) * 0.015,
      y = y_max_val -
        (y_max_val - y_min_val) * 0.05,
      label = final_title,
      hjust = 0,
      vjust = 1,
      size = FS_ANNOT / ggplot2::.pt,
      family = FONT_FAMILY,
      fontface = "bold.italic",
      colour = "black"
    )

  if (
    is_first_track &&
      nrow(target_point) > 0
  ) {
    p <- p +
      geom_text(
        data = target_point,
        aes(
          x = BP,
          y = LogP,
          label = target_snp_name
        ),
        vjust = -0.8,
        size = FS_ANNOT / ggplot2::.pt,
        family = FONT_FAMILY,
        fontface = "bold",
        colour = "purple"
      )
  }

  p +
    scale_fill_manual(
      values = r2_cols,
      drop = FALSE
    ) +
    scale_x_continuous(
      limits = global_xlims,
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      limits = c(
        y_min_val,
        y_max_val
      ),
      breaks = y_breaks_3,
      expand = expansion(
        mult = c(
          0.05,
          0
        )
      )
    ) +
    labs(
      y = NULL
    ) +
    theme_bw(
      base_family = FONT_FAMILY,
      base_size = FS_AXIS_TEXT
    ) +
    theme(
      panel.grid = element_blank(),

      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = LINE_BORDER
      ),

      axis.line = element_blank(),
      legend.position = "none",
      plot.title = element_blank(),

      axis.title.y = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TITLE,
        face = "plain",
        colour = "black",
        margin = margin(r = 2)
      ),

      axis.title.x = element_blank(),

      axis.text.y = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TEXT,
        colour = "black",
        face = "plain"
      ),

      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),

      axis.ticks.y = element_line(
        linewidth = LINE_AXIS,
        colour = "black"
      ),

      plot.margin = margin(
        ifelse(
          is_first_track,
          3,
          0
        ),
        2,
        0,
        3,
        unit = "pt"
      )
    )
}

qtl_tracks <- list()

all_files <- c(
  ne_files,
  pos_files
)

for (ii in seq_along(all_files)) {

  f <- all_files[ii]

  df <- fread(
    file.path(
      DATA_DIR,
      f
    )
  )

  colnames(df)[1:5] <- c(
    "Chr",
    "BP",
    "LogP",
    "Beta",
    "R2"
  )

  gene_code <- sub(
    "ne|pos",
    "",
    sub(
      ".r2.txt",
      "",
      f,
      fixed = TRUE
    )
  )

  gene_real <- gene_map[
    gene_code
  ]

  group_tag <- ifelse(
    f %in% ne_files,
    " (positive regulation)",
    " (negative regulation)"
  )

  df <- df %>%
    mutate(
      R2_bin = cut(
        R2,
        breaks = c(
          -Inf,
          0.2,
          0.4,
          0.6,
          0.8,
          1.0
        ),
        labels = names(
          r2_cols
        )
      )
    )

  qtl_tracks[[ii]] <- plot_qtl_track(
    df,
    gene_real,
    is_first_track = (ii == 1),
    group_tag = group_tag
  )
}

raw_data <- read.table(
  txt_path,
  header = FALSE,
  stringsAsFactors = FALSE
)

eqtl_df <- raw_data %>%
  select(
    gene_id = V1,
    snp_name = V2,
    distance = V3,
    beta = V5
  ) %>%
  mutate(
    snp_pos = center_bp,
    plot_y = beta,
    abs_pos = snp_pos + distance,
    y_min = ifelse(
      plot_y > 0,
      plot_y,
      plot_y - 0.5
    ),
    y_max = ifelse(
      plot_y > 0,
      plot_y + 0.5,
      plot_y
    ),
    gene_id = tolower(
      ifelse(
        gene_id %in% names(gene_map),
        gene_map[gene_id],
        gene_id
      )
    )
  )

x_range_val <- diff(
  global_xlims
)

y_box_min <- min(
  eqtl_df$y_min,
  na.rm = TRUE
) - 0.5

y_box_max <- max(
  eqtl_df$y_max,
  na.rm = TRUE
) + 0.5

beta_breaks_3 <- c(
  -2,
  0,
  2
)

beta_box_plot <- ggplot() +
  geom_vline(
    xintercept = center_bp,
    linetype = "dashed",
    colour = "purple",
    linewidth = LINE_DATA,
    alpha = 0.65
  ) +

  geom_hline(
    yintercept = 0,
    colour = "black",
    linewidth = LINE_AXIS
  ) +

  geom_col(
    data = eqtl_df,
    aes(
      x = abs_pos,
      y = plot_y,
      fill = beta > 0
    ),
    width = x_range_val / 75,
    colour = "black",
    linewidth = LINE_BORDER,
    show.legend = FALSE
  ) +

  geom_errorbar(
    data = eqtl_df,
    aes(
      x = abs_pos,
      ymin = y_min,
      ymax = y_max
    ),
    width = x_range_val / 150,
    colour = "black",
    linewidth = LINE_DATA
  ) +

  scale_fill_manual(
    values = c(
      "TRUE" = "#8e44ad",
      "FALSE" = "#c0392b"
    )
  ) +

  geom_point(
    aes(
      x = center_bp,
      y = 0
    ),
    colour = "#004e7c",
    size = 2.0
  ) +

  scale_x_continuous(
    limits = global_xlims,
    expand = c(0, 0),
    breaks = x_breaks,
    labels = x_labels
  ) +

  scale_y_continuous(
    limits = c(
      y_box_min,
      y_box_max
    ),
    breaks = beta_breaks_3,
    expand = expansion(
      mult = c(
        0.04,
        0.04
      )
    )
  ) +

  labs(
    y = "Effect size (beta)"
  ) +

  theme_bw(
    base_family = FONT_FAMILY,
    base_size = FS_AXIS_TEXT
  ) +

  theme(
    panel.grid = element_blank(),

    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = LINE_BORDER
    ),

    axis.line = element_blank(),
    plot.title = element_blank(),

    axis.title.y = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TITLE,
      face = "plain",
      colour = "black",
      margin = margin(r = 2)
    ),

    axis.title.x = element_blank(),

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "black",
      face = "plain"
    ),

    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "black",
      face = "plain",
      margin = margin(t = 2)
    ),

    axis.ticks = element_line(
      linewidth = LINE_AXIS,
      colour = "black"
    ),

    axis.ticks.length.x = unit(
      0.8,
      "mm"
    ),

    plot.margin = margin(
      0,
      2,
      2,
      3,
      unit = "pt"
    )
  )

model_layout <- raw_data %>%
  transmute(gene_code = V1, abs_pos = center_bp + V3, beta = V5,
    gene_name = tolower(ifelse(V1 %in% names(gene_map), gene_map[V1], V1))) %>%
  mutate(
    model_side = ifelse(gene_code %in% c("LYC12021", "LYC12062"), 1, -1),
    model_y = unname(c(LYC12021=-0.85, LYC12032=-2.10, LYC12034=-0.65,
                      LYC12062=0.70, LYC12065=1.45)[gene_code]),
    model_x = abs_pos + model_side*x_range_val*0.115
  )

model_exons <- as.data.frame(import(gff_path)) %>%
  filter(type == "exon") %>%
  mutate(
    chrom = chrom_convert(seqnames),
    transcript_id = as.character(Parent),
    gene_code = sub("\\.t[0-9]+$", "", transcript_id)
  ) %>%
  filter(chrom == target_chrom) %>%
  inner_join(model_layout, by = "gene_code") %>%
  group_by(gene_code) %>%
  filter(transcript_id == transcript_id[1]) %>%
  ungroup() %>%
  group_by(gene_code) %>%
  mutate(
    gene_mid = (min(start) + max(end))/2,
    model_scale = pmin(1, x_range_val*0.085 / pmax(1, max(end)-min(start))),
    model_start = model_x + (start-gene_mid)*model_scale,
    model_end = model_x + (end-gene_mid)*model_scale
  ) %>% ungroup()
model_ranges <- model_exons %>%
  group_by(gene_code, gene_name, model_x, model_y, abs_pos, beta, strand) %>%
  summarise(s=min(model_start), e=max(model_end), .groups="drop") %>%
  mutate(
    leader_x = ifelse(model_x < abs_pos, e+x_range_val*0.010,
                                            s-x_range_val*0.010),
    leader_end_x = abs_pos + sign(model_x-abs_pos)*x_range_val/150,
    leader_end_y = beta*0.70,
    leader_end_y = ifelse(gene_code=="LYC12032", beta-0.5, leader_end_y)
  )

GENE_INSET_WIDTH <- x_range_val * 0.15
GENE_INSET_HEIGHT <- 0.70
GENE_INSET_FONT_SIZE <- 7

make_gene_inset <- function(exons, gene_label, gene_strand, border_colour) {
  gene_start <- min(exons$start)
  gene_end <- max(exons$end)
  gene_span <- max(1, gene_end-gene_start)
  exons$inset_start <- 0.12 + 0.76*(exons$start-gene_start)/gene_span
  exons$inset_end <- 0.12 + 0.76*(exons$end-gene_start)/gene_span
  mini <- ggplot() +
    annotate("segment", x=0.12, xend=0.88, y=0.35, yend=0.35,
      linewidth=0.25, colour="black") +
    geom_rect(data=exons,
      aes(xmin=inset_start, xmax=inset_end, ymin=0.23, ymax=0.47),
      fill="black", colour=NA) +
    annotate("segment", x=ifelse(gene_strand=="+",0.88,0.12),
      xend=ifelse(gene_strand=="+",0.96,0.04), y=0.35,yend=0.35,
      linewidth=0.22,colour="red",arrow=arrow(length=unit(0.8,"mm"))) +
    annotate("text", x=0.5,y=0.79,label=gene_label,
      family=FONT_FAMILY,fontface="italic",size=GENE_INSET_FONT_SIZE/ggplot2::.pt) +
    scale_x_continuous(limits=c(0,1),expand=c(0,0)) +
    scale_y_continuous(limits=c(0,1),expand=c(0,0)) +
    theme_void() +
    theme(plot.background=element_rect(fill="white",colour=border_colour,linewidth=0.25),
          plot.margin=margin(1,1,1,1,unit="pt"))
  ggplot2::ggplotGrob(mini)
}
model_ranges$leader_x <- model_ranges$model_x +
  sign(model_ranges$abs_pos-model_ranges$model_x)*GENE_INSET_WIDTH/2
beta_box_plot <- beta_box_plot +
  geom_segment(data=model_ranges,
    aes(x=leader_x,xend=leader_end_x,y=model_y,yend=leader_end_y),
    colour="grey55",linewidth=0.12,
    arrow=arrow(length=unit(0.7,"mm"),type="open"))
for (ii in seq_len(nrow(model_ranges))) {
  model <- model_ranges[ii, ]
  exon_subset <- model_exons[model_exons$gene_code==model$gene_code, ]
  inset <- make_gene_inset(exon_subset, model$gene_name, as.character(model$strand),
                          ifelse(model$beta>0,"#8e44ad","#c0392b"))
  beta_box_plot <- beta_box_plot + annotation_custom(inset,
    xmin=model$model_x-GENE_INSET_WIDTH/2, xmax=model$model_x+GENE_INSET_WIDTH/2,
    ymin=model$model_y-GENE_INSET_HEIGHT/2,ymax=model$model_y+GENE_INSET_HEIGHT/2)
}

qtl_tracks[[3]] <- qtl_tracks[[3]] + labs(y=expression(-log[10](P)))
all_tracks <- c(qtl_tracks, list(beta_box_plot))
track_grobs <- lapply(all_tracks, ggplot2::ggplotGrob)
aligned_tracks <- cowplot::align_plots(
  plotlist=track_grobs, align="v", axis="lr"
)
for (ii in seq_along(aligned_tracks)) {
  track_grob <- aligned_tracks[[ii]]
  stopifnot(inherits(track_grob, "gtable"))
  panel_row <- track_grob$layout[track_grob$layout$name == "panel", ]
  stopifnot(nrow(panel_row) == 1L)
  rows_above <- seq_len(panel_row$t - 1L)
  track_grob$heights[rows_above] <- unit(0, "pt")
  if (ii <= length(qtl_tracks) && panel_row$b < length(track_grob$heights)) {
    rows_below <- seq.int(panel_row$b + 1L, length(track_grob$heights))
    track_grob$heights[rows_below] <- unit(0, "pt")
  }
  aligned_tracks[[ii]] <- track_grob
}
p_extfig5a <- cowplot::plot_grid(plotlist=aligned_tracks, ncol=1,
  rel_heights=c(rep(2,5), 6.5))

save(
  p_extfig5a,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig5a.RData"
  )
)
