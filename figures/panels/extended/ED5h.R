options(scipen = 999)

library(ggplot2)
library(ggrepel)
library(cowplot)
library(dplyr)
library(grid)
library(magick)

ROOT <- "."

DATA_DIR <- "data/ext/tad_example"

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")

dir.create(
  OBJECT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

TAD_IMAGE_FILE <- file.path(
  ROOT, "data", "figures", "tad", "chr14.png"
)

TAD_REGION_BP <- c(21960000, 22600000)
TAD_KEEP_WIDTH <- 0.915
TAD_CROP_TOP_PX <- 260
TAD_KEEP_HEIGHT <- (3437 - TAD_CROP_TOP_PX) / 3543
TAD_IMAGE_X_ORIGINAL <- c(0.0517, 0.8740)

TOP_FILE <- file.path(
  DATA_DIR,
  "top.LYC06891.chr14_22371193.r2.txt"
)

SECOND_FILE <- file.path(
  DATA_DIR,
  "second.LYC06891.chr14_22059396.r2.txt"
)

gene <- "LYC06891"
tissue <- "muscle"
target_chr <- "chr14"

target_snp1 <- "chr14_22371193"
target_pos1 <- 22371193

target_snp2 <- "chr14_22059396"
target_pos2 <- 22059396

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

LD_COLORS <- c(
  "0.2" = "blue4",
  "0.4" = "skyblue",
  "0.6" = "darkgreen",
  "0.8" = "orange",
  "1"   = "red"
)

read_locus_file <- function(file) {

  x <- read.table(
    file,
    header = FALSE,
    stringsAsFactors = FALSE
  )

  colnames(x) <- c(
    "chr",
    "BP",
    "logp",
    "r2"
  )

  x <- x[
    is.finite(x$logp),
    ,
    drop = FALSE
  ]

  x$col <- NA_real_

  x$col[x$r2 <= 0.2] <- 0.2

  x$col[
    x$r2 > 0.2 &
      x$r2 <= 0.4
  ] <- 0.4

  x$col[
    x$r2 > 0.4 &
      x$r2 <= 0.6
  ] <- 0.6

  x$col[
    x$r2 > 0.6 &
      x$r2 <= 0.8
  ] <- 0.8

  x$col[
    x$r2 > 0.8 &
      x$r2 <= 1
  ] <- 1

  x
}

top_signal <- read_locus_file(
  TOP_FILE
)

second_signal <- read_locus_file(
  SECOND_FILE
)

start_bp <- min(
  min(top_signal$BP, na.rm = TRUE),
  min(second_signal$BP, na.rm = TRUE)
)

end_bp <- max(
  max(top_signal$BP, na.rm = TRUE),
  max(second_signal$BP, na.rm = TRUE)
)

ymax <- ceiling(
  max(
    top_signal$logp,
    second_signal$logp,
    na.rm = TRUE
  )
)

build_locus_track <- function(
    dat,
    target_pos,
    target_snp,
    show_title = FALSE,
    show_x_axis = FALSE,
    y_label = NULL
) {

  target_df <- dat %>%
    filter(
      BP == target_pos
    )

  p <- ggplot(
    dat,
    aes(
      x = BP / 1e6,
      y = logp,
      fill = factor(col)
    )
  ) +

    geom_point(
      shape = 21,
      size = 1.55,
      colour = "black",
      stroke = 0.18
    ) +

    geom_point(
      data = target_df,
      aes(
        x = BP / 1e6,
        y = logp
      ),
      inherit.aes = FALSE,
      shape = 23,
      size = 2.6,
      fill = "purple",
      colour = "black",
      stroke = 0.22
    ) +

    geom_vline(
      xintercept = target_pos1 / 1e6,
      linetype = "dashed",
      colour = "purple",
      linewidth = LINE_DATA,
      alpha = 0.55
    ) +

    geom_vline(
      xintercept = target_pos2 / 1e6,
      linetype = "dashed",
      colour = "purple",
      linewidth = LINE_DATA,
      alpha = 0.55
    ) +

    scale_fill_manual(
      values = LD_COLORS,
      drop = FALSE
    ) +

    scale_x_continuous(
      limits = c(
        start_bp,
        end_bp
      ) / 1e6,
      expand = c(
        0,
        0
      )
    ) +

    scale_y_continuous(
      limits = c(
        0,
        ymax
      ),
      expand = expansion(
        mult = c(
          0,
          0.03
        )
      )
    ) +

    labs(
      x = if (
        show_x_axis
      ) {
        "Chr14 position (Mb)"
      } else {
        NULL
      },
      y = y_label
    ) +

    theme_classic(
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

      plot.title = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TITLE,
        face = "italic",
        colour = "black",
        hjust = 0
      ),

      axis.title.y = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TITLE,
        colour = "black",
        face = "plain",
        margin = margin(
          r = 2
        )
      ),

      axis.text.y = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TEXT,
        colour = "black"
      ),

      axis.ticks.y = element_line(
        linewidth = LINE_AXIS,
        colour = "black"
      ),

      axis.title.x = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TITLE,
        colour = "black",
        face = "plain",
        margin = margin(
          t = 2
        )
      ),

      axis.text.x = if (
        show_x_axis
      ) {
        element_text(
          family = FONT_FAMILY,
          size = FS_AXIS_TEXT,
          colour = "black"
        )
      } else {
        element_blank()
      },

      axis.ticks.x = if (
        show_x_axis
      ) {
        element_line(
          linewidth = LINE_AXIS,
          colour = "black"
        )
      } else {
        element_blank()
      },

      plot.margin = margin(
        0,
        2,
        0,
        3,
        unit = "pt"
      )
    )

  if (show_title) {
    p <- p +
      ggtitle(
        gene
      )
  }

  if (nrow(target_df) > 0) {
    p <- p +
      ggrepel::geom_text_repel(
        data = target_df,
        aes(
          x = BP / 1e6,
          y = logp,
          label = target_snp
        ),
        inherit.aes = FALSE,
        family = FONT_FAMILY,
        size = FS_ANNOT / ggplot2::.pt,
        colour = "purple",
        box.padding = unit(
          0.25,
          "lines"
        ),
        point.padding = unit(
          0.18,
          "lines"
        ),
        min.segment.length = 0,
        segment.size = LINE_FINE,
        max.overlaps = Inf
      )
  }

  p
}

p_top <- build_locus_track(
  top_signal,
  target_pos = target_pos1,
  target_snp = target_snp1,
  show_title = FALSE,
  show_x_axis = FALSE,
  y_label = NULL
) + annotate("text", x = -Inf, y = Inf, label = "Rank-1 cis-sQTL",
  hjust = -0.08, vjust = 1.3, family = FONT_FAMILY,
  size = FS_ANNOT / ggplot2::.pt)

p_second <- build_locus_track(
  second_signal,
  target_pos = target_pos2,
  target_snp = target_snp2,
  show_title = FALSE,
  show_x_axis = TRUE,
  y_label = NULL
) + annotate("text", x = -Inf, y = Inf, label = "Rank-2 cis-sQTL",
  hjust = -0.08, vjust = 1.3, family = FONT_FAMILY,
  size = FS_ANNOT / ggplot2::.pt)

GFF_FILE <- "data/reference/lyc.geneModels(1).gff3"
gene_annotation <- as.data.frame(rtracklayer::import(GFF_FILE))
region_genes <- gene_annotation[
  gene_annotation$type == "gene" &
  as.character(gene_annotation$seqnames) %in% c(target_chr,"Corrected_scaffold_14") &
  gene_annotation$start <= TAD_REGION_BP[2] &
  gene_annotation$end >= TAD_REGION_BP[1], ]
region_ids <- intersect(as.character(region_genes$ID), gene)
GENE_DISPLAY_NAME <- "sf3b6" # Figure-legend name; ignore GFF Name aliases.
gene_exons <- gene_annotation[gene_annotation$type == "exon", ]
gene_exons$transcript_id <- as.character(gene_exons$Parent)
gene_exons$gene_id <- sub("\\.t[0-9]+$", "", gene_exons$transcript_id)
gene_exons <- gene_exons[gene_exons$gene_id %in% region_ids, ]
if (!nrow(gene_exons)) stop("No exon models in the TAD interval.")
missing_models <- setdiff(region_ids,unique(gene_exons$gene_id))
if (length(missing_models)) stop("Missing exon models: ",paste(missing_models,collapse=", "))
selected_transcripts <- vapply(split(gene_exons,gene_exons$gene_id), function(exons) {
  sizes <- vapply(split(exons,exons$transcript_id),function(tx)
    sum(IRanges::width(IRanges::reduce(IRanges::IRanges(tx$start,tx$end)))),numeric(1))
  names(sizes)[order(-sizes,names(sizes))[1]]
},character(1))
gene_exons <- gene_exons[gene_exons$transcript_id %in% selected_transcripts, ]
gene_models <- do.call(rbind,lapply(split(gene_exons,gene_exons$gene_id),function(exons)
  data.frame(id=exons$gene_id[1],start=min(exons$start),end=max(exons$end),
             strand=as.character(exons$strand[1]))))
gene_models <- gene_models[gene_models$start <= TAD_REGION_BP[2] &
                           gene_models$end >= TAD_REGION_BP[1], ]
gene_models$start <- pmax(gene_models$start,TAD_REGION_BP[1])
gene_models$end <- pmin(gene_models$end,TAD_REGION_BP[2])
gene_models <- gene_models[order(gene_models$start,gene_models$id), ]
label_span <- diff(TAD_REGION_BP)*0.15
lane_ends <- numeric(0)
gene_models$lane <- 0L
for (i in seq_len(nrow(gene_models))) {
  mid <- (gene_models$start[i]+gene_models$end[i])/2
  left <- min(gene_models$start[i],mid-label_span/2)
  right <- max(gene_models$end[i],mid+label_span/2)
  free <- which(lane_ends < left)
  lane <- if (length(free)) free[1] else length(lane_ends)+1L
  gene_models$lane[i] <- lane
  lane_ends[lane] <- right+diff(TAD_REGION_BP)*0.015
}
GENE_LANES <- length(lane_ends)
message("ExtFig5h: ",nrow(gene_models)," gene models in ",GENE_LANES," rows")
rm(gene_annotation)

tad_image <- magick::image_read(
  TAD_IMAGE_FILE
)

tad_info <- magick::image_info(tad_image)
tad_crop_width <- as.integer(ceiling(tad_info$width[1] * TAD_KEEP_WIDTH))
tad_crop_height <- as.integer(round(tad_info$height[1] * TAD_KEEP_HEIGHT))
tad_image <- magick::image_crop(
  tad_image,
  geometry = sprintf(
    "%dx%d+0+%d",
    tad_crop_width,
    tad_crop_height,
    TAD_CROP_TOP_PX
  ),
  repage = TRUE
)
TAD_IMAGE_X <- TAD_IMAGE_X_ORIGINAL * tad_info$width[1] / tad_crop_width

tad_raster <- as.raster(
  tad_image
)

tad_grob <- grid::rasterGrob(
  tad_raster,
  width = unit(1, "npc"), height = unit(1, "npc"),
  interpolate = TRUE
)

p_tad <- ggdraw() +
  draw_grob(
    tad_grob,
    x = 0,
    y = 0,
    width = 1,
    height = 1
  )

locus_grobs <- cowplot::align_plots(
  p_top, p_second, align = "v", axis = "lr"
)
panel_columns <- locus_grobs[[1]]$layout[
  locus_grobs[[1]]$layout$name == "panel", c("l", "r")
]
zoom_x <- (TAD_REGION_BP - start_bp) / (end_bp - start_bp)
if (any(zoom_x < 0 | zoom_x > 1)) {
  stop("TAD_REGION_BP must lie within the locus tracks' genomic range.")
}
make_zoom_row <- function(grob) {
  row <- gtable::gtable(widths = locus_grobs[[1]]$widths,
                        heights = unit(1, "null"))
  gtable::gtable_add_grob(row, grob, t = 1,
    l = panel_columns$l, r = panel_columns$r, clip = "off")
}
zoom_grob <- grid::polygonGrob(
  x = c(TAD_IMAGE_X[1], TAD_IMAGE_X[2], zoom_x[2], zoom_x[1]),
  y = c(1, 1, 0, 0), default.units = "npc",
  gp = gpar(fill = scales::alpha("#8C79A8", 0.12),
            col = "#82708F", lwd = 0.55)
)
gene_x <- function(bp) TAD_IMAGE_X[1] +
  (bp - TAD_REGION_BP[1]) / diff(TAD_REGION_BP) * diff(TAD_IMAGE_X)
GENE_EXON_MIN_WIDTH_MM <- 0.55
GENE_EXON_HEIGHT_MM <- 1.3
gene_parts <- lapply(seq_len(nrow(gene_models)),function(i) {
  m <- gene_models[i, ]
  exons <- gene_exons[gene_exons$gene_id == m$id &
    gene_exons$start <= TAD_REGION_BP[2] & gene_exons$end >= TAD_REGION_BP[1], ]
  exons$start <- pmax(exons$start,TAD_REGION_BP[1])
  exons$end <- pmin(exons$end,TAD_REGION_BP[2])
  y <- 1-(m$lane-0.28)/GENE_LANES
  forward <- m$strand == "+"
  grid::grobTree(
    grid::segmentsGrob(x0=gene_x(m$start),x1=gene_x(m$end),y0=y,y1=y,
      gp=gpar(col="black",lwd=0.7)),
    grid::rectGrob(x=gene_x((exons$start+exons$end)/2),y=y,
      width=grid::unit.pmax(unit((exons$end-exons$start+1)/diff(TAD_REGION_BP)*
        diff(TAD_IMAGE_X),"npc"),unit(rep(GENE_EXON_MIN_WIDTH_MM,nrow(exons)),"mm")),
      height=unit(GENE_EXON_HEIGHT_MM,"mm"),gp=gpar(fill="black",col=NA)),
    grid::segmentsGrob(x0=gene_x(if(forward) m$start else m$end),
      x1=gene_x(if(forward) m$end else m$start),
      y0=y+0.22/GENE_LANES,y1=y+0.22/GENE_LANES,
      arrow=grid::arrow(length=unit(0.8,"mm")),gp=gpar(col="#B33A3A",lwd=0.65)),
    grid::textGrob(GENE_DISPLAY_NAME,x=gene_x((m$start+m$end)/2),y=y+0.52/GENE_LANES,
      gp=gpar(fontfamily=FONT_FAMILY,fontface="italic",fontsize=FS_ANNOT))
  )
})
gene_grob <- do.call(grid::grobTree,gene_parts)

tad_aspect <- nrow(tad_raster)/ncol(tad_raster)
GENE_ROW_ASPECT <- 0.16 * GENE_LANES # Allow space for every gene-model row.
tad_inner <- gtable::gtable(widths=unit(1,"null"),
  heights=unit(c(GENE_ROW_ASPECT,tad_aspect,0.10),"null"))
tad_inner <- gtable::gtable_add_grob(tad_inner,gene_grob,t=1,l=1,clip="off")
tad_inner <- gtable::gtable_add_grob(tad_inner,tad_grob,t=2,l=1,clip="on")
tad_inner <- gtable::gtable_add_grob(tad_inner,zoom_grob,t=3,l=1,clip="off")
tad_inner$vp <- viewport(layout.pos.row=1,layout.pos.col=1)
tad_fitted <- grobTree(tad_inner, vp=viewport(layout=grid.layout(
  1,1,widths=unit(1,"null"),heights=unit(GENE_ROW_ASPECT+tad_aspect+0.10,"null"),
  respect=TRUE,just=c("centre","bottom"))))
tad_zoom_block <- make_zoom_row(tad_fitted)
p_signal_stack <- patchwork::wrap_plots(p_top,p_second,ncol=1,heights=c(1,1))
p_signal_stack <- patchwork::patchworkGrob(p_signal_stack)
signal_panel_rows <- p_signal_stack$layout$t[
  grepl("^panel-[0-9]+$", p_signal_stack$layout$name)]
if (!length(signal_panel_rows)) stop("Cannot locate ExtFig5h signal panels.")
signal_top_row <- min(signal_panel_rows)
if (signal_top_row > 1L)
  p_signal_stack$heights[seq_len(signal_top_row-1L)] <- unit(0,"pt")

GENE_TRACK_H <- 0.38 * GENE_LANES
p_extfig5h_body <- gtable::gtable(
  widths=unit(1,"null"),
  heights=unit(c(GENE_TRACK_H+1.35,2.00),"null"))
p_extfig5h_body <- gtable::gtable_add_grob(
  p_extfig5h_body,tad_zoom_block,t=1,l=1,clip="off")
p_extfig5h_body <- gtable::gtable_add_grob(
  p_extfig5h_body,p_signal_stack,t=2,l=1,clip="off")

p_shared_y <- cowplot::ggdraw() + cowplot::draw_label(
  expression(-log[10](italic(P))), angle = 90,
  x = 0.5, y = 1 / (GENE_TRACK_H + 1.35 + 1 + 1),
  fontfamily = FONT_FAMILY, size = FS_AXIS_TITLE
)
p_extfig5h <- cowplot::plot_grid(
  p_shared_y, p_extfig5h_body, nrow = 1, rel_widths = c(0.035, 1)
)

save(
  p_extfig5h,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig5h.RData"
  )
)
