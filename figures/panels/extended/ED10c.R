LOCUS_POINT_SIZE <- 1
LOCUS_POINT_ALPHA <- 0.55
LEAD_POINT_SIZE <- 1.4   # purple lead diamond (was fixed at 2)

library(ggplot2)
library(cowplot)
library(grid)

ROOT <- "."

DATA_DIR <- file.path(ROOT, "data", "lycgtexplot", "loci", "chr5")

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
dir.create(OBJECT_DIR, recursive=TRUE, showWarnings=FALSE)

GENE_NAME <- "Dld"

GWAS_FILE <- file.path(
  DATA_DIR,
  "liver_LYC21321_LYC21321.t1_LYC21321_chr5_-.gwas_r2plot.txt"
)

QTL_FILES <- list(
  Liver = file.path(
    DATA_DIR,
    "liver_LYC21321_LYC21321.t1_LYC21321_chr5_-.eqtl_r2plot.txt"
  ),
  Muscle = file.path(
    DATA_DIR,
    "muscle_LYC21321_LYC21321.t1_LYC21321_chr5_-.eqtl_r2plot.txt"
  ),
  Brain = file.path(
    DATA_DIR,
    "brain_LYC21321_LYC21321.t1_LYC21321_chr5_-.eqtl_r2plot.txt"
  ),
  Intestine = file.path(
    DATA_DIR,
    "intestine_LYC21321_LYC21321.t1_LYC21321_chr5_-.eqtl_r2plot.txt"
  )
)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")
FS_AXIS_TITLE <- 7
FS_AXIS_TEXT <- 6
FS_ANNOT <- 6
LINE_AXIS <- 0.35
LINE_DATA <- 0.45

LD_COLS <- c(
  "0.2"="blue4",
  "0.4"="skyblue",
  "0.6"="darkgreen",
  "0.8"="orange",
  "1"="red"
)

add_ld_color <- function(df){
  df$col <- NA_character_
  df$col[df$r2 <= 0.2] <- "0.2"
  df$col[df$r2 > 0.2 & df$r2 <= 0.4] <- "0.4"
  df$col[df$r2 > 0.4 & df$r2 <= 0.6] <- "0.6"
  df$col[df$r2 > 0.6 & df$r2 <= 0.8] <- "0.8"
  df$col[df$r2 > 0.8] <- "1"
  df
}

read_locus <- function(file){
  x <- read.table(file, header=FALSE)
  colnames(x) <- c("chr","BP","logp","r2")
  x <- x[is.finite(x$logp),,drop=FALSE]
  add_ld_color(x)
}

gwas <- read_locus(GWAS_FILE)
qtl_list <- lapply(QTL_FILES, read_locus)

all_BP <- c(gwas$BP, unlist(lapply(qtl_list, `[[`, "BP")))
xlim_mb <- range(all_BP, na.rm=TRUE)/1e6

LEAD_RANK <- 1
stopifnot(LEAD_RANK <= nrow(gwas))

gwas_order <- order(gwas$logp, decreasing = TRUE)
lead_snp <- gwas[gwas_order[LEAD_RANK], , drop = FALSE]
lead_pos <- lead_snp$BP[1]

plot_track <- function(df, track_name, show_x=FALSE, is_lead=FALSE){

  p <- ggplot(
    df,
    aes(x=BP/1e6, y=logp, fill=factor(col))
  ) +
    geom_vline(
      xintercept=lead_pos/1e6,
      linetype="dashed",
      linewidth=LINE_DATA,
      colour="black"
    ) +
    geom_point(
      shape = 21,
      size = LOCUS_POINT_SIZE,
      colour = "black", # Very thin border; alpha also softens the outline.
      alpha = LOCUS_POINT_ALPHA,
      stroke = 0.08
    ) +
    scale_fill_manual(values=LD_COLS, drop=FALSE) +
    scale_x_continuous(
      limits=xlim_mb,
      expand=c(0.01,0)
    ) +
    labs(x=NULL,y=NULL) +
    annotate(
      "text",
      x=xlim_mb[1] + diff(xlim_mb)*0.025,
      y=Inf,
      label=track_name,
      hjust=0,
      vjust=1.25,
      family=FONT_FAMILY,
      size=FS_ANNOT/ggplot2::.pt
    ) +
    theme_classic(
      base_family=FONT_FAMILY,
      base_size=FS_AXIS_TEXT
    ) +
    theme(
      legend.position="none",
      axis.title=element_blank(),
      axis.text.y=element_text(size=FS_AXIS_TEXT, colour="black"),
      axis.ticks.y=element_line(linewidth=LINE_AXIS),
      panel.border=element_rect(
        fill=NA,
        colour="black",
        linewidth=LINE_AXIS
      ),
      axis.line=element_blank(),
      plot.margin=margin(0,0,0,0,unit="pt")
    )

  lead_pt <- df[df$BP == lead_pos, , drop=FALSE]

  if(nrow(lead_pt) > 0){
    lead_pt <- lead_pt[which.max(lead_pt$logp), , drop=FALSE]
    p <- p +
      geom_point(
        data=lead_pt,
        aes(x=BP/1e6, y=logp),
        inherit.aes=FALSE,
        shape=23,
        size=LEAD_POINT_SIZE,
        fill="purple",
        colour="black",
        stroke=0.2
      )
  }

  if(is_lead){

    ld <- df[df$BP == lead_pos, , drop=FALSE]

    if(nrow(ld) > 0){

      ld <- ld[which.max(ld$logp), , drop=FALSE]
      ld$snp_label <- paste0(ld$chr, "_", ld$BP)

      p <- p +

        geom_text(
          data=ld,
          aes(
            x=BP/1e6,
            y=logp,
            label=snp_label
          ),
          inherit.aes=FALSE,
          hjust=0.5,
          vjust=-0.65,
          family=FONT_FAMILY,
          size=FS_ANNOT/ggplot2::.pt,
          colour="purple"
        ) +

        scale_y_continuous(
          expand=expansion(
            mult=c(0.03,0.16)
          )
        )
    }
  }

  if(show_x){
    p <- p +
      labs(
        x="Chr5 position (Mb)"
      ) +
      theme(
        axis.title.x=element_text(
          family=FONT_FAMILY,
          size=FS_AXIS_TITLE,
          colour="black"
        ),
        axis.text.x=element_text(
          family=FONT_FAMILY,
          size=FS_AXIS_TEXT,
          colour="black"
        ),
        axis.ticks.x=element_line(linewidth=LINE_AXIS)
      )
  } else {
    p <- p +
      theme(
        axis.text.x=element_blank(),
        axis.ticks.x=element_blank()
      )
  }

  p
}

tracks <- list()
tracks[["GWAS"]] <- plot_track(
  gwas,
  "GWAS",
  show_x=FALSE,
  is_lead=FALSE
)

for(i in seq_along(qtl_list)){
  nm <- names(qtl_list)[i]
  tracks[[nm]] <- plot_track(
    qtl_list[[i]],
    nm,
    show_x=(i==length(qtl_list)),
    is_lead=(i==1)
  )
}

p_tracks <- patchwork::wrap_plots(
  tracks, ncol=1, heights=rep(1,length(tracks))
)
p_tracks <- patchwork::patchworkGrob(p_tracks)
c_first_panel <- p_tracks$layout[p_tracks$layout$name == "panel-1", , drop=FALSE]
if (nrow(c_first_panel) != 1L) stop("Cannot locate ExtFig10c first panel.")
if (c_first_panel$t > 1L)
  p_tracks$heights[seq_len(c_first_panel$t-1L)] <- grid::unit(0,"pt")

p_y <- ggdraw() +
  draw_label(
    expression(-log[10](P)),
    angle=90,
    fontfamily=FONT_FAMILY,
    size=FS_AXIS_TITLE
  )

p_extfig10c <- plot_grid(
  p_y,
  p_tracks,
  ncol=2,
  rel_widths=c(0.055,1),
  align="none"
)

attr(p_extfig10c,"zoom_gutters") <- list(
  left=sum(p_tracks$widths[seq_len(c_first_panel$l-1L)]),
  right=sum(p_tracks$widths[seq.int(c_first_panel$r+1L,length(p_tracks$widths))]),
  ylabel_fraction=0.055/1.055)

save(
  p_extfig10c,
  file=file.path(OBJECT_DIR,"ExtendedDataFig10c.RData")
)
