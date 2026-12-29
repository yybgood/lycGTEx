LOCUS_POINT_SIZE <- 0.85
LOCUS_POINT_ALPHA <- 0.55

options(scipen = 999)

library(ggplot2)
library(cowplot)
library(grid)

ROOT <- "."

DATA_DIR <- file.path(ROOT, "data", "lycgtexplot", "loci", "chr16")

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
dir.create(OBJECT_DIR, recursive = TRUE, showWarnings = FALSE)

GENE_NAME <- "Slc27a4"

GWAS_FILE <- file.path(
  DATA_DIR,
  "liver_LYC08640_chr16_16992137_16992318_clu_75635_+.gwas_r2plot.txt"
)

QTL_FILES <- list(
  "Liver PSI1" = file.path(
    DATA_DIR,
    "liver_LYC08640_chr16_16992137_16992318_clu_75635_+.eqtl_r2plot.txt"
  ),
  "Liver PSI2" = file.path(
    DATA_DIR,
    "liver_LYC08640_chr16_16992137_16992381_clu_75635_+.eqtl_r2plot.txt"
  )
)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_ANNOT      <- 6

LINE_AXIS <- 0.35
LINE_DATA <- 0.45

LD_COLORS <- c(
  "0.2" = "blue4",
  "0.4" = "skyblue",
  "0.6" = "darkgreen",
  "0.8" = "orange",
  "1"   = "red"
)

add_ld_color <- function(df) {
  df$col <- NA_character_
  df$col[df$r2 <= 0.2] <- "0.2"
  df$col[df$r2 > 0.2 & df$r2 <= 0.4] <- "0.4"
  df$col[df$r2 > 0.4 & df$r2 <= 0.6] <- "0.6"
  df$col[df$r2 > 0.6 & df$r2 <= 0.8] <- "0.8"
  df$col[df$r2 > 0.8] <- "1"
  df
}

read_locus <- function(file) {
  x <- read.table(file, header = FALSE)
  colnames(x) <- c("chr", "BP", "logp", "r2")
  x <- x[is.finite(x$logp), , drop = FALSE]
  add_ld_color(x)
}

gwas <- read_locus(GWAS_FILE)
qtl_list <- lapply(QTL_FILES, read_locus)

all_BP <- c(gwas$BP, unlist(lapply(qtl_list, `[[`, "BP")))
xmin <- min(all_BP, na.rm = TRUE)
xmax <- max(all_BP, na.rm = TRUE)
xlim_mb <- c(xmin, xmax) / 1e6

first_qtl <- qtl_list[[1]]
lead_snp <- first_qtl[which.max(first_qtl$logp), , drop = FALSE]
lead_pos <- lead_snp$BP[1]
lead_name <- paste0(lead_snp$chr[1], "_", lead_pos)

plot_track <- function(
    df,
    track_name,
    show_x = FALSE,
    highlight_lead = FALSE
) {

  p <- ggplot(
    df,
    aes(
      x = BP / 1e6,
      y = logp,
      fill = factor(col)
    )
  ) +
    geom_vline(
      xintercept = lead_pos / 1e6,
      linetype = "dashed",
      linewidth = LINE_DATA,
      colour = "black"
    ) +
    geom_point(
      shape = 21,
      size = LOCUS_POINT_SIZE,
      colour = "transparent", # Valid colour; NA can remove the entire point.
      alpha = LOCUS_POINT_ALPHA,
      stroke = 0
    ) +
    scale_fill_manual(values = LD_COLORS, drop = FALSE) +
    scale_x_continuous(
      limits = xlim_mb,
      expand = c(0.01, 0)
    ) +
    labs(x = NULL, y = NULL, title = if (track_name == "GWAS") " " else NULL) +
    theme_classic(
      base_family = FONT_FAMILY,
      base_size = FS_AXIS_TEXT
    ) +
    theme(
      legend.position = "none",
      plot.title = element_text(size=FS_AXIS_TITLE, margin=margin(b=1)),
      axis.title = element_blank(),
      axis.text.y = element_text(
        size = FS_AXIS_TEXT,
        colour = "black"
      ),
      axis.ticks.y = element_line(
        linewidth = LINE_AXIS
      ),
      panel.border = element_rect(
        fill = NA,
        colour = "black",
        linewidth = LINE_AXIS
      ),
      axis.line = element_blank(),
      plot.margin = margin(0, 0, 0, 0, unit = "pt")
    ) +
    annotate(
      "text",
      x = xlim_mb[1] + diff(xlim_mb) * 0.025,
      y = Inf,
      label = track_name,
      hjust = 0,
      vjust = 1.25,
      family = FONT_FAMILY,
      size = FS_ANNOT / ggplot2::.pt,
      colour = "black"
    )

  if (highlight_lead) {
    lead_df <- df[df$BP == lead_pos, , drop = FALSE]

    if (nrow(lead_df) > 0) {
      p <- p +
        geom_point(
          data = lead_df,
          shape = 23,
          size = 2.0,
          fill = "purple",
          colour = "black",
          stroke = 0.2
        ) +
        annotate(
          "text",
          x = lead_pos / 1e6,
          y = max(df$logp, na.rm = TRUE),
          label = lead_name,
          hjust = -0.05,
          vjust = -0.35,
          family = FONT_FAMILY,
          size = FS_ANNOT / ggplot2::.pt,
          colour = "purple"
        )
    }
  }

  if (show_x) {
    p <- p +
      labs(
        x = "Chr16 position (Mb)"
      ) +
      theme(
        axis.title.x = element_text(
          family = FONT_FAMILY,
          size = FS_AXIS_TITLE,
          colour = "black",
          margin = margin(t = 2)
        ),
        axis.text.x = element_text(
          family = FONT_FAMILY,
          size = FS_AXIS_TEXT,
          colour = "black"
        ),
        axis.ticks.x = element_line(
          linewidth = LINE_AXIS
        )
      )
  } else {
    p <- p +
      theme(
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()
      )
  }

  p
}

tracks <- list(
  plot_track(
    gwas,
    "GWAS",
    show_x = FALSE,
    highlight_lead = FALSE
  ),
  plot_track(
    qtl_list[[1]],
    "Liver PSI1",
    show_x = FALSE,
    highlight_lead = TRUE
  ),
  plot_track(
    qtl_list[[2]],
    "Liver PSI2",
    show_x = TRUE,
    highlight_lead = FALSE
  )
)

p_tracks <- plot_grid(
  plotlist = tracks,
  ncol = 1,
  align = "v"
)

p_y <- ggdraw() +
  draw_label(
    expression(-log[10](P)),
    angle = 90,
    fontfamily = FONT_FAMILY,
    size = FS_AXIS_TITLE
  )

p_extfig7a <- plot_grid(
  p_y,
  p_tracks,
  ncol = 2,
  rel_widths = c(0.055, 1),
  align = "h"
)

save(
  p_extfig7a,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig7a.RData"
  )
)
