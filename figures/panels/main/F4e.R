LOCUS_POINT_SIZE <- 0.85
LOCUS_POINT_ALPHA <- 0.55

ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig4_common.R"))

E_BASE_DIR <- "data/figures/loci/WSD"
E_COLOC_FILE <- "data/figures/loci/LYC06352.WSD.cissqtl.coloc0.5.txt"
E_TARGET_EVENT <- "LYC06352_chr14:5898089:5903997:clu_46463_-"
e_coloc <- read.delim(E_COLOC_FILE, header=FALSE, stringsAsFactors=FALSE,
                     quote="", comment.char="", check.names=FALSE)
if (ncol(e_coloc) < 9L) stop("Unexpected colocalization table format: ", E_COLOC_FILE)
e_pp_col <- ncol(e_coloc) - 5L # Sixth column from the end: PP.H4.
e_selected <- data.frame(event=e_coloc[[2]],
                         pp_h4=as.numeric(e_coloc[[e_pp_col]]),
                         tissue=as.character(e_coloc[[e_pp_col + 1L]]))
e_selected <- e_selected[e_selected$event == E_TARGET_EVENT &
                         is.finite(e_selected$pp_h4), , drop=FALSE]
e_selected <- e_selected[order(-e_selected$pp_h4), , drop=FALSE]
e_selected <- e_selected[!duplicated(e_selected$tissue), , drop=FALSE]
e_tissue_names <- c(liver="Liver", muscle="Muscle", brain="Brain", splenic="Spleen",
                    intestine="Intestine", kidney="Kidney", gill="Gill", skin="Skin")
if (!nrow(e_selected)) stop("No colocalization records for: ", E_TARGET_EVENT)
if (any(!e_selected$tissue %in% names(e_tissue_names))) stop("Unknown tissue in colocalization results")
e_selected <- e_selected[order(match(e_selected$tissue, names(e_tissue_names))), , drop=FALSE]
E_GWAS_FILE <- file.path(E_BASE_DIR, paste0("liver_", gsub(":", "_", E_TARGET_EVENT), ".gwas_r2plot.txt"))
E_QTL_FILES <- as.list(setNames(
  file.path(E_BASE_DIR, paste0(e_selected$tissue, "_", gsub(":", "_", e_selected$event), ".eqtl_r2plot.txt")),
  unname(e_tissue_names[e_selected$tissue])))
e_missing <- c(E_GWAS_FILE, unlist(E_QTL_FILES))
e_missing <- e_missing[!file.exists(e_missing)]
if (length(e_missing)) stop("Missing Fig4e inputs: ", paste(e_missing, collapse="; "))
E_GENE_NAME <- "Cirl"

e_ld_cols <- c(
  "0.2" = "blue4",
  "0.4" = "skyblue",
  "0.6" = "darkgreen",
  "0.8" = "orange",
  "1" = "red"
)

add_ld_color_e <- function(df) {
  df$col <- NA
  df$col[df$r2 <= 0.2] <- "0.2"
  df$col[df$r2 > 0.2 & df$r2 <= 0.4] <- "0.4"
  df$col[df$r2 > 0.4 & df$r2 <= 0.6] <- "0.6"
  df$col[df$r2 > 0.6 & df$r2 <= 0.8] <- "0.8"
  df$col[df$r2 > 0.8] <- "1"
  df
}

e_gwas <- read.table(
  E_GWAS_FILE,
  header = FALSE
)

colnames(e_gwas) <- c(
  "chr", "BP", "logp", "r2"
)

e_gwas <- add_ld_color_e(e_gwas)

e_qtl_list <- list()

for (nm in names(E_QTL_FILES)) {
  tmp <- read.table(
    E_QTL_FILES[[nm]],
    header = FALSE
  )

  colnames(tmp) <- c(
    "chr", "BP", "logp", "r2"
  )

  e_qtl_list[[nm]] <- add_ld_color_e(tmp)
}

e_all_BP <- c(
  e_gwas$BP,
  unlist(
    lapply(
      e_qtl_list,
      function(x) x$BP
    )
  )
)

e_xmin <- min(e_all_BP, na.rm=TRUE)
e_xmax <- max(e_all_BP, na.rm=TRUE)
e_xlim_mb <- c(
  e_xmin / 1e6,
  e_xmax / 1e6
)

E_LEAD_CHR <- "chr14"
E_LEAD_BP <- 5757852
e_lead_snp <- e_gwas[
  e_gwas$chr == E_LEAD_CHR & e_gwas$BP == E_LEAD_BP,
  , drop = FALSE
]
if (nrow(e_lead_snp) != 1L) stop("Expected one GWAS row for lead chr14_5757852")
e_lead_pos <- e_lead_snp$BP

plot_manhattan_track_e <- function(
  df,
  show_xaxis = FALSE,
  track_name = NULL,
  is_lead = FALSE
) {

  p <- ggplot(
    df,
    aes(
      x = BP / 1e6,
      y = logp,
      fill = factor(col)
    )
  ) +
    geom_point(
      shape = 21,
      size = LOCUS_POINT_SIZE,
      colour = "transparent", # Valid colour; NA can remove the entire point.
      alpha = LOCUS_POINT_ALPHA,
      stroke = 0
    ) +
    scale_fill_manual(
      values = e_ld_cols,
      drop = FALSE
    ) +
    scale_x_continuous(
      limits = e_xlim_mb,
      expand = c(0.01, 0),
      breaks = pretty(e_xlim_mb, n = 3)
    ) +
    labs(
      x = NULL,
      y = NULL
    ) +
    theme_classic(
      base_family = FONT_FAMILY,
      base_size = FS_AXIS_TEXT
    ) +
    theme(
      legend.position = "none",
      axis.title = element_blank(),
      axis.text.y = element_text(
        family = FONT_FAMILY,
        size = 5,
        colour = "black"
      ),
      axis.ticks.y = element_line(
        linewidth = LINE_AXIS
      ),
      axis.ticks.length = unit(0.7, "mm"),
      panel.border = element_rect(
        fill = NA,
        colour = "black",
        linewidth = LINE_AXIS
      ),
      axis.line = element_blank(),
      plot.margin = margin(
        0, 0, 0, 0,
        unit = "pt"
      )
    ) +
    geom_vline(
      xintercept = e_lead_pos / 1e6,
      linetype = "dashed",
      linewidth = 0.35
    ) +
    annotate(
      "text",
      x = e_xlim_mb[1] +
        (e_xlim_mb[2] - e_xlim_mb[1]) * 0.025,
      y = Inf,
      label = track_name,
      hjust = 0,
      vjust = 1.25,
      family = FONT_FAMILY,
      size = 5.5 / ggplot2::.pt
    )

  if (is_lead) {

    e_lead_df <- df[
      df$BP == e_lead_pos,
      ,
      drop = FALSE
    ]

    if (nrow(e_lead_df) > 0) {
      p <- p +
        geom_point(
          data = e_lead_df,
          shape = 23,
          size = 2.0,
          fill = "purple",
          colour = "black",
          stroke = 0.2
        ) +
        annotate(
          "text",
          x = e_lead_pos / 1e6 +
            0.012 * diff(e_xlim_mb),
          y = max(df$logp, na.rm = TRUE) * 0.96,
          label = paste0(
            e_lead_snp$chr,
            "_",
            e_lead_snp$BP
          ),
          hjust = 0,
          vjust = 1,
          family = FONT_FAMILY,
          size = 5 / ggplot2::.pt
        )
    }
  }

  if (show_xaxis) {
    p <- p +
      labs(
        x = "Chr14 position (Mb)"
      ) +
      theme(
        axis.text.x = element_text(
          family = FONT_FAMILY,
          size = FS_AXIS_TEXT,
          colour = "black"
        ),
        axis.ticks.x = element_line(
          linewidth = LINE_AXIS
        ),
        axis.title.x = element_text(
          family = FONT_FAMILY,
          size = FS_AXIS_TITLE,
          colour = "black",
          margin = margin(t = 2)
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

e_manhattan_list <- list()

e_manhattan_list[["GWAS"]] <-
  plot_manhattan_track_e(
    e_gwas,
    show_xaxis = FALSE,
    track_name = "White spot disease",
    is_lead = TRUE
  )

for (nm in names(e_qtl_list)) {

  e_manhattan_list[[nm]] <-
    plot_manhattan_track_e(
      e_qtl_list[[nm]],
      show_xaxis = FALSE,
      track_name = nm,
      is_lead = FALSE
    )
}

last_qtl_name_e <- names(e_qtl_list)[length(e_qtl_list)]

e_manhattan_list[[length(e_manhattan_list)]] <-
  plot_manhattan_track_e(
    e_qtl_list[[last_qtl_name_e]],
    show_xaxis = TRUE,
    track_name = last_qtl_name_e,
    is_lead = FALSE
  )

e_track_panel <- patchwork::wrap_plots(
  e_manhattan_list, ncol=1, heights=rep(1, length(e_manhattan_list))
) # Equal panel heights; the bottom axis receives additional space.
e_track_panel <- patchwork::patchworkGrob(e_track_panel)
e_panel_rows <- e_track_panel$layout$t[
  grepl("^panel-[0-9]+$", e_track_panel$layout$name)]
if (!length(e_panel_rows)) stop("Cannot locate Fig4e track panels.")
e_top_row <- min(e_panel_rows)
if (e_top_row > 1L)
  e_track_panel$heights[seq_len(e_top_row-1L)] <- grid::unit(0,"pt")

e_y_axis <- ggdraw() +
  draw_label(
    expression(-log[10](P)),
    angle = 90,
    fontfamily = FONT_FAMILY,
    size = FS_AXIS_TITLE
  )

p_e <- plot_grid(
  e_y_axis,
  e_track_panel,
  ncol = 2,
  rel_widths = c(0.075, 1),
  align = "none"
)

p_fig4e <- p_e
attr(p_fig4e, "zoom_bp") <- c(e_xmin, e_xmax)
e_first_panel <- e_track_panel$layout[
  e_track_panel$layout$name == "panel-1", , drop=FALSE]
attr(p_fig4e,"zoom_gutters") <- list(
  left=sum(e_track_panel$widths[seq_len(e_first_panel$l-1L)]),
  right=sum(e_track_panel$widths[seq.int(e_first_panel$r+1L,length(e_track_panel$widths))]),
  ylabel_fraction=0.075/1.075)

save(
  p_fig4e,
  file = file.path(OBJECT_DIR, "Fig4e.RData")
)
