library(ggplot2)
library(dplyr)
library(cowplot)

ROOT <- "."
DATA_DIR <- file.path(ROOT, "data", "ext", "ef4.atac", "ATAC-seq_tss")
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

LINE_AXIS <- 0.35
LINE_DATA <- 0.45

tissue_order <- c(
  "Spleen",
  "Muscle",
  "Liver",
  "Brain",
  "Intestine",
  "Kidney",
  "Gill",
  "Skin"
)

tissue_colors <- c(
  Spleen    = "#8D7451",
  Muscle    = "#7E227E",
  Liver     = "#374E5A",
  Brain     = "#45BA74",
  Intestine = "#EA7E11",
  Kidney    = "#EF5142",
  Gill      = "#E2758C",
  Skin      = "#F29B80"
)

mark_info <- data.frame(
  old_panel = c("a", "b", "c", "d", "e"),
  mark = c(
    "ATAC-seq",
    "H3K4me3",
    "H3K9me2",
    "H3K9me3",
    "H3K27ac"
  ),
  suffix = c(
    "atac_seq.tss.txt",
    "h3k4me3.tss.txt",
    "h3k9me2.tss.txt",
    "h3k9me3.tss.txt",
    "h3k27ac.tss2.txt"
  ),
  stringsAsFactors = FALSE
)

mark_order <- mark_info$mark

TSS_DISTANCE_MAX_KB <- 80

infer_tissue <- function(file) {

  x <- tolower(basename(file))

  if (grepl("^brain\\.", x)) {
    return("Brain")
  }

  if (grepl("^intestine\\.", x)) {
    return("Intestine")
  }

  if (grepl("^kidney\\.", x)) {
    return("Kidney")
  }

  if (grepl("^liver\\.", x)) {
    return("Liver")
  }

  if (grepl("^muscle\\.", x)) {
    return("Muscle")
  }

  if (grepl("^spleen\\.|^splenic\\.", x)) {
    return("Spleen")
  }

  if (grepl("^gill\\.", x)) {
    return("Gill")
  }

  if (grepl("^skin\\.", x)) {
    return("Skin")
  }

  NA_character_
}

read_one_tss <- function(
    file,
    tissue
) {

  dat <- read.table(
    file,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  if (ncol(dat) < 6) {
    stop(
      "TSS input must contain at least 6 columns: ",
      basename(file)
    )
  }

  distances <- dat[, 6] / 1000
  bin_width <- 10

  breaks_seq <- seq(
    min(distances),
    max(distances),
    by = bin_width
  )

  if (max(distances) > max(breaks_seq)) {
    breaks_seq <- c(
      breaks_seq,
      max(distances)
    )
  }

  hist_data <- hist(
    distances,
    breaks = breaks_seq,
    plot = FALSE
  )

  data.frame(
    distance = hist_data$mids,
    count = hist_data$counts,
    freq = hist_data$counts / sum(hist_data$counts),
    tissue = tissue,
    stringsAsFactors = FALSE
  )
}

build_tss_panel <- function(
    suffix,
    element_label,
    show_legend = FALSE
) {

  input_files <- list.files(
    DATA_DIR,
    pattern = paste0(
      gsub("\\.", "\\\\.", suffix),
      "$"
    ),
    full.names = TRUE,
    ignore.case = TRUE
  )

  if (length(input_files) == 0) {
    stop(
      "No files found for suffix: ",
      suffix
    )
  }

  file_info <- data.frame(
    file = input_files,
    tissue = vapply(
      input_files,
      infer_tissue,
      character(1)
    ),
    stringsAsFactors = FALSE
  ) %>%
    filter(
      !is.na(tissue),
      tissue %in% tissue_order
    ) %>%
    mutate(
      tissue = factor(
        tissue,
        levels = tissue_order
      )
    ) %>%
    arrange(tissue)

  all_data <- bind_rows(
    lapply(
      seq_len(nrow(file_info)),
      function(i) {
        read_one_tss(
          file_info$file[i],
          as.character(
            file_info$tissue[i]
          )
        )
      }
    )
  )

  all_data$tissue <- factor(
    all_data$tissue,
    levels = tissue_order
  )

  p <- ggplot(
    all_data,
    aes(
      x = distance,
      y = freq,
      colour = tissue
    )
  ) +
    geom_line(
      linewidth = LINE_DATA
    ) +
    scale_colour_manual(
      values = tissue_colors,
      breaks = tissue_order,
      drop = TRUE,
      name = NULL,
      guide = guide_legend(
        override.aes = list(
          linewidth = 0.7
        )
      )
    ) +
    labs(
      x = "Distance to TSS (kb)",
      y = "Density",
      title = element_label
    ) +
    theme_classic(
      base_family = FONT_FAMILY,
      base_size = FS_AXIS_TEXT
    ) +
    theme(
      axis.title = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TITLE,
        colour = "black"
      ),
      axis.text = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TEXT,
        colour = "black"
      ),
      axis.line = element_line(
        linewidth = LINE_AXIS,
        colour = "black"
      ),
      axis.ticks = element_line(
        linewidth = LINE_AXIS,
        colour = "black"
      ),

      plot.title = element_text(family = FONT_FAMILY, size = FS_AXIS_TITLE, face = "plain", hjust = 0.5),

      legend.position = if (show_legend) {
        c(0.98, 0.98)
      } else {
        "none"
      },
      legend.justification = c(1, 1),
      legend.direction = "vertical",
      legend.title = element_blank(),
      legend.text = element_text(
        family = FONT_FAMILY,
        size = FS_LEGEND,
        colour = "black"
      ),
      legend.background = element_rect(
        fill = scales::alpha(
          "white",
          0.75
        ),
        colour = NA
      ),
      legend.key = element_blank(),
      legend.key.height = grid::unit(
        0.18,
        "cm"
      ),
      legend.key.width = grid::unit(
        0.18,
        "cm"
      ),
      legend.key.spacing.y = grid::unit(0, "mm"),
      legend.spacing.y = grid::unit(
        0,
        "cm"
      ),
      legend.spacing.x = grid::unit(
        0.03,
        "cm"
      ),
      legend.margin = margin(
        0, 0, 0, 0,
        unit = "pt"
      ),
      legend.box.margin = margin(
        0, 0, 0, 0,
        unit = "pt"
      ),
      panel.grid = element_blank(),
      plot.margin = margin(
        2, 2, 2, 2,
        unit = "pt"
      )
    )

  list(
    plot = p,
    data = all_data,
    file_info = file_info
  )
}

res_a <- build_tss_panel(
  suffix = mark_info$suffix[
    mark_info$old_panel == "a"
  ],
  element_label = mark_info$mark[
    mark_info$old_panel == "a"
  ],
  show_legend = FALSE
)

res_b <- build_tss_panel(
  suffix = mark_info$suffix[
    mark_info$old_panel == "b"
  ],
  element_label = mark_info$mark[
    mark_info$old_panel == "b"
  ],
  show_legend = FALSE
)

res_c <- build_tss_panel(
  suffix = mark_info$suffix[
    mark_info$old_panel == "c"
  ],
  element_label = mark_info$mark[
    mark_info$old_panel == "c"
  ],
  show_legend = FALSE
)

res_d <- build_tss_panel(
  suffix = mark_info$suffix[
    mark_info$old_panel == "d"
  ],
  element_label = mark_info$mark[
    mark_info$old_panel == "d"
  ],
  show_legend = TRUE
)

p_extfig4a <- res_a$plot
p_extfig4b <- res_b$plot
p_extfig4c <- res_c$plot
p_extfig4d <- res_d$plot

res_old_e <- build_tss_panel(
  suffix = mark_info$suffix[
    mark_info$old_panel == "e"
  ],
  element_label = mark_info$mark[
    mark_info$old_panel == "e"
  ],
  show_legend = FALSE
)

p_sup_extfig4_tss_h3k27ac <- res_old_e$plot

save(
  p_sup_extfig4_tss_h3k27ac,
  file = file.path(
    OBJECT_DIR,
    "Supplementary_ExtFig4_TSS_H3K27ac.RData"
  )
)

read_raw_tss_distance <- function(
    file,
    tissue,
    mark
) {

  dat <- read.table(
    file,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  if (ncol(dat) < 6) {
    stop(
      "TSS input must contain at least 6 columns: ",
      basename(file)
    )
  }

  data.frame(
    tissue = tissue,
    mark = mark,

    abs_distance_kb = abs(
      suppressWarnings(
        as.numeric(dat[, 6])
      )
    ) / 1000,

    stringsAsFactors = FALSE
  )
}

collect_all_distance_data <- function() {

  out <- list()
  idx <- 1

  for (m in seq_len(nrow(mark_info))) {

    suffix_now <- mark_info$suffix[m]
    mark_now <- mark_info$mark[m]

    input_files <- list.files(
      DATA_DIR,
      pattern = paste0(
        gsub(
          "\\.",
          "\\\\.",
          suffix_now
        ),
        "$"
      ),
      full.names = TRUE,
      ignore.case = TRUE
    )

    if (length(input_files) == 0) {
      next
    }

    for (file_now in input_files) {

      tissue_now <- infer_tissue(
        file_now
      )

      if (
        is.na(tissue_now) ||
        !tissue_now %in% tissue_order
      ) {
        next
      }

      out[[idx]] <- read_raw_tss_distance(
        file = file_now,
        tissue = tissue_now,
        mark = mark_now
      )

      idx <- idx + 1
    }
  }

  all_distance <- bind_rows(out) %>%
    filter(
      !is.na(abs_distance_kb),
      is.finite(abs_distance_kb)
    ) %>%
    mutate(
      tissue = factor(
        tissue,
        levels = tissue_order
      ),
      mark = factor(
        mark,
        levels = mark_order
      )
    )

  if (nrow(all_distance) == 0) {
    stop(
      "No valid raw TSS-distance observations were collected."
    )
  }

  all_distance
}

distance_data <- collect_all_distance_data() %>%
  filter(
    abs_distance_kb <= TSS_DISTANCE_MAX_KB
  )

cat(
  "Distance-to-TSS violin cutoff: <=",
  TSS_DISTANCE_MAX_KB,
  "kb\n"
)

MARK_COLORS <- c(
  "ATAC-seq" = "#4C78A8",
  "H3K4me3"  = "#59A14F",
  "H3K9me2"  = "#B07AA1",
  "H3K9me3"  = "#E15759",
  "H3K27ac"  = "#F28E2B"
)

build_distance_violin <- function(
    dat,
    show_x_title = TRUE
) {

  ggplot(
    dat,
    aes(
      x = mark,
      y = abs_distance_kb,
      fill = mark
    )
  ) +
    geom_violin(
      scale = "width",
      trim = TRUE,
      linewidth = 0.25,
      colour = "black"
    ) +
    geom_boxplot(
      width = 0.12,
      outlier.shape = NA,
      linewidth = 0.25,
      fill = "white"
    ) +
    scale_fill_manual(
      values = MARK_COLORS,
      breaks = mark_order,
      drop = FALSE
    ) +
    labs(
      x = if (show_x_title) {
        "Chromatin element"
      } else {
        NULL
      },
      y = "|Distance to TSS| (kb)"
    ) +
    theme_classic(
      base_family = FONT_FAMILY,
      base_size = FS_AXIS_TEXT
    ) +
    theme(
      axis.title = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TITLE,
        colour = "black"
      ),
      axis.text.y = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TEXT,
        colour = "black"
      ),
      axis.text.x = element_text(
        family = FONT_FAMILY,
        size = FS_AXIS_TEXT,
        colour = "black",
        angle = 35,
        hjust = 1,
        vjust = 1
      ),
      axis.line = element_line(
        linewidth = LINE_AXIS,
        colour = "black"
      ),
      axis.ticks = element_line(
        linewidth = LINE_AXIS,
        colour = "black"
      ),
      legend.position = "none",
      panel.grid = element_blank(),
      plot.margin = margin(
        2, 2, 2, 2,
        unit = "pt"
      )
    )
}

e_mark_order <- c("H3K4me3", setdiff(mark_order,c("H3K4me3","ATAC-seq")), "ATAC-seq")
e_distance_data <- distance_data
e_distance_data$mark <- factor(as.character(e_distance_data$mark),levels=e_mark_order)

p_extfig4e <- build_distance_violin(
  e_distance_data,
  show_x_title = FALSE
)

wilcox_log_p_e <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  nx <- as.double(length(x)); ny <- as.double(length(y)); n <- nx+ny
  if (nx < 2 || ny < 2) return(NA_real_)
  r <- rank(c(x,y), ties.method="average")
  u <- sum(r[seq_len(nx)]) - nx*(nx+1)/2
  ties <- as.numeric(table(c(x,y)))
  v <- nx*ny/12*((n+1)-sum(ties^3-ties)/(n*(n-1)))
  if (v <= 0) return(0)
  min(0, log(2)+stats::pnorm(-abs((u-nx*ny/2)/sqrt(v)), log.p=TRUE))
}
format_log_p_e <- function(lp) {
  if (!is.finite(lp)) return("P = NA")
  if (lp >= log(0.001)) return(sprintf("P = %.3f", exp(lp)))
  exponent <- floor(lp/log(10))
  mantissa <- round(exp(lp-exponent*log(10)), 2)
  if (mantissa >= 10) { mantissa <- mantissa/10; exponent <- exponent+1 }
  sprintf("P = %.2fe%+d", mantissa, as.integer(exponent))
}
e_marks <- levels(droplevels(e_distance_data$mark))
e_others <- setdiff(e_marks, "H3K4me3")
e_reference <- e_distance_data$abs_distance_kb[e_distance_data$mark == "H3K4me3"]
e_span <- max(1, diff(range(e_distance_data$abs_distance_kb)))
e_stats <- do.call(rbind, lapply(seq_along(e_others), function(i) {
  other <- e_others[i]
  lp <- wilcox_log_p_e(e_reference,
    e_distance_data$abs_distance_kb[e_distance_data$mark == other])
  pos <- match(c("H3K4me3", other), levels(e_distance_data$mark))
  data.frame(mark=other, log_p=lp, label=format_log_p_e(lp),
    xmin=min(pos), xmax=max(pos),
    y=max(e_distance_data$abs_distance_kb)+i*0.14*e_span)
}))
p_extfig4e <- p_extfig4e +
  geom_segment(data=e_stats, aes(x=xmin,xend=xmax,y=y,yend=y),
               inherit.aes=FALSE, linewidth=0.25) +
  geom_segment(data=e_stats, aes(x=xmin,xend=xmin,y=y,yend=y-0.025*e_span),
               inherit.aes=FALSE, linewidth=0.25) +
  geom_segment(data=e_stats, aes(x=xmax,xend=xmax,y=y,yend=y-0.025*e_span),
               inherit.aes=FALSE, linewidth=0.25) +
  geom_text(data=e_stats, aes(x=(xmin+xmax)/2,y=y+0.035*e_span,label=label),
            inherit.aes=FALSE, family=FONT_FAMILY, size=5/ggplot2::.pt,vjust=0) +
  scale_y_continuous(expand=expansion(mult=c(0.02,0.10)))

make_tissue_violin <- function(
    tissue_name
) {

  dat_tissue <- distance_data %>%
    filter(
      tissue == tissue_name
    )

  if (nrow(dat_tissue) == 0) {
    warning(
      "No TSS-distance data found for tissue: ",
      tissue_name
    )

    return(NULL)
  }

  build_distance_violin(
    dat_tissue
  )
}

p_sup_extfig4e_spleen <- make_tissue_violin(
  "Spleen"
)

p_sup_extfig4e_muscle <- make_tissue_violin(
  "Muscle"
)

p_sup_extfig4e_liver <- make_tissue_violin(
  "Liver"
)

p_sup_extfig4e_brain <- make_tissue_violin(
  "Brain"
)

p_sup_extfig4e_intestine <- make_tissue_violin(
  "Intestine"
)

p_sup_extfig4e_kidney <- make_tissue_violin(
  "Kidney"
)

p_sup_extfig4e_gill <- make_tissue_violin(
  "Gill"
)

p_sup_extfig4e_skin <- make_tissue_violin(
  "Skin"
)

save(
  p_sup_extfig4e_spleen,
  p_sup_extfig4e_muscle,
  p_sup_extfig4e_liver,
  p_sup_extfig4e_brain,
  p_sup_extfig4e_intestine,
  p_sup_extfig4e_kidney,
  p_sup_extfig4e_gill,
  p_sup_extfig4e_skin,
  file = file.path(
    OBJECT_DIR,
    "Supplementary_ExtFig4e_TSSdistance_8tissues.RData"
  )
)

save(
  p_extfig4a,
  p_extfig4b,
  p_extfig4c,
  p_extfig4d,
  p_extfig4e,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig4abcde.RData"
  )
)
