library(data.table)
library(ggplot2)
library(ggmanh)
library(ragg)

options(stringsAsFactors = FALSE)
options(scipen = 999)

ROOT <- "."

GWAS_FILE <- file.path(ROOT, "data", "gwas", "8.27", "VWND", "case.covsex.assoc.txt")

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")

dir.create(
  OBJECT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

OUT_PNG <- file.path(
  OBJECT_DIR,
  "ExtFig10a_GWASManhattan.png"
)

GWAS_THRESHOLD <- 5e-8

TARGET_SNP <- "chr5_30871347"

TARGET_COL <- "#C44945"

CHR_COLS_BASE <- c("#91B9C7", "#E6C39E")

POINT_SIZE <- 0.45
LABEL_SIZE <- 2.0

gwas <- data.table::fread(GWAS_FILE, select=c("chr", "rs", "ps", "p_wald"),
  colClasses=list(character=c("chr", "rs"), numeric=c("ps", "p_wald")))
gwas[, chr_plot := suppressWarnings(as.integer(sub("^chr", "", chr, ignore.case=TRUE)))]
gwas[, chr := NULL]
valid_rows <- which(!is.na(gwas$chr_plot) & gwas$chr_plot >= 1L &
  gwas$chr_plot <= 24L & is.finite(gwas$ps) & is.finite(gwas$p_wald) &
  gwas$p_wald > 0 & gwas$p_wald <= 1)
if (length(valid_rows) != nrow(gwas)) gwas <- gwas[valid_rows]
rm(valid_rows)
if (!nrow(gwas)) stop("No valid GWAS records.")
data.table::setorderv(gwas, c("chr_plot", "ps"))
target_rows <- which(gwas$rs == TARGET_SNP)
TARGET_LOGP <- if (length(target_rows)) -log10(min(gwas$p_wald[target_rows])) else NA_real_

MAX_LOGP <- -log10(min(gwas$p_wald))

LABEL_NUDGE_Y <- max(1.0, MAX_LOGP * 0.12)
Y_MAX <- max(MAX_LOGP, if (is.finite(TARGET_LOGP)) TARGET_LOGP + LABEL_NUDGE_Y else MAX_LOGP) + 0.5

present_chr <- sort(
  unique(gwas$chr_plot)
)

chr_order <- as.character(
  present_chr
)

CHR_COLS <- setNames(
  rep(
    CHR_COLS_BASE,
    length.out = length(chr_order)
  ),
  chr_order
)

CHR_COLS["5"] <- TARGET_COL

gwas[, SNP_label := NA_character_]
gwas[, SNP_display_label := NA_character_] # Hide lead annotation only.
data.table::set(gwas, i=target_rows, j="SNP_label", value=TARGET_SNP)

gwas[, plot_group := as.character(chr_plot)]
data.table::set(gwas, i=target_rows, j="plot_group", value="Target")
gwas[, rs := NULL]
rm(target_rows)
data.table::setDF(gwas)
invisible(gc())

PLOT_COLS <- c(
  CHR_COLS,
  Target = TARGET_COL
)

p_extfig10a <- ggmanh::manhattan_plot(
  x = gwas,

  pval.colname = "p_wald",
  chr.colname = "chr_plot",
  pos.colname = "ps",

  label.colname = "SNP_display_label",

  chr.order = chr_order,

  highlight.colname = "plot_group",
  highlight.col = PLOT_COLS,
  color.by.highlight = TRUE,

  signif = GWAS_THRESHOLD,
  signif.col = "#D73027",

  preserve.position = TRUE,
  thin = FALSE,
  rescale = FALSE,

  point.size = POINT_SIZE,
  label.font.size = LABEL_SIZE,
  max.overlaps = Inf,

  nudge_y = LABEL_NUDGE_Y,
  force = 0, force_pull = 0, seed = 42,
  nudge_x = 0.8,

  x.label = NULL,
  y.label = expression(
    -log[10](P)
  ),

  plot.title = NULL,
  plot.subtitle = NULL
)

rm(gwas)
invisible(gc())

FONT_FAMILY <- "Arial"

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6

LINE_AXIS <- 0.35

p_extfig10a <- p_extfig10a +
  theme_classic(
    base_family = FONT_FAMILY,
    base_size = FS_AXIS_TEXT
  ) +
  theme(
    axis.title = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TITLE,
      colour = "black",
      face = "plain"
    ),

    axis.text = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "black",
      face = "plain"
    ),

    axis.line = element_line(
      linewidth = LINE_AXIS,
      colour = "black"
    ),

    axis.ticks = element_line(
      linewidth = LINE_AXIS,
      colour = "black"
    ),

    panel.grid = element_blank(),

    legend.position = "none",

    plot.margin = margin(
      2,
      2,
      2,
      2,
      unit = "pt"
    )
  ) +

  coord_cartesian(
    ylim = c(
      0,
      Y_MAX
    ),
    clip = "on"
  )

save(
  p_extfig10a,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig10a.RData"
  )
)
