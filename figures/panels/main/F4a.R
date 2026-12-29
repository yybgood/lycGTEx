library(data.table)
library(ggplot2)
library(grid)

options(stringsAsFactors = FALSE)

ROOT <- "."

DATA_DIR <- file.path(ROOT, "data", "lycgtexplot", "17.jacknifeandqtlenrich")

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")

dir.create(
  OBJECT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

FONT_FAMILY <- "Arial"

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_LEGEND     <- 6

LINE_AXIS <- 0.35
LINE_DATA <- 0.45

type_map <- c(
  "3utr" = "Cis-3'aQTL",
  "leafcutterSqtl" = "Cis-sQTL",
  "PCGsAndLncRNAalleqtl" = "Cis-eQTL"
)

qtlenrich <- fread(
  file.path(
    DATA_DIR,
    "28.qtlenrich_combine",
    "qtlenrich",
    "global_model_summary.se2.csv"
  ),
  data.table = FALSE
)

qtlenrich <- subset(qtlenrich, Tissue == "All", select = c(QTL_type, mean_OR, Lower_CI, Upper_CI))
stopifnot(nrow(qtlenrich) == 3, setequal(qtlenrich$QTL_type, names(type_map)))

qtlenrich$method <- "QTLenrich"

jacknife <- fread(
  file.path(
    DATA_DIR,
    "22.jacknife",
    "re_everypho",
    "jacknifeasigall",
    "global_model_summary.se2.csv"
  ),
  data.table = FALSE
)

jacknife <- subset(jacknife, Tissue == "All", select = c(QTL_type, mean_OR, Lower_CI, Upper_CI))
stopifnot(nrow(jacknife) == 3, setequal(jacknife$QTL_type, names(type_map)))

jacknife$method <- "Jackknife"

final <- rbind(
  jacknife,
  qtlenrich
)

final$QTL_type <- type_map[
  as.character(final$QTL_type)
]

final$QTL_type <- factor(
  final$QTL_type,
  levels = c(
    "Cis-eQTL",
    "Cis-sQTL",
    "Cis-3'aQTL"
  )
)

cols_method <- c(
  "QTLenrich" = "#4C97C2",
  "Jackknife" = "#E64B35"
)

bg <- data.frame(
  xmin = c(0.5, 2.5),
  xmax = c(1.5, 3.5),
  ymin = -Inf,
  ymax = Inf
)

dodge_val <- position_dodge(
  width = 0.5
)

p_fig4a <- ggplot(
  final,
  aes(
    x = QTL_type,
    y = log2(mean_OR),
    ymin = log2(Lower_CI),
    ymax = log2(Upper_CI),
    colour = method
  )
) +

  geom_rect(
    data = bg,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax
    ),
    inherit.aes = FALSE,
    fill = "grey95",
    colour = NA
  ) +

  geom_linerange(
    position = dodge_val,
    linewidth = LINE_DATA,
    alpha = 0.9
  ) +

  geom_point(
    position = dodge_val,
    size = 1.6,
    alpha = 0.9
  ) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey40",
    linewidth = 0.35
  ) +

  scale_colour_manual(
    values = cols_method
  ) +

  labs(
    x = NULL,
    y = expression(log[2]("Odds ratio"))
  ) +

  theme_classic(
    base_family = FONT_FAMILY,
    base_size = FS_AXIS_TEXT
  ) +

  theme(
    axis.title.y = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TITLE,
      colour = "black",
      face = "plain"
    ),

    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "black",
      face = "plain"
    ),

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "black",
      face = "plain"
    ),

    axis.line = element_line(
      colour = "black",
      linewidth = LINE_AXIS
    ),

    axis.ticks = element_line(
      colour = "black",
      linewidth = LINE_AXIS
    ),

    legend.position = "top",
    legend.title = element_blank(),

    legend.text = element_text(
      family = FONT_FAMILY,
      size = FS_LEGEND,
      colour = "black"
    ),

    legend.key.width = unit(
      7,
      "pt"
    ),

    legend.key.height = unit(
      5,
      "pt"
    ),

    legend.spacing.x = unit(
      2,
      "pt"
    ),

    legend.margin = margin(
      0,
      0,
      0,
      0,
      unit = "pt"
    ),

    panel.grid = element_blank(),

    plot.margin = margin(
      2,
      2,
      2,
      2,
      unit = "pt"
    )
  )

save(
  p_fig4a,
  file = file.path(
    OBJECT_DIR,
    "Fig4a.RData"
  )
)
