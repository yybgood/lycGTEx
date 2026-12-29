options(scipen = 999)

library(ggplot2)
library(dplyr)
library(tidyr)
library(Rmpfr)
library(grid)
library(cowplot)
library(ragg)

ROOT <- "."

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
dir.create(OBJECT_DIR, recursive = TRUE, showWarnings = FALSE)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_LEGEND     <- 6
FS_ANNOT      <- 6
LINE_AXIS     <- 0.35

tissues_order <- c(
  "Spleen", "Muscle", "Liver", "Brain",
  "Intestine", "Kidney", "Gill", "Skin"
)

tissues_files <- c(
  "spleen", "muscle", "liver", "brain",
  "intestine", "kidney", "gill", "skin"
)

tissue_colors <- c(
  Spleen="#8D7451",
  Muscle="#7E227E",
  Liver="#374E5A",
  Brain="#45BA74",
  Intestine="#EA7E11",
  Kidney="#EF5142",
  Gill="#E2758C",
  Skin="#F29B80"
)

GROUP_COLORS <- c(
  "All"="#EE3110",
  "Unexpressed"="#E4E41A"
)

theme_ng <- function() {
  theme_classic(
    base_family = FONT_FAMILY,
    base_size = FS_AXIS_TEXT
  ) +
    theme(
      axis.title = element_text(
        family=FONT_FAMILY,
        size=FS_AXIS_TITLE,
        colour="black",
        face="plain"
      ),
      axis.text = element_text(
        family=FONT_FAMILY,
        size=FS_AXIS_TEXT,
        colour="black",
        face="plain"
      ),
      legend.title = element_text(
        family=FONT_FAMILY,
        size=FS_LEGEND,
        colour="black",
        face="plain"
      ),
      legend.text = element_text(
        family=FONT_FAMILY,
        size=FS_LEGEND,
        colour="black",
        face="plain"
      ),
      axis.line = element_line(
        linewidth=LINE_AXIS,
        colour="black"
      ),
      axis.ticks = element_line(
        linewidth=LINE_AXIS,
        colour="black"
      ),
      panel.grid = element_blank()
    )
}

DATA_DIR <- "data/figures/features/LYC_plot/gene/gene_exon"

read_and_process <- function(file) {
  data <- read.table(file, header = FALSE)
  values <- data[, 2]
  log2(values[values > 0])
}

combined_data <- data.frame()
signif_results <- data.frame()

for (i in seq_along(tissues_order)) {

  tissue_name <- tissues_order[i]
  tissue_file <- tissues_files[i]

  all_file <- file.path(
    DATA_DIR,
    paste0(tissue_file, "_express.txt")
  )

  unexpressed_file <- file.path(
    DATA_DIR,
    paste0(tissue_file, "_unexpress.txt")
  )

  if (!file.exists(all_file) | !file.exists(unexpressed_file)) {
    warning(paste("Missing files for", tissue_name))
    next
  }

  all_values <- read_and_process(all_file)
  unex_values <- read_and_process(unexpressed_file)

  tissue_data <- data.frame(
    Value = c(all_values, unex_values),
    Group = factor(
      rep(
        c("All", "Unexpressed"),
        times = c(length(all_values), length(unex_values))
      ),
      levels = c("All", "Unexpressed")
    ),
    Tissue = factor(
      tissue_name,
      levels = tissues_order
    )
  )

  combined_data <- rbind(
    combined_data,
    tissue_data
  )

  if (length(all_values) > 1 & length(unex_values) > 1) {

    n1 <- length(all_values)
    n2 <- length(unex_values)

    wilcox_result <- wilcox.test(
      all_values,
      unex_values,
      exact = FALSE,
      correct = FALSE
    )

    T_val <- as.numeric(
      wilcox_result$statistic
    )

    mu <- n1 * n2 / 2

    sigma <- sqrt(
      n1 * n2 *
        (n1 + n2 + 1) / 12
    )

    z <- (T_val - mu) / sigma

    z_mpfr <- mpfr(
      z,
      precBits = 200
    )

    p_mpfr <- 2 * pnorm(
      -abs(z_mpfr),
      lower.tail = TRUE
    )

    p_string <- paste0(
      "p=",
      formatMpfr(
        p_mpfr,
        digits = 2
      )
    )

    signif_results <- rbind(
      signif_results,
      data.frame(
        Tissue = tissue_name,
        p_value = asNumeric(p_mpfr),
        stat_value = z,
        stat_name = "Z (Wilcoxon Approx)",
        p_string = p_string,
        tissue_max = max(tissue_data$Value),
        stringsAsFactors = FALSE
      )
    )
  }
}

combined_data$FillGroup <- ifelse(
  combined_data$Group == "All",
  "All",
  "Unexpressed"
)

y_min <- floor(
  min(combined_data$Value, na.rm = TRUE)
)

y_max <- ceiling(
  max(combined_data$Value, na.rm = TRUE)
)

y_range <- y_max - y_min

dot_y_position <- y_min - y_range * 0.11
label_y_position <- dot_y_position - y_range * 0.13

decor_data <- data.frame(
  Tissue = tissues_order,
  x = seq_along(tissues_order),
  dot_y = dot_y_position,
  label_y = label_y_position,
  color = tissue_colors[tissues_order]
) %>%
  filter(
    Tissue %in% unique(combined_data$Tissue)
  )

signif_data <- signif_results %>%
  mutate(
    x = as.numeric(
      factor(
        Tissue,
        levels = tissues_order
      )
    ),
    y_label = tissue_max + y_range * 0.10,
    y_bracket = y_label - y_range * 0.05,
    y_end_bracket = tissue_max + y_range * 0.02,
    xmin = x - 0.3,
    xmax = x + 0.3
  )

p_extfig1d <- ggplot() +

  geom_boxplot(
    data = combined_data,
    aes(
      x = Tissue,
      y = Value,
      fill = FillGroup
    ),
    width = 0.70,
    outlier.shape = NA,
    linewidth = 0.30
  ) +

  geom_segment(
    data = signif_data,
    aes(
      x = xmin,
      xend = xmax,
      y = y_bracket * 0.82,
      yend = y_bracket * 0.82
    ),
    linewidth = 0.25,
    colour = "black"
  ) +

  geom_text(
    data = signif_data,
    aes(
      x = x,
      y = y_label * 0.96,
      label = p_string
    ),
    family = FONT_FAMILY,
    size = FS_ANNOT / ggplot2::.pt,
    angle = 90,
    vjust = 0.5,
    parse = FALSE
  ) +

  geom_point(
    data = decor_data,
    aes(
      x = x,
      y = dot_y * 0.95,
      colour = color
    ),
    size = 1.5,
    shape = 16
  ) +

  scale_fill_manual(
    values = GROUP_COLORS,
    name = NULL
  ) +

  scale_color_identity() +

  labs(
    x = NULL,
    y = expression(log[2]("Exon number"))
  ) +

  coord_cartesian(
    ylim = c(
      y_min,
      max(signif_data$y_label, na.rm = TRUE) +
        y_range * 0.05
    ),
    clip = "off"
  ) +

  theme_ng() +

  theme(
    axis.text.x = element_blank(),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.key.height = unit(2.5, "mm"),
    legend.key.width = unit(4, "mm"),
    legend.margin = margin(0,0,0,0),
    plot.margin = margin(2,3,7,3, unit="pt")
  )

save(
  p_extfig1d,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig1d.RData"
  )
)
