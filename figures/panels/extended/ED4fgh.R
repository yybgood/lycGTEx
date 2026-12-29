library(ComplexUpset)
library(ggplot2)
library(cowplot)
library(scales)
library(dplyr)
library(tidyr)

ROOT <- "."

DATA_DIR <- file.path(ROOT, "data", "ext", "ef4.atac", "ATAC-seq_upset")

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")

dir.create(
  OBJECT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")

FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 5.3
FS_TISSUE     <- 5.8
FS_COUNT      <- 1.45
FS_STRIP      <- 6

LINE_AXIS <- 0.30

tissues <- c(
  "Brain",
  "Intestine",
  "Kidney",
  "Liver",
  "Muscle",
  "Skin",
  "Spleen"
)

tissue_colors <- c(
  Brain     = "#45BA74",
  Intestine = "#EA7E11",
  Kidney    = "#EF5142",
  Liver     = "#374E5A",
  Muscle    = "#7E227E",
  Skin      = "#F29B80",
  Spleen    = "#8D7451"
)

element_info <- data.frame(
  element = c(
    "Active enhancer",
    "Active promoter",
    "Heterochromatin",
    "Weak promoter"
  ),
  file = c(
    file.path(
      DATA_DIR,
      "active_enhancer_overlap_matrix.txt"
    ),
    file.path(
      DATA_DIR,
      "active_promoter_overlap_matrix.txt"
    ),
    file.path(
      DATA_DIR,
      "heterochromatin_overlap_matrix.txt"
    ),
    file.path(
      DATA_DIR,
      "weak_promoter_overlap_matrix.txt"
    )
  ),
  stringsAsFactors = FALSE
)

F_FILE <- element_info$file[
  element_info$element == "Active enhancer"
]

G_FILE <- element_info$file[
  element_info$element == "Active promoter"
]

H_FILE <- element_info$file[
  element_info$element == "Heterochromatin"
]

I_FILE <- element_info$file[
  element_info$element == "Weak promoter"
]

build_upset <- function(
    file,
    element_label
) {

  dat <- read.table(
    file,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  if (ncol(dat) < 10) {
    stop(
      "UpSet input must contain at least 10 columns: ",
      basename(file)
    )
  }

  colnames(dat)[4:10] <- tissues

  p <- upset(
    dat,
    tissues,

    n_intersections = 40,
    sort_sets = FALSE,
    sort_intersections = "descending",

    name = NULL,

    width_ratio = 0.16,
    height_ratio = 1.20,

    matrix = intersection_matrix(
      geom = geom_point(
        size = 1.25,
        stroke = 0
      ),
      segment = geom_segment(
        linewidth = 0.16
      )
    ),

    base_annotations = list(
      "Intersection size" =
        intersection_size(
          fill = "#2a83a2",
          text = list(
            size = FS_COUNT,
            family = FONT_FAMILY,
            colour = "black",
            vjust = -0.15,
            check_overlap = TRUE
          )
        ) +
        scale_y_continuous(
          breaks = scales::breaks_pretty(
            n = 4
          ),
          expand = expansion(
            mult = c(0, 0.08)
          )
        ) +
        theme(
          text = element_text(
            family = FONT_FAMILY,
            size = FS_AXIS_TEXT,
            face = "plain"
          ),
          axis.text = element_text(
            family = FONT_FAMILY,
            size = FS_AXIS_TEXT,
            colour = "black",
            face = "plain"
          ),
          axis.title = element_text(
            family = FONT_FAMILY,
            size = FS_AXIS_TITLE,
            colour = "black",
            face = "plain"
          ),
          panel.grid = element_blank(),
          panel.background = element_blank(),
          axis.line = element_line(
            colour = "black",
            linewidth = LINE_AXIS
          ),
          axis.ticks = element_line(
            colour = "black",
            linewidth = LINE_AXIS
          )
        )
    ),

    set_sizes =
      upset_set_size(
        geom = geom_bar(
          fill = "#4b4b4b",
          linewidth = 0,
          width = 0.72
        )
      ) +
      scale_y_continuous(
        breaks = scales::breaks_pretty(
          n = 3
        ),
        labels = scales::label_number(
          accuracy = 1,
          big.mark = ","
        ),
        expand = expansion(
          mult = c(0, 0.03)
        )
      ) +
      theme(
        text = element_text(
          family = FONT_FAMILY,
          size = FS_AXIS_TEXT,
          face = "plain"
        ),
        axis.text = element_text(
          family = FONT_FAMILY,
          size = FS_AXIS_TEXT,
          colour = "black",
          face = "plain"
        ),
        axis.title = element_blank(),
        plot.margin = margin(
          0, 0, 0, 0,
          unit = "pt"
        ),
        panel.grid = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(
          colour = "black",
          linewidth = LINE_AXIS
        ),
        axis.ticks = element_line(
          colour = "black",
          linewidth = LINE_AXIS
        )
      ),

    themes = upset_modify_themes(
      list(
        intersections_matrix = theme(
          axis.text.y = element_text(
            family = FONT_FAMILY,
            size = FS_TISSUE,
            colour = "black",
            face = "plain",
            lineheight = 0.95
          ),
          axis.title.x = element_text(
            family = FONT_FAMILY,
            size = FS_AXIS_TITLE,
            colour = "black",
            face = "plain",
            margin = margin(
              t = -8,
              r = 0,
              b = 0,
              l = 0,
              unit = "pt"
            )
          ),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          plot.margin = margin(
            0, 0, -6, 0,
            unit = "pt"
          ),
          panel.grid = element_blank(),
          panel.background = element_blank()
        )
      )
    )
  )

  ggdraw(p) + draw_label(element_label, x = 0.02, y = 0.92,
    hjust = 0, vjust = 1, fontfamily = FONT_FAMILY, size = FS_AXIS_TITLE)
}

p_extfig4f <- build_upset(
  F_FILE,
  "Active enhancer"
)

p_extfig4g <- build_upset(
  G_FILE,
  "Active promoter"
)

p_sup_extfig4_heterochromatin <- build_upset(
  H_FILE,
  "Heterochromatin"
)

p_sup_extfig4_weak_promoter <- build_upset(
  I_FILE,
  "Weak promoter"
)

save(
  p_sup_extfig4_heterochromatin,
  p_sup_extfig4_weak_promoter,
  file = file.path(
    OBJECT_DIR,
    "Supplementary_ExtFig4_UpSet_Heterochromatin_WeakPromoter.RData"
  )
)

read_overlap_for_sharing <- function(
    file,
    element_label
) {

  dat <- read.table(
    file,
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  if (ncol(dat) < 10) {
    stop(
      "Overlap input must contain at least 10 columns: ",
      basename(file)
    )
  }

  colnames(dat)[4:10] <- tissues

  membership <- dat[, tissues, drop = FALSE]

  membership[] <- lapply(
    membership,
    function(x) {

      if (is.logical(x)) {
        return(as.integer(x))
      }

      x_chr <- tolower(
        trimws(
          as.character(x)
        )
      )

      out <- ifelse(
        x_chr %in% c(
          "1",
          "true",
          "t",
          "yes"
        ),
        1L,
        0L
      )

      as.integer(out)
    }
  )

  n_shared <- rowSums(
    membership,
    na.rm = TRUE
  )

  bind_rows(
    lapply(
      tissues,
      function(tissue_now) {

        present_now <- membership[[tissue_now]] == 1

        denominator <- sum(
          present_now,
          na.rm = TRUE
        )

        numerator <- sum(
          present_now &
            n_shared > 4,
          na.rm = TRUE
        )

        pct <- if (
          denominator > 0
        ) {
          100 * numerator / denominator
        } else {
          NA_real_
        }

        data.frame(
          element = element_label,
          tissue = tissue_now,
          numerator = numerator,
          denominator = denominator,
          percentage = pct,
          stringsAsFactors = FALSE
        )
      }
    )
  )
}

sharing_data <- bind_rows(
  lapply(
    seq_len(
      nrow(element_info)
    ),
    function(i) {
      read_overlap_for_sharing(
        file = element_info$file[i],
        element_label = element_info$element[i]
      )
    }
  )
) %>%
  mutate(
    element = factor(
      element,
      levels = element_info$element
    ),
    tissue = factor(
      tissue,
      levels = tissues
    )
  )

p_extfig4h <- ggplot(
  sharing_data,
  aes(
    x = tissue,
    y = percentage,
    fill = tissue
  )
) +
  geom_col(aes(y = 100), fill = "grey85", width = 0.72, linewidth = 0) +
  geom_col(
    width = 0.72,
    linewidth = 0
  ) +
  facet_wrap(
    ~ element,
    ncol = 2
  ) +
  scale_fill_manual(
    values = tissue_colors,
    breaks = tissues,
    drop = FALSE
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    labels = function(x) {
      paste0(
        scales::number(
          x,
          accuracy = 1
        ),
        "%"
      )
    },
    expand = expansion(
      mult = c(0, 0.06)
    )
  ) +
  labs(
    x = NULL,
    y = "Proportion of regions shared in > 4 tissues"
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
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    axis.line = element_line(
      colour = "black",
      linewidth = LINE_AXIS
    ),
    axis.ticks = element_line(
      colour = "black",
      linewidth = LINE_AXIS
    ),
    strip.background = element_rect(fill = "grey95", colour = "grey40", linewidth = 0.3),
    panel.border = element_rect(fill = NA, colour = "grey40", linewidth = 0.3),
    panel.spacing = grid::unit(3, "mm"),
    strip.text = element_text(
      family = FONT_FAMILY,
      size = FS_STRIP,
      colour = "black",
      face = "plain"
    ),
    legend.position = "none",
    panel.grid = element_blank(),
    plot.margin = margin(
      2, 2, 2, 2,
      unit = "pt"
    )
  )

save(
  p_extfig4f,
  p_extfig4g,
  p_extfig4h,
  sharing_data,
  file = file.path(
    OBJECT_DIR,
    "ExtendedDataFig4fgh.RData"
  )
)
