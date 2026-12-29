options(stringsAsFactors = FALSE)
options(scipen = 999)

library(ggplot2)
library(dplyr)
library(cowplot)
library(grid)

ROOT <- "."

GO_RESULT_FILE <- "data/lycgtexplot/gene_features/sqtl_gene/LYC06352/correlation_GO/sqtl_kidney_chr14.0.2_GO_results.txt"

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
LINE_AXIS <- 0.35

if (!file.exists(GO_RESULT_FILE)) {
  stop(
    "Input file not found: ",
    GO_RESULT_FILE
  )
}

go_df <- read.table(
  GO_RESULT_FILE,
  header = TRUE,
  sep = "\t",
  quote = "",
  comment.char = "",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_cols <- c(
  "Description",
  "GeneRatio",
  "p.adjust",
  "Count",
  "ONTOLOGY"
)

missing_cols <- setdiff(
  required_cols,
  colnames(go_df)
)

if (length(missing_cols) > 0) {
  stop(
    "GO result file is missing column(s): ",
    paste(
      missing_cols,
      collapse = ", "
    )
  )
}

ratio_to_numeric <- function(x) {
  vapply(
    strsplit(
      as.character(x),
      "/"
    ),
    function(z) {
      if (length(z) == 2) {
        as.numeric(z[1]) / as.numeric(z[2])
      } else {
        as.numeric(z[1])
      }
    },
    numeric(1)
  )
}

wrap_two_lines <- function(x, max_width = 28) {

  vapply(
    as.character(x),
    function(s) {

      if (is.na(s) || !nzchar(s)) {
        return(s)
      }

      if (nchar(s) <= max_width) {
        return(s)
      }

      words <- strsplit(s, "\\s+")[[1]]

      if (length(words) <= 1) {
        return(s)
      }

      candidates <- vapply(
        seq_len(length(words) - 1),
        function(i) {
          line1 <- paste(
            words[seq_len(i)],
            collapse = " "
          )

          abs(
            nchar(line1) -
              nchar(s) / 2
          )
        },
        numeric(1)
      )

      cut <- which.min(candidates)

      line1 <- paste(
        words[seq_len(cut)],
        collapse = " "
      )

      line2 <- paste(
        words[(cut + 1):length(words)],
        collapse = " "
      )

      paste0(
        line1,
        "\n",
        line2
      )
    },
    character(1)
  )
}

plot_df <- go_df %>%
  mutate(
    GeneRatio_numeric = ratio_to_numeric(
      GeneRatio
    )
  ) %>%
  filter(
    ONTOLOGY == "BP",
    is.finite(GeneRatio_numeric),
    is.finite(p.adjust)
  ) %>%
  arrange(
    p.adjust
  ) %>%
  slice_head(
    n = 10
  ) %>%
  mutate(
    Description = wrap_two_lines(
      Description,
      max_width = 28
    )
  ) %>%
  arrange(
    GeneRatio_numeric
  ) %>%
  mutate(
    Description = factor(
      Description,
      levels = unique(Description)
    )
  )

if (nrow(plot_df) == 0) {
  stop(
    "No BP terms available after filtering."
  )
}

p_fig4i <- ggplot(
  plot_df,
  aes(
    x = GeneRatio_numeric,
    y = Description
  )
) +

  geom_point(
    aes(
      size = Count,
      colour = p.adjust
    )
  ) +

  scale_colour_continuous(
    low = "#D73027",
    high = "#4575B4",
    trans = "reverse",
    name = "Adjusted P"
  ) +

  scale_size_continuous(
    range = c(0.8, 2.6),
    name = "Count"
  ) +

  labs(
    x = "Gene ratio (Kidney)",
    y = NULL,
    title = NULL
  ) +

  theme_bw(
    base_family = FONT_FAMILY,
    base_size = FS_AXIS_TEXT
  ) +

  theme(
    plot.title = element_blank(),

    axis.title.x = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TITLE,
      colour = "black"
    ),

    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "black"
    ),

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = FS_AXIS_TEXT,
      colour = "black",
      lineheight = 0.90
    ),

    axis.ticks = element_line(
      linewidth = LINE_AXIS
    ),

    panel.grid.major = element_line(
      linewidth = 0.20,
      colour = "grey90"
    ),

    panel.grid.minor = element_blank(),

    plot.margin = margin(
      2, 2, 2, 2,
      unit = "pt"
    )
  ) +

  guides(
    size = guide_legend(
      title = "Count",
      override.aes = list(
        size = 1.5
      ),
      order = 1
    ),

    colour = guide_colourbar(
      title = "Adjusted P",
      barheight = unit(14, "mm"),
      barwidth = unit(2.5, "mm"),
      order = 2
    )
  ) +

  theme(
      legend.ticks = element_line(colour = "white", linewidth = 0.3),
      legend.axis.line = element_line(colour = NA),
    legend.title = element_text(
      family = FONT_FAMILY,
      size = 4.8
    ),

    legend.text = element_text(
      family = FONT_FAMILY,
      size = 4.5
    ),

    legend.key.height = unit(
      3.0,
      "mm"
    ),

    legend.key.width = unit(
      3.5,
      "mm"
    ),

    legend.spacing.y = unit(
      0.5,
      "mm"
    ),

    legend.margin = margin(
      0, 0, 0, 0
    ),

    legend.box.spacing = unit(
      1.0,
      "mm"
    )
  )

save(
  p_fig4i,
  file = file.path(
    OBJECT_DIR,
    "Fig4i.RData"
  )
)
