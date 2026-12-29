library(ggplot2)
library(dplyr)
library(cowplot)

ROOT <- "."

GO_RESULT_FILE <- "data/lycgtexplot/gene_features/3aqtl_gene/LYC21321/correlation_GO/3aqtl_liver_chr5.0.2_GO_results.txt"

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
dir.create(OBJECT_DIR,recursive=TRUE,showWarnings=FALSE)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")
FS_AXIS_TITLE <- 7
FS_AXIS_TEXT <- 6
FS_LEGEND <- 4
LINE_AXIS <- 0.35

if (!file.exists(GO_RESULT_FILE)) {
  stop("Input file not found: ", GO_RESULT_FILE)
}

go_df <- read.table(
  GO_RESULT_FILE,
  header=TRUE,
  sep="\t",
  quote="",
  comment.char="",
  check.names=FALSE,
  stringsAsFactors=FALSE
)

required <- c(
  "Description","GeneRatio","p.adjust","Count","ONTOLOGY"
)

miss <- setdiff(required,colnames(go_df))
if(length(miss)>0){
  stop(
    "GO result file is missing column(s): ",
    paste(miss,collapse=", ")
  )
}

ratio_to_numeric <- function(x){
  vapply(
    strsplit(as.character(x),"/"),
    function(z){
      if(length(z)==2){
        as.numeric(z[1])/as.numeric(z[2])
      } else {
        as.numeric(z[1])
      }
    },
    numeric(1)
  )
}

plot_df <- go_df %>%
  mutate(
    GeneRatio_numeric = ratio_to_numeric(GeneRatio)
  ) %>%
  filter(
    ONTOLOGY == "BP",
    is.finite(GeneRatio_numeric),
    is.finite(p.adjust)
  ) %>%
  arrange(p.adjust) %>%
  slice_head(n = 10) %>%
  mutate(
    Description = factor(
      Description,
      levels = rev(unique(Description))
    )
  )

p_extfig10f <- ggplot(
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
    range = c(1.5, 4.2),
    name = "Count"
  ) +
  labs(
    x = "Gene ratio (Liver)",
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
      size = FS_AXIS_TITLE,
      colour = "black"
    ),

    axis.text = element_text(
      size = FS_AXIS_TEXT,
      colour = "black"
    ),

    axis.ticks = element_line(
      linewidth = LINE_AXIS
    ),

    panel.grid.major = element_line(
      linewidth = 0.20,
      colour = "grey90"
    ),

    panel.grid.minor = element_blank(),

    legend.title = element_text(
      size = FS_LEGEND
    ),

    legend.text = element_text(
      size = FS_LEGEND
    ),

    plot.margin = margin(
      2, 2, 2, 2,
      unit = "pt"
    )
  )

p_extfig10f <- ggplot(
  plot_df,
  aes(x=GeneRatio_numeric,y=Description)
) +
  geom_point(
    aes(size=Count,colour=p.adjust)
  ) +
  facet_grid(
    ONTOLOGY~.,
    scales="free_y",
    space="free_y"
  ) +
  scale_colour_continuous(
    low="#D73027",
    high="#4575B4",
    trans="reverse",
    name="Adjusted P"
  ) +
  scale_size_continuous(
    range=c(1.5,4.2),
    name="Count"
  ) +
  labs(
    x="Gene ratio (Liver)",
    y=NULL,
    title=NULL
  ) +
  theme_bw(
    base_family=FONT_FAMILY,
    base_size=FS_AXIS_TEXT
  ) +
  theme(
    plot.title=element_blank(),
    strip.text.y=element_text(
      angle=0,
      size=FS_AXIS_TEXT,
      face="plain",
      colour="black"
    ),
    strip.background=element_rect(
      fill="grey90",
      colour="grey60",
      linewidth=0.25
    ),
    axis.title.x=element_text(
      size=FS_AXIS_TITLE,
      colour="black"
    ),
    axis.text=element_text(
      size=FS_AXIS_TEXT,
      colour="black"
    ),
    axis.ticks=element_line(linewidth=LINE_AXIS),
    panel.grid.major=element_line(
      linewidth=0.20,
      colour="grey90"
    ),
    panel.grid.minor=element_blank(),
    legend.title=element_text(size=FS_LEGEND),
    legend.text=element_text(size=FS_LEGEND),
    plot.margin=margin(2,2,2,2,unit="pt")
  )
p_extfig10f <- p_extfig10f +
  guides(
    size = guide_legend(
      title = "Count",
      override.aes = list(
        size = c(1.2, 1.6, 2.0, 2.4, 2.8)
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
    legend.key.height = unit(3.0, "mm"),
    legend.key.width = unit(3.5, "mm"),
    legend.spacing.y = unit(0.5, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(1.0, "mm")
  )
save(
  p_extfig10f,
  file=file.path(OBJECT_DIR,"ExtendedDataFig10f.RData")
)
