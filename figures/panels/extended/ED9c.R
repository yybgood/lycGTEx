source("figures/common/values.R", encoding="UTF-8")

library(ggplot2)
library(grid)
library(cowplot)

ROOT <- "."
DATA_DIR <- "data/figures/mashr/sqtl"
OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
dir.create(OBJECT_DIR, recursive=TRUE, showWarnings=FALSE)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")
FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_ANNOT      <- 6
LINE_AXIS <- 0.18
LINE_DATA <- 0.26

data_df <- data.frame()

for (i in 1:8) {
  filename <- file.path(DATA_DIR, paste0("new_merged_TSS_all_strong_sum_", i, ".txt"))

  if (file.exists(filename)) {
    data <- read.table(
      filename,
      header=FALSE,
      sep="\t",
      stringsAsFactors=FALSE
    )

    values <- abs(data[,2]) / 1000

    temp_df <- data.frame(
      Group=factor(i, levels=1:8),
      Value=values
    )

    data_df <- rbind(data_df, temp_df)
  }
}

if (nrow(data_df) == 0) {
  stop("No input files found in: ", DATA_DIR)
}

box_colors <- colorRampPalette(
  c("#1B4F72", "#AED6F1")
)(8)

p_extfig9c <- ggplot(
  data_df,
  aes(x=Group, y=Value)
) +
  geom_boxplot(
    aes(fill=Group),
    color="grey25",
    width=0.55,
    outlier.shape=NA,
    alpha=0.85,
    linewidth=0.22
  ) +
  geom_smooth(
    aes(
      x=as.numeric(as.character(Group)),
      y=Value,
      group=1
    ),
    method="lm",
    se=FALSE,
    color="#E74C3C",
    linewidth=LINE_DATA,
    formula=y~x
  ) +
  scale_fill_manual(values=box_colors) +
  annotate(
    "text",
    x=Inf,
    y=Inf,
    label=sprintf("r = %s\nP = %s", fig_values("cor_ED9c", 2, FALSE)[1], fig_values("cor_ED9c", 2, FALSE)[2]),
    hjust=1.05,
    vjust=1.25,
    family=FONT_FAMILY,
    size=FS_ANNOT/ggplot2::.pt,
    color="black"
  ) +
  labs(
    x="Tissues with LFSR < 0.05",
    title="Cis-sQTL",
    y="|Distance to TSS| (kb)"
  ) +
  scale_y_continuous(limits=c(0,1050), breaks=seq(0,1000,250), expand=expansion(mult=c(0.02,0.05))) +
  theme_classic(
    base_family=FONT_FAMILY,
    base_size=FS_AXIS_TEXT
  ) +
  theme(
    plot.title = element_text(family = FONT_FAMILY, size = FS_AXIS_TITLE, face = "plain", hjust = 0.5),
    legend.position="none",
    panel.grid=element_blank(),
    axis.title=element_text(
      family=FONT_FAMILY,
      size=FS_AXIS_TITLE,
      color="black"
    ),
    axis.text=element_text(
      family=FONT_FAMILY,
      size=FS_AXIS_TEXT,
      color="black"
    ),
    axis.line=element_line(
      linewidth=LINE_AXIS,
      color="black"
    ),
    axis.ticks=element_line(
      linewidth=LINE_AXIS,
      color="black"
    ),
    plot.margin=margin(2,2,2,2,unit="pt")
  )

save(
  p_extfig9c,
  file=file.path(OBJECT_DIR,"ExtendedDataFig9c.RData")
)
