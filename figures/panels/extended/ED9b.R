library(dplyr)
library(readr)
library(ggplot2)
library(cowplot)

ROOT <- "."
INPUT_FILE <- "data/figures/ED9/muscle_splenic.forplot.txt"
OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
dir.create(OBJECT_DIR, recursive=TRUE, showWarnings=FALSE)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")
FS_AXIS_TITLE <- 7
FS_AXIS_TEXT  <- 6
FS_ANNOT      <- 6
LINE_AXIS <- 0.18
LINE_DATA <- 0.26

df <- read_table(
  INPUT_FILE,
  col_names = c("QTL_ID","Effect_1","Effect_2"),
  show_col_types = FALSE
) %>%
  mutate(
    Effect_1 = as.numeric(Effect_1),
    Effect_2 = as.numeric(Effect_2)
  ) %>%
  filter(!is.na(Effect_1), !is.na(Effect_2)) %>%
  mutate(
    Direction = ifelse(Effect_1 * Effect_2 < 0, "Opposite", "Same")
  ) %>%
  arrange(desc(Direction))

df_opp <- df %>% filter(Direction == "Opposite")

direction_stats <- df %>% group_by(Direction) %>% group_modify(~ {
  valid <- is.finite(.x$Effect_1) & is.finite(.x$Effect_2)
  d <- .x[valid, , drop = FALSE]
  if (nrow(d) < 3 || sd(d$Effect_1) == 0 || sd(d$Effect_2) == 0)
    return(data.frame(r = NA_real_, p = NA_real_))
  test <- cor.test(d$Effect_1, d$Effect_2, method = "pearson")
  data.frame(r = unname(test$estimate), p = test$p.value)
}) %>% ungroup() %>% mutate(
  label = paste0(ifelse(Direction == "Same", "Positive", "Negative"),
    ": r = ", sprintf("%.2f", r), ", P = ", formatC(p, format = "e", digits = 2))
)
cor_label <- paste(direction_stats$label, collapse = "\n")

p_extfig9b <- ggplot(
  df,
  aes(x=Effect_1, y=Effect_2)
) +
  geom_smooth(
    data=df_opp,
    method="lm",
    se=TRUE,
    color="grey40",
    linetype="dashed",
    fill="grey90",
    fullrange=TRUE,
    linewidth=LINE_DATA
  ) +
  geom_point(
    aes(fill=Direction),
    shape=21,
    size=1.35,
    color="grey20",
    stroke=0.18,
    alpha=0.65
  ) +
  scale_fill_manual(
    values=c(
      "Opposite"="#EE9A96",
      "Same"="#85C1E9"
    ),
    breaks = c("Same", "Opposite"),
    labels = c("Positive correlation", "Negative correlation"),
    name = NULL
  ) +
  annotate(
    "text",
    x=Inf,
    y=Inf,
    label=cor_label,
    hjust=1.05,
    vjust=1.25,
    family=FONT_FAMILY,
    size=FS_ANNOT/ggplot2::.pt,
    color="black"
  ) +
  labs(
    x="Effect size (Muscle)",
    y="Effect size (Spleen)"
  ) +
  theme_classic(
    base_family=FONT_FAMILY,
    base_size=FS_AXIS_TEXT
  ) +
  theme(
    axis.text=element_text(size=FS_AXIS_TEXT, color="black"),
    axis.title=element_text(size=FS_AXIS_TITLE, color="black"),
    axis.line=element_line(linewidth=LINE_AXIS, color="black"),
    axis.ticks=element_line(linewidth=LINE_AXIS, color="black"),
    legend.position="top",
    legend.title=element_blank(),
    legend.text=element_text(family=FONT_FAMILY, size=FS_AXIS_TEXT),
    plot.margin=margin(2,2,2,2,unit="pt")
  )

save(
  p_extfig9b,
  file=file.path(OBJECT_DIR,"ExtendedDataFig9b.RData")
)
