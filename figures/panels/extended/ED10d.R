source("figures/common/values.R", encoding="UTF-8")

library(ggplot2)
library(cowplot)
library(grid)

ROOT <- "."
DATA_DIR <- file.path(ROOT, "data", "lycgtexplot", "loci", "chr5")

GWAS_FILE <- file.path(
  DATA_DIR,
  "liver_LYC21321_LYC21321.t1_LYC21321_chr5_-.gwas_r2plot.txt"
)
QTL_FILE <- file.path(
  DATA_DIR,
  "liver_LYC21321_LYC21321.t1_LYC21321_chr5_-.eqtl_r2plot.txt"
)

LEAD_CHR <- "chr5"
LEAD_BP <- 30825491

OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
dir.create(OBJECT_DIR,recursive=TRUE,showWarnings=FALSE)

FONT_FAMILY <- "Arial"
cowplot::set_null_device("agg")
FS_AXIS_TITLE <- 7
FS_AXIS_TEXT <- 6
FS_ANNOT <- 6
LINE_AXIS <- 0.35

LD_COLS <- c(
  "0.2"="blue4","0.4"="skyblue","0.6"="darkgreen",
  "0.8"="orange","1"="red"
)

add_ld <- function(df){
  df$col <- NA_character_
  df$col[df$r2<=0.2] <- "0.2"
  df$col[df$r2>0.2 & df$r2<=0.4] <- "0.4"
  df$col[df$r2>0.4 & df$r2<=0.6] <- "0.6"
  df$col[df$r2>0.6 & df$r2<=0.8] <- "0.8"
  df$col[df$r2>0.8] <- "1"
  df
}

gwas <- read.table(GWAS_FILE,header=FALSE)
colnames(gwas) <- c("chr","BP","logp","r2")
gwas <- add_ld(gwas)

qtl <- read.table(QTL_FILE,header=FALSE)
colnames(qtl) <- c("chr","BP","logp","r2")

dat <- merge(
  gwas,qtl,
  by=c("chr","BP"),
  suffixes=c(".GWAS",".QTL")
)

lead_dat <- dat[
  dat$chr==LEAD_CHR & dat$BP==LEAD_BP,
  ,
  drop=FALSE
]

p_main <- ggplot(
  dat,
  aes(x=logp.GWAS,y=logp.QTL)
) +
  geom_point(
    aes(fill=col),
    shape=21,
    size=1.55,
    colour="black",
    stroke=0.18
  ) +
  annotate(
  "text",
  x = -Inf,
  y = Inf,
  label = sprintf("PP.H4 = %.2f", fig_values("pp_ED10d", 1)),
  hjust = -0.05,
  vjust = 1.15,
  family = FONT_FAMILY,
  size = FS_ANNOT / ggplot2::.pt,
  colour = "black"
) +
  scale_fill_manual(values=LD_COLS,drop=FALSE) +
  labs(
    x=expression(GWAS~-log[10](P)),
    y=expression("cis-3′aQTL"~-log[10](P))
  ) +
  theme_classic(
    base_family=FONT_FAMILY,
    base_size=FS_AXIS_TEXT
  ) +
theme(
  axis.title = element_text(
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
  panel.border = element_rect(
    fill = NA,
    colour = "black",
    linewidth = LINE_AXIS
  ),
  axis.line = element_blank(),
  legend.position = "none",
  plot.margin = margin(
    1,
    0,
    1,
    0,
    unit = "pt"
  )
)

legend_df <- data.frame(
  ymin=0:4,
  ymax=1:5,
  col=factor(c("0.2","0.4","0.6","0.8","1"),
             levels=c("0.2","0.4","0.6","0.8","1"))
)

p_legend <- ggplot() +
  geom_rect(
    data = legend_df,
    aes(
      xmin = 0,
      xmax = 1,
      ymin = ymin,
      ymax = ymax,
      fill = col
    ),
    colour = "black",
    linewidth = 0.18
  ) +

  annotate(
    "text",
    x = 1.06,
    y = c(1,2,3,4),
    label = c("0.2","0.4","0.6","0.8"),
    hjust = 0,
    family = FONT_FAMILY,
    size = 4.3 / ggplot2::.pt
  ) +

  annotate(
    "text",
    x = 0.5,
    y = 5.25,
    label = expression(r^2),
    family = FONT_FAMILY,
    size = 4.7 / ggplot2::.pt
  ) +

  scale_fill_manual(
    values = LD_COLS,
    guide = "none"
  ) +

  coord_cartesian(
    xlim = c(-0.03, 1.36),
    ylim = c(-0.05, 5.42),
    clip = "off"
  ) +

  theme_void(
    base_family = FONT_FAMILY
  ) +

  theme(
    plot.margin = margin(
      0, 0, 0, 0,
      unit = "pt"
    )
  )
p_extfig10d <- ggdraw() +
  draw_plot(
    p_main,
    x = 0.02,
    y = 0,
    width = 0.84,
    height = 1
  ) +
  draw_plot(
    p_legend,
    x = 0.862,
    y = 0.30,
    width = 0.11,
    height = 0.40
  )

save(
  p_extfig10d,
  file=file.path(OBJECT_DIR,"ExtendedDataFig10d.RData")
)
