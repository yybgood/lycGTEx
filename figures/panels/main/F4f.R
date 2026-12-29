source("figures/common/values.R", encoding="UTF-8")

ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
source(file.path(SCRIPT_DIR, "Fig4_common.R"))

DATA_DIR <- "data/figures/loci/WSD"
GWAS_FILE <- file.path(DATA_DIR, "liver_LYC06352_chr14_5898089_5903997_clu_46463_-.gwas_r2plot.txt")
QTL_FILE  <- file.path(DATA_DIR, "liver_LYC06352_chr14_5898089_5903997_clu_46463_-.eqtl_r2plot.txt")
REGION_BP <- c(-Inf, Inf) # Full original input range.

LEAD_CHR <- "chr14"
LEAD_BP  <- 5757852

LD_COLS <- c(
  "0.2"="blue4", "0.4"="skyblue", "0.6"="darkgreen",
  "0.8"="orange", "1"="red"
)

add_ld <- function(df) {
  df$col <- NA_character_
  df$col[df$r2 <= 0.2] <- "0.2"
  df$col[df$r2 > 0.2 & df$r2 <= 0.4] <- "0.4"
  df$col[df$r2 > 0.4 & df$r2 <= 0.6] <- "0.6"
  df$col[df$r2 > 0.6 & df$r2 <= 0.8] <- "0.8"
  df$col[df$r2 > 0.8] <- "1"
  df
}

gwas <- read.table(GWAS_FILE, header=FALSE)
colnames(gwas) <- c("chr","BP","logp","r2")
gwas <- gwas[gwas$chr == LEAD_CHR & gwas$BP >= REGION_BP[1] &
               gwas$BP <= REGION_BP[2], , drop=FALSE]
gwas <- add_ld(gwas)

qtl <- read.table(QTL_FILE, header=FALSE)
colnames(qtl) <- c("chr","BP","logp","r2")
qtl <- qtl[qtl$chr == LEAD_CHR & qtl$BP >= REGION_BP[1] &
             qtl$BP <= REGION_BP[2], , drop=FALSE]

dat <- merge(
  gwas, qtl,
  by=c("chr","BP"),
  suffixes=c(".GWAS",".QTL")
)

lead_dat <- dat[
  dat$chr == LEAD_CHR & dat$BP == LEAD_BP,
  ,
  drop=FALSE
]

p_main <- ggplot(
  dat,
  aes(x=logp.GWAS, y=logp.QTL)
) +
  geom_point(
    aes(fill=col),
    shape=21,
    size=0.7,
    colour=scales::alpha("black", 0.30),
    stroke=0.03
  ) +
  scale_fill_manual(values=LD_COLS, drop=FALSE) +
    annotate(
    "text",
    x = -Inf,
    y = Inf,
    label = sprintf("PP.H4 = %.2f", fig_values("pp_F4f", 1)),
    hjust = -0.15,
    vjust = 1.25,
    family = FONT_FAMILY,
    size = FS_ANNOT / ggplot2::.pt,
    colour = "black"
  ) +
  labs(
    x=expression(GWAS~-log[10](P)),
    y=expression("cis-sQTL"~-log[10](P))
  ) +
  theme_classic(
    base_family=FONT_FAMILY,
    base_size=FS_AXIS_TEXT
  ) +
  theme(
    axis.title=element_text(size=FS_AXIS_TITLE, colour="black"),
    axis.text=element_text(size=FS_AXIS_TEXT, colour="black"),
    axis.ticks=element_line(linewidth=LINE_AXIS),
    panel.border=element_rect(
      fill=NA, colour="black", linewidth=LINE_AXIS
    ),
    axis.line=element_blank(),
    legend.position="none",
    plot.margin = margin(
      1, 0, 1, 0,
      unit = "pt"
    )
  )

legend_df <- data.frame(
  ymin=0:4,
  ymax=1:5,
  col=factor(
    c("0.2","0.4","0.6","0.8","1"),
    levels=c("0.2","0.4","0.6","0.8","1")
  )
)

p_legend <- ggplot() +
  geom_rect(
    data=legend_df,
    aes(xmin=0,xmax=1,ymin=ymin,ymax=ymax,fill=col),
    colour="black",
    linewidth=0.18
  ) +
  annotate(
    "text",
    x=1.06,
    y=c(1,2,3,4),
    label=c("0.2","0.4","0.6","0.8"),
    hjust=0,
    family=FONT_FAMILY,
    size=4.3/ggplot2::.pt
  ) +
  annotate(
    "text",
    x=0.5,
    y=5.25,
    label=expression(r^2),
    family=FONT_FAMILY,
    size=4.7/ggplot2::.pt
  ) +
  scale_fill_manual(values=LD_COLS, guide="none") +
  coord_cartesian(
    xlim=c(-0.03,1.36),
    ylim=c(-0.05,5.42),
    clip="off"
  ) +
  theme_void(base_family=FONT_FAMILY) +
  theme(plot.margin=margin(0,0,0,0,unit="pt"))

p_fig4f <- ggdraw() +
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
  p_fig4f,
  file=file.path(OBJECT_DIR,"Fig4f.RData")
)
