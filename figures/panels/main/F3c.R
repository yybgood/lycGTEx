ROOT <- "."
source(file.path(ROOT, "figures/common/Fig3_common.R"))
CS_FILE <- file.path(ROOT, "data", "figures", "cisQTL_finemap_overlap",
                     "credible_set_sizes.tsv")
if (!file.exists(CS_FILE)) {
  stop("Missing credible-set summary: ", CS_FILE,
       "\nRun figures/prepare/summarize_credible_sets.py on the server and copy its TSV here.")
}
cs <- as.data.frame(data.table::fread(CS_FILE))
required <- c("QTL_Type", "Tissue", "Phenotype_ID", "Signal_ID", "Set_size")
if (!all(required %in% names(cs))) stop("Missing columns in credible-set summary.")
tissue_map <- c(splenic="Spleen", muscle="Muscle", liver="Liver", brain="Brain",
                intestine="Intestine", kidney="Kidney", gill="Gill", skin="Skin")
if (nrow(cs) == 0 || anyNA(cs[, required]) ||
    any(!cs$QTL_Type %in% QTL_LEVELS) || any(!cs$Tissue %in% names(tissue_map)) ||
    any(!is.finite(cs$Set_size) | cs$Set_size < 1 | cs$Set_size != floor(cs$Set_size))) {
  stop("Invalid credible-set summary: require positive integer sizes and recognized groups.")
}
if (anyDuplicated(cs[, c("QTL_Type", "Tissue", "Phenotype_ID", "Signal_ID")])) {
  stop("Duplicate credible-set identifiers in input.")
}
cs$Tissue <- factor(unname(tissue_map[cs$Tissue]), levels=unname(tissue_map))
cs$QTL_Type <- factor(cs$QTL_Type, levels=QTL_LEVELS)
cs_box <- cs %>%
  group_by(Tissue, QTL_Type) %>%
  summarise(stats = list({
    z <- log2(Set_size)
    qs <- as.numeric(quantile(z, c(0.25, 0.5, 0.75), type=7))
    iqr <- qs[3] - qs[1]
    inside <- z[z >= qs[1] - 1.5*iqr & z <= qs[3] + 1.5*iqr]
    c(ymin=min(inside), lower=qs[1], middle=qs[2], upper=qs[3], ymax=max(inside))
  }), .groups="drop")
cs_box <- cbind(as.data.frame(cs_box[, c("Tissue", "QTL_Type")]),
                as.data.frame(do.call(rbind, cs_box$stats)))
cs_axis_top <- max(1, ceiling(max(cs_box$ymax)))
cs_tick_step <- max(1, ceiling(cs_axis_top / 5))
cs_ticks <- seq(0, cs_axis_top, by=cs_tick_step)

CS_AXIS_TEXT_SIZE <- 5.5
cs_box$Tissue <- factor(cs_box$Tissue, levels=rev(unname(tissue_map)))
p_fig3c <- ggplot(cs_box, aes(Tissue, fill=QTL_Type,
                             ymin=ymin, lower=lower, middle=middle,
                             upper=upper, ymax=ymax)) +
  geom_boxplot(stat="identity", width=0.78,
               position=position_dodge2(width=0.8, preserve="single", padding=0.12),
               linewidth=0.25) +
  scale_y_continuous(breaks=cs_ticks, labels=scales::label_comma()(2^cs_ticks),
                     limits=c(0, cs_axis_top), expand=expansion(mult=c(0.02, 0.04))) +
  scale_fill_manual(values=QTL_COLORS, drop=FALSE) +
  guides(fill=guide_legend(reverse=TRUE, override.aes=list(colour=NA))) +
  scale_x_discrete(labels=setNames(rep("●", length(tissue_map)), unname(tissue_map))) +
  coord_flip() +
  labs(x=NULL, y="95% credible set size", fill=NULL) +
  theme_ng() +
  theme(axis.text.x=element_text(size=CS_AXIS_TEXT_SIZE),
        axis.text.y=element_text(size=8,
                                colour=unname(TISSUE_COLORS_8[levels(cs_box$Tissue)])),
        axis.title.x=element_text(size=FS_AXIS_TITLE, margin=margin(t=2)),
        axis.ticks.length=unit(0.7, "mm"),
        legend.position=c(0.985, 0.02),
        legend.justification=c(1, 0),
        legend.title=element_blank(),
        legend.background=element_blank(),
        legend.box.background=element_blank(),
        legend.key=element_rect(fill=NA, colour=NA),
        legend.key.size=unit(2.6, "mm"),
        legend.spacing.x=unit(1.2, "pt"),
        legend.spacing.y=unit(0.6, "pt"),
        legend.margin=margin(1, 1, 1, 1, unit="pt"),
        plot.margin=margin(3, 2, 1, 2, unit="pt"))
save(p_fig3c, file=file.path(OBJECT_DIR, "Fig3c_credibleSetSize.RData"))
