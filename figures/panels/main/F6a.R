source("figures/common/Fig6_common.R",
       local = TRUE, encoding = "UTF-8")

tree_data <- fig6_read_tree()
tr <- tree_data$tree
posterior <- tree_data$posterior
height <- tree_data$height
node_depth <- tree_data$node_depth

tp <- ggtree::ggtree(tr, ladderize = FALSE)$data
tp <- tp[order(tp$node), ]
tp$u <- -time_pos(pmax(0, height - node_depth[tp$node]))
branches <- tp[!is.na(tp$parent) & tp$node != tp$parent, ]
branches$parent_u <- tp$u[match(branches$parent, tp$node)]
branches$parent_y <- tp$y[match(branches$parent, tp$node)]
tips <- tp[tp$isTip, ]
tips$species <- paste0(substr(tips$label,1,1),". ",sub("^[^_]+_","",tips$label))
photo_dir <- file.path(DATA_DIR,"phylogeny","fish_photos")
tips$icon <- file.path(photo_dir,paste0(tips$label,".png"))
stopifnot(nrow(tips)==13, !anyDuplicated(tips$species),all(file.exists(tips$icon)))
tips$is_ref <- tips$label == ref_tip
tips$compared <- tips$label %in% species$tip
posterior$y <- tp$y[match(posterior$node, tp$node)]
posterior$u <- -time_pos(posterior$mean_Mya)
age_labels <- unique(c(ape::getMRCA(tr, tr$tip.label),
                       ape::getMRCA(tr, c(ref_tip, "Sciaenops_ocellatus")), ape::getMRCA(tr,c(ref_tip,"Nibea_albiflora")),
                       ape::getMRCA(tr, c(ref_tip, "Larimichthys_polyactis")),
                       ape::getMRCA(tr, c("Oncorhynchus_mykiss", "Salmo_salar"))))
salmonid <- tips$label %in% c("Oncorhynchus_mykiss","Salmo_salar")
stopifnot(sum(salmonid)==2L, max(tips$y[salmonid]) < min(tips$y[!salmonid]))
divider <- mean(c(max(tips$y[salmonid]),min(tips$y[!salmonid])))
p_fig6a <- ggplot() +
  annotate("rect",xmin=-Inf,xmax=Inf,ymin=divider,ymax=Inf,fill="#F6D8B7") +
  annotate("rect",xmin=-Inf,xmax=Inf,ymin=-Inf,ymax=divider,fill="#F1F5F7") +
  annotate("text",x=-time_pos(219),y=13,label="Sciaenidae",hjust=0,size=2.1,colour="#4C585F") +
  annotate("text",x=-time_pos(219),y=1.5,label="Salmonidae",hjust=0,size=2.1,colour="#4C585F") +
  geom_segment(data = posterior, aes(x = -time_pos(q975_Mya), xend = -time_pos(q025_Mya), y = y, yend = y),
               colour = "#C7DDE5", linewidth = 1.36, lineend = "round") +
  geom_segment(data = branches, aes(x = parent_u, xend = u, y = y, yend = y),
               colour = "#283B47", linewidth = 0.34) +
  geom_segment(data = branches, aes(x = parent_u, xend = parent_u, y = parent_y, yend = y),
               colour = "#283B47", linewidth = 0.34) +
  annotate("rect", xmin = -time_pos(gap_high), xmax = -time_pos(gap_low), ymin = divider, ymax = Inf, fill = "#F6D8B7") +
  annotate("rect", xmin=-time_pos(gap_high), xmax=-time_pos(gap_low), ymin=-Inf, ymax=divider, fill="#F1F5F7") +
  geom_text(data = posterior[posterior$node %in% age_labels, ], aes(u - 1.2, y, label = sprintf("%.1f", mean_Mya)),
            family = "sans", size = 2.20, hjust = 1, vjust = -0.67, colour = "#263943") +
  geom_point(data = tips[tips$compared, ], aes(u, y), shape = 16, size = 1.25, colour = "#536E79") +
  geom_point(data = tips[tips$is_ref, ], aes(u, y), shape = 16, size = 1.45, colour = "#A63232") +
  geom_text(data = tips[!tips$is_ref, ], aes(u + 2.1, y, label = species),
            hjust = 0, family = "sans", fontface = "italic", size = 2.42) +
  geom_text(data = tips[tips$is_ref, ], aes(u + 2.1, y, label = species), hjust = 0,
            family = "sans", fontface = "bold.italic", size = 2.42, colour = "#A63232") +
  annotate("text", x = -break_middle, y = 0.40, label = "//", vjust = 0.56, size = 2.6) +
  scale_x_continuous(breaks = -time_pos(c(200, 180, 30, 20, 10, 0)),
                     labels = c(200, 180, 30, 20, 10, 0), expand = c(0, 0)) +
  scale_y_continuous(breaks = NULL, expand = c(0, 0)) +
  coord_cartesian(xlim = c(-time_pos(223), 77), ylim = c(0.40, 13.60), clip = "off") +
  labs(title = "Dated phylogeny of 13 fishes", x = "Divergence time (Ma)", y = NULL) + basic +
  theme(axis.line.y = element_blank(), plot.margin = margin(4, 3, 4, 3),
        plot.title = element_text(margin = margin(l = 13, b = 5)))

for (k in seq_len(nrow(tips))) {
  y <- tips$y[k]
  img <- png::readPNG(tips$icon[k],native=TRUE)
  half <- .860 * nrow(img)/ncol(img)
  p_fig6a <- p_fig6a + annotation_raster(img,49,76,y-half,y+half,interpolate=TRUE)
}
save(p_fig6a, file=file.path(OBJECT_DIR,"Fig6a.RData"))
