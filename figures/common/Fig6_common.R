suppressPackageStartupMessages(library(ggplot2))

ROOT <- "."
SCRIPT_DIR <- file.path(ROOT, "figures/common")
DATA_DIR <- file.path(ROOT, "data", "mainfig", "Fig6")
OBJECT_DIR <- file.path(ROOT, "fig", "figure_objects")
OUT_DIR <- file.path(ROOT, "fig", "mainfig")
dir.create(OBJECT_DIR, recursive = TRUE, showWarnings = FALSE)

read_tsv <- function(path, ...) read.delim(path, check.names = FALSE, ...)
fig6_summary <- function(filename) {
  read_tsv(file.path(DATA_DIR, "cross_species", filename))
}
tissue_factor <- function(x) factor(x, levels = c("liver", "muscle"), labels = names(tissue_colors))

fig6_read_afc_all <- function() {
  afc <- fig6_summary("afc_correlations.tsv")
  all_sites <- subset(afc, site_scope == "all_cis_qtl" & scope == "all_one_to_one")
  stopifnot(nrow(all_sites) == 8L)
  all_sites
}

tissue_colors <- c(Liver = "#3C708A", Muscle = "#824174")
species <- data.frame(
  code = c("polyactis", "YD", "SO", "OM", "SAAL"),
  tip = c("Larimichthys_polyactis", "Nibea_albiflora", "Sciaenops_ocellatus",
          "Oncorhynchus_mykiss", "Salmo_salar"),
  label = c("L. polyactis", "N. albiflora", "S. ocellatus", "O. mykiss", "S. salar"),
  shape = c(16, 17, 15, 18, 8), stringsAsFactors = FALSE
)
ref_tip <- "Larimichthys_crocea"

gap_low <- 40
gap_high <- 170
gap_width <- 6
time_pos <- function(age) {
  age - pmax(0, pmin(age - gap_low, gap_high - gap_low)) *
    (1 - gap_width / (gap_high - gap_low))
}
break_middle <- gap_low + gap_width / 2
basic <- theme_classic(base_size = 8, base_family = "sans") + theme(
  axis.title = element_text(size = 8), axis.text = element_text(size = 7, colour = "black"),
  axis.title.y = element_text(margin = margin(r = 4)),
  axis.line = element_line(linewidth = 0.29), axis.ticks = element_line(linewidth = 0.27),
  axis.ticks.length = grid::unit(1.0, "mm"),
  plot.title = element_text(size = 8.5, face = "bold", margin = margin(b = 5)),
  strip.background = element_blank(), strip.text = element_text(size = 7.8, face = "bold"),
  legend.position = "none", plot.margin = margin(8, 7, 4, 13)
)

fig6_read_tree <- function() {
  tr <- ape::read.tree(file.path(DATA_DIR, "phylogeny", "dated_tree_Mya.nwk"))
  ages <- read_tsv(file.path(DATA_DIR, "phylogeny", "node_ages_Mya.tsv"))
  stopifnot(ape::Ntip(tr) == 13L, ape::is.rooted(tr),
            all(c(ref_tip, species$tip) %in% tr$tip.label))
  top_to_bottom <- c(ref_tip, "Larimichthys_polyactis", "Collichthys_lucidus", "Miichthys_miiuy",
                     "Bahaba_taipingensis", "Nibea_albiflora", "Nibea_coibor", "Pennahia_pawak",
                     "Argyrosomus_regius", "Argyrosomus_japonicus", "Sciaenops_ocellatus",
                     "Oncorhynchus_mykiss", "Salmo_salar")
  stopifnot(setequal(top_to_bottom, tr$tip.label))
  tr <- ape::rotateConstr(tr, rev(top_to_bottom))
  node_depth <- ape::node.depth.edgelength(tr)
  height <- max(node_depth[seq_len(ape::Ntip(tr))])
  stopifnot(diff(range(node_depth[seq_len(ape::Ntip(tr))])) < 1e-5)

  descendants <- function(node) {
    if (node <= ape::Ntip(tr)) return(tr$tip.label[node])
    sort(unlist(lapply(tr$edge[tr$edge[, 1] == node, 2], descendants), use.names = FALSE))
  }
  clade_key <- function(tips) paste(sort(tips), collapse = ",")
  internal <- seq.int(ape::Ntip(tr) + 1L, ape::Ntip(tr) + ape::Nnode(tr))
  matched <- match(vapply(internal, function(n) clade_key(descendants(n)), ""),
                   vapply(strsplit(ages$descendant_species, ",", fixed = TRUE), clade_key, ""))
  stopifnot(!anyNA(matched), !anyDuplicated(matched),
            max(abs(height - node_depth[internal] - ages$mean_Mya[matched])) < 1e-5)
  posterior <- data.frame(node = internal, ages[matched, ], row.names = NULL)
  species$age <- vapply(species$tip, function(tip) {
    node <- ape::getMRCA(tr, c(ref_tip, tip))
    posterior$mean_Mya[match(node, posterior$node)]
  }, numeric(1))
  list(tree = tr, posterior = posterior, height = height, node_depth = node_depth, species = species)
}

cor_data <- function(table, code, r, lower, upper) {
  d <- data.frame(code = table[[code]], Tissue = tissue_factor(table$tissue),
                  r = table[[r]], lo = table[[lower]], hi = table[[upper]])
  stopifnot(!anyDuplicated(d[c("code", "Tissue")]), all(d$code %in% species$code),
            all(is.finite(d$r)), all(d$lo <= d$r), all(d$hi >= d$r))
  d
}

cor_plot <- function(d, title, limits, ticks) {
  dated_species <- fig6_read_tree()$species
  d$age <- dated_species$age[match(d$code, dated_species$code)]
  offset <- ifelse(d$Tissue == "Liver", -.48, .48)
  species_offset <- c(polyactis = 0, YD = 0, SO = 0, OM = -1.35, SAAL = 1.35)
  d$x <- time_pos(d$age) + offset + unname(species_offset[d$code])
  lines <- do.call(rbind, lapply(split(d, d$Tissue), function(x) {
    early <- x[x$age < gap_low, ]
    early <- early[order(early$age), ]
    late <- x[x$age > gap_high, ]
    lhs <- rbind(head(early, -1L), tail(early, 1L)[rep(1L, nrow(late)), ])
    rhs <- rbind(tail(early, -1L), late)
    data.frame(Tissue = lhs$Tissue, x = lhs$x, y = lhs$r, end_x = rhs$x, end_y = rhs$r)
  }))
  ggplot(d, aes(x, r, colour = Tissue)) +
    geom_segment(data = lines, aes(x = x, xend = end_x, y = y, yend = end_y, colour = Tissue),
                 inherit.aes = FALSE, linewidth = .42, alpha = .76) +
    annotate("rect", xmin = time_pos(gap_low), xmax = time_pos(gap_high), ymin = -Inf, ymax = Inf, fill = "white") +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = .95, linewidth = .35) +
    geom_point(aes(shape = code), size = 1.9, stroke = .62) +
    annotate("text", x = break_middle, y = limits[1], label = "//", vjust = .58, size = 2.6) +
    scale_colour_manual(values = tissue_colors) +
    scale_shape_manual(values = setNames(species$shape, species$code)) +
    scale_x_continuous(breaks = time_pos(c(10, 20, 30, 193.5)),
                       labels = c("10", "20", "30", "193.5"), expand = c(0, 0)) +
    scale_y_continuous(breaks = ticks, expand = c(0, 0)) +
    coord_cartesian(xlim = c(4, time_pos(200)), ylim = limits, clip = "off") +
    labs(title = title, x = "Divergence from large yellow croaker (Ma)", y = "Pearson r") + basic
}
