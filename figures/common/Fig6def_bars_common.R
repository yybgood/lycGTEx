fig6_correlation_bar <- function(data, metric_label, lower, upper, ticks, tick_labels,
                                 species_codes = species$code, shade_families = TRUE) {
  shown <- species[species$code %in% species_codes, ]
  salmonid <- shown$code %in% c("OM", "SAAL")
  x_species <- setNames(seq_len(nrow(shown)) + 0.44 * salmonid, shown$code)
  family_divider <- (max(x_species[!salmonid]) + min(x_species[salmonid])) / 2
  x_limits <- c(0.50, max(x_species) + 0.50)
  x_tissue <- c(Liver = -0.17, Muscle = 0.17)
  d <- data[c("code", "Tissue", "r", "lo", "hi")]
  stopifnot(!anyDuplicated(d[c("code", "Tissue")]), all(d$code %in% shown$code),
            all(d$lo >= lower), all(d$hi <= upper))
  d$x <- unname(x_species[d$code] + x_tissue[d$Tissue])
  single <- !duplicated(d$code) & !duplicated(d$code,fromLast=TRUE)
  d$x[single] <- x_species[d$code[single]]
  span <- upper - lower
  family_labels <- data.frame(x = c(mean(c(x_limits[1], family_divider)),
                                     mean(c(family_divider, x_limits[2]))),
                              label = c("Sciaenidae", "Salmonidae"))

  background <- if (shade_families) list(
    annotate("rect", xmin = x_limits[1], xmax = family_divider, ymin = lower,
             ymax = upper, fill = "#F6D8B7"),
    annotate("rect", xmin = family_divider, xmax = x_limits[2], ymin = lower,
             ymax = upper, fill = "#F1F5F7")
  )

  ggplot(d, aes(x = x)) + background +
    geom_vline(xintercept = family_divider, colour = "#D5DCDD", linewidth = 0.30) +
    geom_rect(aes(xmin = x - 0.14, xmax = x + 0.14, ymin = lower, ymax = r, fill = Tissue)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.13, linewidth = 0.35, colour = "#232E35") +
    geom_text(data = family_labels, aes(x, label = label), y = upper - 0.044 * span,
              size = 2.10, colour = "#4C585F", inherit.aes = FALSE) +
    scale_fill_manual(values = tissue_colors) +
    scale_x_continuous(breaks = unname(x_species), labels = shown$label, expand = c(0, 0)) +
    scale_y_continuous(breaks = ticks, labels = tick_labels, expand = c(0, 0)) +
    coord_cartesian(xlim = x_limits, ylim = c(lower, upper)) +
    labs(x = NULL, y = paste0(metric_label, "\n(Pearson r)")) + basic +
    theme(axis.text.x = element_text(size = 6.8, face = "italic", angle = 58, hjust = 1, vjust = 1),
          axis.ticks.x = element_blank(), axis.text.y = element_text(size = 7),
          axis.title.y = element_text(size = 7, lineheight = .95, margin = margin(r = 3.5)),
          plot.margin = margin(14, 5, 4, 10))
}

fig6_bar_row <- function(d, e, f, g = NULL) {
  legend_data <- data.frame(x = c(.43, .53), y = 0.5, Tissue = names(tissue_colors))
  legend <- ggplot(legend_data, aes(x = x, y = y)) +
    geom_tile(aes(fill = Tissue), width = .015, height = .47) +
    geom_text(aes(x = x + .013, label = Tissue), hjust = 0, size = 2.65) +
    scale_fill_manual(values = tissue_colors) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void() + theme(legend.position = "none")

  bar_plots <- if (is.null(g)) list(d, e, f) else list(d, e, f, g)
  tags <- letters[seq.int(4L, length.out = length(bar_plots))]
  labelled <- Map(function(plot, tag) {
    cowplot::ggdraw(plot) +
      cowplot::draw_plot_label(tag, x = 0.012, y = 0.993, size = 11, fontface = "bold")
  }, bar_plots, tags)
  plots <- cowplot::plot_grid(plotlist = labelled, nrow = 1L)
  cowplot::plot_grid(legend, plots, ncol = 1L, rel_heights = c(.085, 1))
}
