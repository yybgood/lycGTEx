source("figures/common/Fig6_common.R",
       local = TRUE, encoding = "UTF-8")

bins <- seq(0, 1, length.out = 35L)
lambda <- seq(.05, .95, .05)
fields <- c("LYC_gene", "target_gene", "LYC_lead_SNP", "target_lead_SNP",
            "LYC_pval_beta", "target_pval_beta")

validate_p <- function(x, path, field) {
  if (!is.numeric(x) || any(!is.na(x) & (!is.finite(x) | x < 0 | x > 1))) {
    stop(path, ": invalid p-values in ", field)
  }
  x
}

estimate_pi1 <- function(p) {
  p <- p[!is.na(p)]
  if (!length(p)) stop("No valid p-values for π1")
  1 - qvalue::pi0est(p, lambda = lambda, pi0.method = "smoother",
                     smooth.df = 3, smooth.log.pi0 = FALSE)$pi0
}

histogram_plot <- function(values, from, target, tissue, pi1) {
  h <- hist(values[!is.na(values)], breaks = bins, plot = FALSE,
            include.lowest = TRUE, right = TRUE)
  stopifnot(sum(h$counts) == sum(!is.na(values)), length(h$counts) == 34L)
  hist_data <- data.frame(left = head(h$breaks, -1L), right = tail(h$breaks, -1L),
                          count = h$counts)
  ggplot(hist_data) +
    geom_rect(aes(xmin = left, xmax = right, ymin = 0, ymax = count),
              fill = tissue_colors[[tools::toTitleCase(tissue)]], colour = "white", linewidth = .10) +
    annotate("text", x = .72, y = max(h$counts) * .97,
             label = sprintf('pi[1] == "%.3f"', pi1), parse = TRUE, size = 2.12) +
    scale_x_continuous(breaks = seq(0, 1, .25), labels = sprintf("%.2f", seq(0, 1, .25)),
                       expand = expansion(add = c(0, .025))) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 4),
                       expand = expansion(mult = c(0, .075))) +
    labs(title = bquote(.(tools::toTitleCase(tissue)) ~ "·" ~ italic(.(from)) ~ "→" ~ italic(.(target))),
         x = expression("Gene-level" ~ italic(P) ~ "value"), y = "Number of orthologs") +
    theme_classic(base_size = 8, base_family = "sans") +
    theme(axis.title = element_text(size = 6.6),
          axis.text = element_text(size = 5.9, colour = "black"),
          axis.title.y = element_text(margin = margin(r = 4)),
          axis.line = element_line(linewidth = .29),
          axis.ticks = element_line(linewidth = .27),
          axis.ticks.length = grid::unit(1, "mm"),
          plot.title = element_text(hjust = .5, size = 6.25, face = "plain", margin = margin(b = 4)),
          plot.title.position = "plot", plot.margin = margin(2, 8, 1, 2))
}

for(t in c("liver","muscle")){
  raw <- read_tsv(file.path(ROOT, "data", "evolution","egene","by_comparison",
                            paste0("LYC_YD.",t,".pval_beta.union.txt")))
  stopifnot(all(fields %in% names(raw)))
  valid_id <- function(x) !is.na(x) & !trimws(x) %in% c("", "NA", ".")
  raw <- raw[valid_id(raw$LYC_gene) & valid_id(raw$target_gene), , drop=FALSE]
  stopifnot(!anyDuplicated(raw$LYC_gene),!anyDuplicated(raw$target_gene))
  a <- validate_p(raw$target_pval_beta,t,"YD")
  b <- validate_p(raw$LYC_pval_beta,t,"LYC")
  stopifnot(all(is.finite(a)), all(is.finite(b)))
  reference <- file.path(ROOT,"exports","supfig","Sup8_ab.tsv")
  if (file.exists(reference)) {
    summary8 <- read_tsv(reference)
    yd <- summary8[summary8$tissue==t & summary8$species=="Nibea albiflora", , drop=FALSE]
    stopifnot(nrow(yd)==1L, nrow(raw)==yd$pairs,
              abs(estimate_pi1(a)-yd$marginal_other)<1e-9,
              abs(estimate_pi1(b)-yd$marginal_LYC)<1e-9)
  }
  message(sprintf("%s: pairs=%d, N. albiflora=%.6f, L. crocea=%.6f",
                  t,nrow(raw),estimate_pi1(a),estimate_pi1(b)))

  right <- histogram_plot(b,"N. albiflora","L. crocea",t,estimate_pi1(b))
  panel <- right + theme(plot.margin=margin(5,14,5,15),plot.title=element_text(size=7.5))
  if(t=="liver"){p_fig6d <- panel;save(p_fig6d,file=file.path(OBJECT_DIR,"Fig6d.RData"))}
  else {p_fig6e <- panel;save(p_fig6e,file=file.path(OBJECT_DIR,"Fig6e.RData"))}
}
