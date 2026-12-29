sup_region_colors <- c(Conserved="#076C76", Nonconserved="#A74D22")

sup_cross_legend <- function(id, colors) {
  keys <- data.frame(group=factor(names(colors),levels=names(colors)))
  shapes <- if(id==8) 15 else 16
  p <- ggplot(keys,aes(1,1,colour=group)) +
    geom_point() + scale_colour_manual(values=colors) +
    guides(colour=guide_legend(nrow=1,override.aes=list(shape=shapes,size=2.3))) +
    theme_void(base_family="Arial") +
    theme(legend.position="top",legend.title=element_blank(),
          legend.text=element_text(size=7),legend.key.size=grid::unit(4,"mm"),
          legend.margin=margin(0,0,0,0),legend.box.margin=margin(0,0,0,0))
  key <- cowplot::get_legend(p)
  stopifnot(!is.null(key))
  key
}

sup_cross <- function(id) {
  source(file.path(ROOT,"figures/common/Fig6_common.R"),local=TRUE,encoding="UTF-8")
  panels <- list()
bundle <- file.path(ROOT, "data", "evolution", "cross_species")

input_dir <- function(pattern) {
  dirs <- list.dirs(bundle, full.names = TRUE, recursive = FALSE)
  found <- dirs[grepl(pattern, basename(dirs), fixed = TRUE)]
  if (length(found) != 1L) stop("Expected exactly one input directory for ", pattern)
  file.path(found, "inputs")
}

expression_input <- input_dir("expression")
afc_input <- input_dir("aFC")
lead_input <- input_dir("lead_logp")
expression_stats <- fig6_summary("correlations.tsv")
afc_stats <- fig6_read_afc_all()
lead_stats <- fig6_summary("LYC.lead_neglog10p.correlation_bars.liver_muscle.summary.tsv")
species_names <- setNames(species$label, species$code)
suffix <- c(polyactis = "small_yellow_croaker", YD = "yellow_drum", SO = "red_drum",
            OM = "rainbow_trout", SAAL = "atlantic_salmon")

read_pair_data <- function(metric, code, tissue) {
  if (metric == "mean_expression") {
    path <- file.path(expression_input, "mean", sprintf("LYC_%s.one_to_one.mean_TPM_log2.tsv", code))
    cols <- paste0(c("LYC", code), "_", tissue)
  } else if (metric == "expression_variance") {
    path <- file.path(expression_input, "variance", tissue, sprintf("LYC_%s.%s.one_to_one.PEER.tsv", code, tissue))
    cols <- paste0(c("LYC", code), "_variance_adjusted")
  } else if (metric == "aFC") {
    directory <- if (tissue == "liver") file.path(afc_input, "liver", "all_one_to_one") else file.path(afc_input, "muscle")
    path <- file.path(directory, sprintf("LYC_%s.%s.one_to_one.mean_abs_log2_aFC.tsv", code, tissue))
    cols <- paste0(c("LYC", code), "_mean_abs_log2_aFC")
  } else {
    stopifnot(metric == "lead_SNP_logP")
    path <- file.path(lead_input, sprintf("LYC_%s.all_one_to_one.lead_neglog10p.tsv", code))
    cols <- paste0(c("LYC", code), "_", tissue, "_logp")
  }

  tab <- read_tsv(path, fileEncoding = "UTF-8-BOM")
  stopifnot(all(cols %in% names(tab)))
  x <- tab[[cols[1L]]]
  y <- tab[[cols[2L]]]
  ok <- is.finite(x) & is.finite(y)
  if (metric == "mean_expression") ok <- ok & x <= 15 & y <= 15
  if (metric == "expression_variance") ok <- ok & tab$included_in_correlation == 1L
  stopifnot(!anyNA(ok), sum(ok) >= 3L)
  if (metric=="mean_expression") {
    peer <- read_tsv(file.path(expression_input,"variance",tissue,sprintf("LYC_%s.%s.one_to_one.PEER.tsv",code,tissue)),fileEncoding="UTF-8-BOM")
    j <- match(tab[[1]][ok],peer[[1]])
    stopifnot(!anyNA(j),all(tab[[2]][ok]==peer[[2]][j]))
    for (s in c("LYC",code)) {
      adj <- peer[[paste0(s,"_mean_adjusted")]][j]
      raw <- peer[[paste0(s,"_mean_raw")]][j]
      stopifnot(max(abs(raw-adj))<1e-8,max(abs(adj-tab[[paste0(s,"_",tissue)]][ok]))<1e-8)
    }
  }
  points <- data.frame(x = x[ok], y = y[ok], Tissue = tissue_factor(rep(tissue, sum(ok))))
  list(points = points, path = path)
}

stored_correlation <- function(metric_name, species_code, tissue_name) {
  if (metric_name %in% c("mean_expression", "expression_variance")) {
    key <- if (metric_name == "mean_expression") "mean_expression" else "peer_adjusted_variance"
    d <- subset(expression_stats, code == species_code & tissue == tissue_name & metric == key)
    stopifnot(nrow(d) == 1L)
    return(c(r = d$correlation, n = d$n_retained))
  }
  if (metric_name == "aFC") {
    d <- subset(afc_stats, code == species_code & tissue == tissue_name)
    stopifnot(nrow(d) == 1L)
    return(c(r = d$pearson_r, n = d$n_retained))
  }
  d <- lead_stats[lead_stats$species_code == species_code & lead_stats$tissue == tissue_name, ]
  stopifnot(nrow(d) == 1L)
  c(r = d$pearson_r, n = d$n_pairs)
}

log_probability <- function(test) {
  log_p <- log(2) + pt(-abs(unname(test$statistic)), df = unname(test$parameter), log.p = TRUE)
  if (!is.finite(log_p)) stop("Non-finite log P value for a Pearson correlation.")
  log10_p <- log_p / log(10)
  exponent <- floor(log10_p)
  mantissa <- signif(10^(log10_p - exponent), 3)
  if (mantissa >= 10) {
    mantissa <- 1
    exponent <- exponent + 1
  }
  list(log10_p = log10_p, mantissa = mantissa, exponent = exponent,
       display = sprintf("%.3ge%+d", mantissa, exponent))
}

measure <- list(mean_expression = quote("Mean PEER-adjusted log"[2]*"(TPM + 1)"),
                expression_variance = quote("Variance of PEER-adjusted log"[2]*"(TPM + 1)"),
                aFC = quote("mean |"*log[2]*"(aFC)|"),
                lead_SNP_logP = quote("lead SNP "*-log[10]*"("*italic(P)*")"))

audit <- list()
for (metric in if(id==7) names(measure)[1:2] else names(measure)[3:4]) {
  codes <- c("polyactis","OM","SAAL",if(id==7)"SO")
  for (code in codes) {
    tissues <- if (code == "SO" || (id==9 && code=="polyactis")) "liver" else c("liver", "muscle")
    stem <- paste("scatter", metric, suffix[[code]], sep = "_")
    inputs <- lapply(tissues, function(tissue) read_pair_data(metric, code, tissue))
    points <- do.call(rbind, lapply(inputs, `[[`, "points"))

    stats <- do.call(rbind, lapply(seq_along(tissues), function(i) {
      d <- inputs[[i]]$points
      test <- cor.test(d$x, d$y, method = "pearson", alternative = "two.sided")
      r <- unname(test$estimate)
      n <- nrow(d)
      expected <- stored_correlation(metric, code, tissues[[i]])
      stopifnot(n == expected[["n"]], abs(r - expected[["r"]]) < 1e-10)
      probability <- log_probability(test)
      exponent <- sub("^-", "\u2212", sprintf("%.0f", probability$exponent))
      label <- sprintf('atop(italic(r) == %.3f * "," ~ italic(n) == %d, italic(P) == %.3g %%*%% 10^plain("%s"))',
                       r, n, probability$mantissa, exponent)
      data.frame(figure = stem, metric = metric, target_code = code, tissue = tissues[[i]],
                 Tissue = d$Tissue[[1L]], n = n, pearson_r = r, log10_p = probability$log10_p,
                 p_scientific = probability$display, data_path = inputs[[i]]$path, label = label)
    }))
    audit[[stem]] <- stats
    axis_metric <- measure[[metric]]
    plot <- ggplot(points, aes(x, y)) +
      geom_point(aes(colour = Tissue), size = .28, alpha = .20, shape = 16) +
      geom_text(data = stats, aes(label = label), x = -Inf, y = Inf, parse = TRUE,
                inherit.aes = FALSE, hjust = -.11, vjust = 1.19, size = 2.05) +
      facet_wrap(~Tissue) + scale_colour_manual(values = tissue_colors) +
      scale_x_continuous(breaks = scales::breaks_pretty(n = 4)) +
      scale_y_continuous(breaks = scales::breaks_pretty(n = 4), expand = expansion(mult = c(.035, .36))) +
      labs(x = bquote(italic("L. crocea") ~ .(axis_metric)),
           y = bquote(italic(.(species_names[[code]])) ~ .(axis_metric))) +
      basic + theme(text=element_text(family="Arial"),axis.title=element_text(size=6.3),
        axis.text=element_text(size=5.8),strip.text=element_text(size=6.5),
        panel.spacing.x=grid::unit(2,"mm"),plot.margin=margin(2,4,2,2))
    if(id==7) {
      stat <- if(metric=="mean_expression") "mean" else "variance"
      axis7 <- function(name) bquote(atop(italic(.(name)) ~ .(stat), "PEER-adjusted log"[2]*"(TPM + 1)"))
      plot <- plot + labs(x=axis7("L. crocea"),y=axis7(species_names[[code]])) +
        theme(axis.title=element_text(size=7.2))
    }
    if(code=="SO") plot <- plot_grid(NULL,plot,NULL,nrow=1,rel_widths=c(.215,.57,.215))
    panels[[stem]] <- plot
  }
}
  z <- do.call(rbind,audit)
  stopifnot(nrow(z)==if(id==7)14 else 10)
  list(plots=panels,stats=z,legend=sup_cross_legend(id,tissue_colors),colors=tissue_colors)
}

sup_pi1 <- function(colors) {
  stopifnot(colors[["Liver"]]=="#3C708A",colors[["Muscle"]]=="#824174")
  input_dir <- file.path(ROOT, "data", "evolution","egene","by_comparison")
species <- c(polyactis = "L. polyactis", YD = "N. albiflora",
             OM = "O. mykiss", SAAL = "S. salar")
names_for_files <- c(polyactis = "small_yellow_croaker", YD = "yellow_drum",
                    OM = "rainbow_trout", SAAL = "atlantic_salmon")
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
              fill = colors[[tools::toTitleCase(tissue)]], colour = "white", linewidth = .10) +
    annotate("text", x = .72, y = max(h$counts) * .97,
             label = sprintf('pi[1] == "%.3f"', pi1), parse = TRUE, size = 2.2) +
    scale_x_continuous(breaks = seq(0, 1, .5),
                       expand = expansion(add = c(0, .025))) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 4),
                       expand = expansion(mult = c(0, .075))) +
    labs(title = bquote(.(tools::toTitleCase(tissue)) ~ "·" ~ italic(.(from)) ~ "→" ~ italic(.(target))),
         x = expression("Target gene-level" ~ italic(P) ~ "value"), y = "Number of orthologs") +
    theme_classic(base_size = 8, base_family = "Arial") +
    theme(axis.title = element_text(size = 6.4),
          axis.text = element_text(size = 5.7, colour = "black"),
          axis.title.y = element_text(margin = margin(r = 4)),
          axis.line = element_line(linewidth = .29),
          axis.ticks = element_line(linewidth = .27),
          axis.ticks.length = grid::unit(1, "mm"),
          plot.title = element_text(hjust = .5, size = 6.1, face = "plain", margin = margin(b = 4)),
          plot.title.position = "plot", plot.margin = margin(3, 3, 2, 2))
}

plots <- list()
summary_rows <- list()
for (tissue in c("liver", "muscle")) {
  for (code in names(species)) {
    if(tissue=="muscle" && code=="polyactis") next
    path <- file.path(input_dir, sprintf("LYC_%s.%s.pval_beta.union.txt", code, tissue))
    data <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
    stopifnot(identical(names(data),c(fields,"LYC_is_eGene","target_is_eGene")))
    data <- data[!is.na(data$LYC_gene) & !is.na(data$target_gene) &
      nzchar(trimws(data$LYC_gene)) & nzchar(trimws(data$target_gene)),]
    stopifnot(all(data$LYC_is_eGene %in% 0:1),all(data$target_is_eGene %in% 0:1))
    if (!all(fields %in% names(data)) || !nrow(data) ||
        anyNA(data$LYC_gene) || anyNA(data$target_gene) ||
        anyDuplicated(data$LYC_gene) || anyDuplicated(data$target_gene)) {
      stop(path, ": expected a nonempty table with unique one-to-one ortholog IDs")
    }
    lyc <- validate_p(data$LYC_pval_beta, path, "LYC_pval_beta")
    target <- validate_p(data$target_pval_beta, path, "target_pval_beta")
    lyc_pi1 <- estimate_pi1(lyc)
    target_pi1 <- NA_real_
    other <- species[[code]]

    right <- histogram_plot(lyc, other, "L. crocea", tissue, lyc_pi1)
    stem <- paste("pi1_pval_beta", tissue, names_for_files[[code]], sep = "_")

    plots[[paste(tissue, code, sep = "/")]] <- right
    summary_rows[[length(summary_rows) + 1L]] <- data.frame(
      stem = stem, tissue = tissue, target_species = other, target_code = code,
      LYC_eGenes=sum(data$LYC_is_eGene), other_eGenes=sum(data$target_is_eGene), ortholog_pairs = nrow(data), both_p_available = sum(!is.na(lyc) & !is.na(target)),
      target_p_field = "target_pval_beta", target_p_available = sum(!is.na(target)),
      target_pi1 = target_pi1, lyc_p_field = "LYC_pval_beta", lyc_p_available = sum(!is.na(lyc)),
      lyc_pi1 = lyc_pi1, source = path
    )
  }
}

summary_table <- do.call(rbind, summary_rows)
  stopifnot(nrow(summary_table)==7,
            all(summary_table$lyc_pi1 %between% c(0,1)))
  hist_rows <- summary_table[summary_table$target_code!="YD",]
  fwrite(hist_rows,file.path(SUP_STATS_DIR,"Sup8_pi1.tsv"),sep="\t")
  list(summary=summary_table,plots=plots[c("liver/polyactis","liver/OM","liver/SAAL","muscle/OM","muscle/SAAL")])
}

sup_regional <- function() {
  wd <- setwd(ROOT)
  on.exit(setwd(wd))
d <- "data/evolution/pooled"
v <- list()
for(t in c("liver","muscle")){
 b <- read.delim(paste0("data/evolution/regional/LYC_YD.",t,".tsv"))
 for(g in c("conserved","nonconserved")){
 f <- Sys.glob(paste0("data/mainfig/Fig6/regional_afc/*.",t,".*both_",g,".*"))
 a <- read.delim(f,header=FALSE,col.names=c("LYC_gene","target_gene","x","y"))
 a <- subset(a,is.finite(x)&is.finite(y)&x<=100&y<=100)
 m <- merge(a,b[,c("LYC_gene","target_gene","LYC_logp","target_logp")])
 stopifnot(nrow(m)==nrow(a),!anyNA(m))
 v[[paste(t,g)]] <- m
 }}
  ref <- read.delim(file.path(d,"results.tsv"))
  panels <- audit <- list()
  for(metric in c("aFC","lead")) for(g in c("conserved","nonconserved")) for(t in c("pooled","liver","muscle")){
 m <- if(t=="pooled") rbind(v[[paste("liver",g)]],v[[paste("muscle",g)]]) else v[[paste(t,g)]]
    x <- if(metric=="aFC") m$x else m$LYC_logp
    y <- if(metric=="aFC") m$y else m$target_logp
    h <- cor.test(x,y,method="pearson")
    lp <- (log(2)+pt(-abs(h$statistic),h$parameter,log.p=TRUE))/log(10)
    r <- unname(h$estimate)
    z <- ref[ref$metric==metric & ref$g==g & ref$t==t,]
    stopifnot(nrow(z)==1,z$n==length(x),abs(z$r-r)<1e-10)
    key <- paste(metric,t,g,sep="_")
    audit[[key]] <- data.frame(figure=key,metric=metric,tissue=t,region=g,n=length(x),genes=z$genes,pearson_r=r,log10_p=unname(lp))
    col <- sup_region_colors[[tools::toTitleCase(g)]]
    lab <- if(metric=="aFC") quote("mean |"*log[2]*"(aFC)|") else quote("lead SNP "*-log[10]*"("*italic(P)*")")
    label <- sprintf('atop(italic(r)==%.3f*","~italic(n)==%d,italic(P)==%.3g%%*%%10^{%d})',r,length(x),10^(lp-floor(lp)),floor(lp))
    panels[[key]] <- ggplot(data.frame(x,y),aes(x,y))+
      geom_point(size=.36,alpha=.38,color=col)+
      annotate("text",x=-Inf,y=Inf,hjust=-.08,vjust=1.12,size=2.2,label=label,parse=TRUE)+
      scale_y_continuous(expand=expansion(mult=c(.04,.32)))+
      labs(title=paste(tools::toTitleCase(t),tools::toTitleCase(g),sep=" · "),
        x=bquote(italic("L. crocea")~.(lab)),y=bquote(italic("N. albiflora")~.(lab)))+
      theme_sup()+theme(plot.title=element_text(hjust=.5,colour=col,face="bold"))
  }
  list(plots=panels,stats=do.call(rbind,audit),legend=sup_cross_legend(9,sup_region_colors))
}
