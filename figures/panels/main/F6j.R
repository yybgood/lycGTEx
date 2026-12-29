source("figures/common/Fig6_common.R",
       local = TRUE, encoding = "UTF-8")
source(file.path(SCRIPT_DIR, "Fig6def_bars_common.R"), local = TRUE, encoding = "UTF-8")

expr <- fig6_summary("correlations.tsv")
stopifnot(nrow(expr) == 18L)
data_d <- cor_data(subset(expr, metric == "mean_expression"), "code", "correlation", "ci_lower", "ci_upper")
p_fig6j <- fig6_correlation_bar(data_d, "Mean PEER-adjusted\nlog₂(TPM + 1)", .55, .96,
                               c(.55, .65, .75, .85, .95), c("0.55", "0.65", "0.75", "0.85", "0.95"))

save(p_fig6j, file = file.path(OBJECT_DIR, "Fig6j.RData"))
