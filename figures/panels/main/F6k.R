source("figures/common/Fig6_common.R",
       local = TRUE, encoding = "UTF-8")
source(file.path(SCRIPT_DIR, "Fig6def_bars_common.R"), local = TRUE, encoding = "UTF-8")

expr <- fig6_summary("correlations.tsv")
stopifnot(nrow(expr) == 18L)
data_e <- cor_data(subset(expr, metric == "peer_adjusted_variance"), "code", "correlation", "ci_lower", "ci_upper")
p_fig6k <- fig6_correlation_bar(data_e, "PEER-adj. var. of log₂(TPM + 1)", .25, .99,
                               c(.25, .40, .55, .70, .85), c("0.25", "0.40", "0.55", "0.70", "0.85"))

save(p_fig6k, file = file.path(OBJECT_DIR, "Fig6k.RData"))
