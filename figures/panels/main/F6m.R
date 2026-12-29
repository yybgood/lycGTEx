source("figures/common/Fig6_common.R",
       local = TRUE, encoding = "UTF-8")
source(file.path(SCRIPT_DIR, "Fig6def_bars_common.R"), local = TRUE, encoding = "UTF-8")

logp <- fig6_summary("LYC.lead_neglog10p.correlation_bars.liver_muscle.summary.tsv")
stopifnot(nrow(logp) == 8L)
data_g <- cor_data(logp, "species_code", "pearson_r", "r_minus_sd", "r_plus_sd")
data_g <- subset(data_g, !(code=="polyactis" & Tissue=="Muscle"))
stopifnot(nrow(data_g)==7L)
p_fig6m <- fig6_correlation_bar(data_g, "Lead SNP −log₁₀(P)", .03, .27,
                               c(.03, .08, .13, .18, .23), c("0.03", "0.08", "0.13", "0.18", "0.23"),
                               species_codes = c("polyactis", "YD", "OM", "SAAL"))

save(p_fig6m, file = file.path(OBJECT_DIR, "Fig6m.RData"))
