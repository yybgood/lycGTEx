source("figures/common/Fig6_common.R",
       local = TRUE, encoding = "UTF-8")
source(file.path(SCRIPT_DIR, "Fig6def_bars_common.R"), local = TRUE, encoding = "UTF-8")

afc_all <- fig6_read_afc_all()
data_f <- cor_data(afc_all, "code", "pearson_r", "ci_lower", "ci_upper")
data_f <- subset(data_f, !(code=="polyactis" & Tissue=="Muscle"))
stopifnot(nrow(data_f)==7L)
p_fig6l <- fig6_correlation_bar(data_f, "Mean |log₂(aFC)| across cis sites", .004, .45,
                               c(.004, .10, .20, .30, .40), c("0.004", "0.10", "0.20", "0.30", "0.40"),
                               species_codes = c("polyactis", "YD", "OM", "SAAL"))

save(p_fig6l, file = file.path(OBJECT_DIR, "Fig6l.RData"))
