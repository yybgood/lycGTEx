args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
pairs <- read.delim(args[1], check.names = FALSE)
for (group in c("both", "neither")) {
  d <- subset(pairs, body_group == group & is.finite(LYC_mean) & is.finite(YD_mean))
  if (nrow(d) < 3L) next
  test <- cor.test(d$LYC_mean, d$YD_mean, method = "pearson")
  cat(group, "pairs", nrow(d), "r", test$estimate, "P", test$p.value, "\n")
}
for (field in c("pct_LYC", "pct_YD")) {
  x <- pairs[[field]]
  a <- x[is.finite(x) & pairs$eGene_group %in% "both"]
  b <- x[is.finite(x) & pairs$eGene_group %in% "neither"]
  if (length(a) && length(b)) {
    test <- wilcox.test(a, b, alternative = "two.sided", exact = FALSE)
    cat(field, "both", length(a), "neither", length(b), "W", test$statistic, "P", test$p.value, "\n")
  }
}
