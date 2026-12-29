#!/usr/bin/env Rscript
library(mashr)
library(data.table)
args <- commandArgs(TRUE)
if (length(args) != 4) stop("Usage: 02_fit_mash.R strong.tsv random.tsv dropna out")
stopifnot(args[3] %in% c("0", "1"))
out <- args[4]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(9823)

read_z <- function(path, drop = FALSE) {
  x <- if (grepl("\\.rds$", path, TRUE)) readRDS(path) else fread(path)
  x <- as.data.frame(x)
  names(x) <- tolower(names(x))
  names(x)[names(x) == "spleen"] <- "splenic"
  id <- intersect(names(x), c("pair_id", "id"))
  tissues <- c("liver", "muscle", "splenic", "intestine", "kidney", "brain", "skin", "gill")
  stopifnot(length(id) == 1, ncol(x) == 9, all(tissues %in% names(x)))
  rownames(x) <- x[[id]]
  z <- as.matrix(x[tissues])
  stopifnot(is.numeric(z), !any(is.infinite(z)))
  if (drop) z <- z[complete.cases(z), , drop = FALSE]
  stopifnot(nrow(z) > 0, all(rowSums(!is.na(z)) > 0))
  z
}

make_data <- function(z, V = diag(ncol(z))) {
  se <- matrix(1, nrow(z), ncol(z), dimnames = dimnames(z))
  se[is.na(z)] <- 1e6
  z[is.na(z)] <- 0
  # The input is already standardized. Keep the large SE on missing cells.
  mash_set_data(Bhat = z, Shat = se, alpha = 0, V = V)
}

strong <- read_z(args[1], args[3] == "1")
random <- read_z(args[2])
V <- estimate_null_correlation_simple(make_data(random))
dr <- make_data(random, V)
ds <- make_data(strong, V)
U <- cov_ed(ds, cov_pca(ds, 5))
fit <- mash(dr, Ulist = c(U, cov_canonical(dr)), outputlevel = 1)
post <- mash(ds, g = get_fitted_g(fit), fixg = TRUE)
lfsr <- get_lfsr(post)
stopifnot(identical(dim(lfsr), dim(strong)))
dimnames(lfsr) <- dimnames(strong)
save_out <- function(x, name) saveRDS(x, file.path(out, paste0(name, ".RDS")))
save_out(U, "U.ed")
save_out(fit, "m.r")
save_out(post, "m.s_zval")
save_out(lfsr, "lfsr_m.s")
save_out(get_pm(post), "pm_m.s")
save_out(get_psd(post), "psd_m.s")
save_out(get_significant_results(post), "significant_results_m.s")
save_out(get_pairwise_sharing(post), "pairwise_sharing_m.s")
save_out(get_pairwise_sharing(post, factor = 0), "pairwise_sharing_factor0_m.s")
save_out(get_loglik(post), "loglik_m.s")
save_out(get_estimated_pi(post), "estimated_pi_m.s")
