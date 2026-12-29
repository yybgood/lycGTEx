# Usage: Rscript --vanilla figures/run.R F1 ED9 S10
args <- commandArgs(trailingOnly = TRUE)
ids <- c(paste0("F", 1:6), paste0("ED", 1:10), paste0("S", 1:10))
stopifnot(file.exists("figures/run.R"))
if (!length(args) || identical(args, "--list")) {
  cat(ids, "\n")
  quit()
}
if (args[1] != "--worker") {
  todo <- if (identical(args, "all")) ids else unique(args)
  if (!all(todo %in% ids)) stop("Invalid figure. Use --list for valid IDs.")
  exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  for (id in todo) {
    message("Generating ", id)
    status <- system2(exe, c("--vanilla", "figures/run.R", "--worker", id))
    if (status != 0L) stop("Failed to generate ", id)
  }
  quit()
}

id <- args[2]
stopifnot(length(args) == 2L, id %in% ids)
if (!l10n_info()[["UTF-8"]] && .Platform$OS.type == "windows") Sys.setlocale("LC_CTYPE", ".UTF-8")
if (!l10n_info()[["UTF-8"]]) stop("Use a UTF-8 locale")
options(encoding = "UTF-8")
for (dir in c("mainfig", "extfig", "figure_objects", "panels", "supfig"))
  dir.create(file.path("fig", dir), showWarnings = FALSE, recursive = TRUE)
if (startsWith(id, "S")) {
  n <- as.integer(sub("S", "", id))
  group <- if (n <= 6) "S1_6.R" else "S7_10.R"
  source("figures/common/supplementary.R")
  source(file.path("figures/panels/supplementary", group))
  source(file.path("figures/assemble", group))
  get(paste0("generate_sup", n))()
  if (n <= 6) sup_write_stats()
} else {
  options(figures.panels = Sys.getenv("FIGURES_ASSEMBLE_ONLY") != "1")
  source(file.path("figures/assemble", paste0(id, ".R")))
}
