# Keep study summaries in a separate, local long table.
fig_values <- function(key, size, numeric = TRUE) {
  data <- read.delim("data/figures/values.tsv", colClasses = "character")
  values <- data$value[data$key == key]
  if (length(values) != size || anyNA(values)) stop("Invalid or missing values for ", key)
  if (!numeric) return(values)
  values <- as.numeric(values)
  if (any(!is.finite(values))) stop("Expected numbers for ", key)
  values
}
