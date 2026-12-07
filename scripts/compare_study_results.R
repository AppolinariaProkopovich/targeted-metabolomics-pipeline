#!/usr/bin/env Rscript
# Compare a full original-data run to published S5/S6/S8, without modifying data.
args <- commandArgs(trailingOnly = TRUE)
output <- if (length(args)) args[1] else "results/tables"
map <- c(original_samples_rescue = "original_28_rescue", all_samples_rescue = "all_30_rescue",
         original_samples_strict = "original_28_strict", all_samples_strict = "all_30_strict")
files <- list(c("sensitivity_counts.csv", "Table_S5_sensitivity_counts.csv"),
              c("direct_THz45_vs_THz10.csv", "Table_S6_direct_THz45_vs_THz10.csv"),
              c("sensitivity_PERMANOVA_exact.csv", "Table_S8_pairwise_PERMANOVA.csv"))
for (pair in files) {
  x <- read.csv(file.path(output, pair[1]), check.names = FALSE)
  y <- read.csv(file.path("data/published", pair[2]), check.names = FALSE)
  x$Scenario <- unname(map[x$Scenario])
  keys <- c("Scenario", "Contrast")
  if ("Metabolite" %in% names(x)) keys <- c(keys, "Metabolite")
  key <- function(z) do.call(paste, z[keys])
  stopifnot(!anyDuplicated(key(x)), !anyDuplicated(key(y)))
  idx <- match(key(x), key(y))
  stopifnot(!anyNA(idx), nrow(x) == nrow(y))
  if ("Significant" %in% names(x)) stopifnot(all(x$Significant == y$FDR05[idx]))
  columns <- intersect(names(x)[vapply(x, is.numeric, logical(1))], names(y))
  for (column in columns) {
    delta <- max(abs(x[[column]] - y[[column]][idx]))
    stopifnot(is.finite(delta), delta < 1e-8)
    cat(pair[1], column, "max difference:", format(delta, scientific = TRUE), "\n")
  }
  cat("Matched", nrow(x), "rows to", pair[2], "\n")
}
