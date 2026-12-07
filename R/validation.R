# Input checks and PCA preparation, shared by the pipeline and regression tests.
validate_peak_table <- function(raw, id_column) {
  if (!id_column %in% names(raw)) stop("Missing metabolite identifier column: ", id_column)
  if (anyDuplicated(trimws(names(raw)))) stop("Column names must be unique after trimming whitespace.")
  ids <- raw[[id_column]]
  if (anyNA(ids) || any(!nzchar(trimws(as.character(ids)))) || anyDuplicated(ids)) {
    stop("Metabolite identifiers must be non-empty and unique.")
  }
  values <- raw[setdiff(names(raw), id_column)]
  if (nrow(values) < 2L || ncol(values) < 2L) stop("At least two metabolites and two injections are required.")
  if (any(!nzchar(trimws(names(values)))) || anyDuplicated(trimws(names(values)))) {
    stop("Injection names must be non-empty and unique after trimming whitespace.")
  }
  if (!all(vapply(values, is.numeric, logical(1)))) stop("All peak areas must be numeric.")
  mat <- as.matrix(values)
  if (any(!is.finite(mat)) || any(mat < 0)) stop("Peak areas must be finite and non-negative; resolve missing values first.")
  if (!any(mat > 0)) stop("The peak-area table contains no positive signals.")
  invisible(TRUE)
}

validate_injection_order <- function(order, required_samples, qc_samples) {
  if (anyNA(names(order)) || any(!nzchar(names(order))) || anyDuplicated(names(order))) {
    stop("Injection-order sample names must be non-empty and unique.")
  }
  if (!is.numeric(order) || any(!is.finite(order)) || any(order <= 0) || anyDuplicated(order)) {
    stop("Injection positions must be unique, finite positive numbers.")
  }
  missing <- setdiff(required_samples, names(order))
  if (length(missing)) stop("Missing injection-order entries: ", paste(missing, collapse = ", "))
  if (length(qc_samples) < 5L) stop("LOESS correction requires at least five non-excluded QC injections.")
  invisible(TRUE)
}

validate_groups <- function(groups) {
  expected <- c("Control_10min", "Control_45min", "THz_10min", "THz_45min", "IR_10min", "IR_45min")
  counts <- table(factor(groups, levels = expected))
  if (any(counts < 3L)) {
    stop("At least three biological samples per group are required after exclusions: ",
         paste(names(counts)[counts < 3L], collapse = ", "))
  }
  invisible(TRUE)
}

scaled_pca <- function(log_signals) {
  variable <- apply(log_signals, 1, function(x) is.finite(sd(x)) && sd(x) > 0)
  if (sum(variable) < 2L) stop("PCA requires at least two variable metabolites after filtering.")
  if (any(!variable)) message("PCA: omitting ", sum(!variable), " constant metabolites from this plot.")
  prcomp(t(log_signals[variable, , drop = FALSE]), center = TRUE, scale. = TRUE)
}
