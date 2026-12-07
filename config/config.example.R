# Public example configuration.
# Copy this file to config/config.R and adapt it locally.
# config/config.R is ignored by git; keep study-specific settings there locally.
# Relative paths are resolved from the repository root, not this config file.

data_file <- "data/raw_peak_areas.csv"
batch_file <- "data/injection_order.csv"
# Preferred injection-order CSV: header sample,injection (one row per injection).
# The original headerless instrument export is also supported; see docs/INPUTS.md.
raw_skip <- 1
metabolite_id_column <- "Molecule"

figures_dir <- "results/figures"
tables_dir <- "results/tables"

# Study-specific exclusions and manual decisions belong in config/config.R.
excluded_qc_samples <- character(0)
excluded_samples <- character(0)
rescue_metabolites <- character(0)

# Optional named replacements used to reconcile injection-order sample names.
# Example: c("name in batch file" = "name in peak-area table")
batch_name_replacements <- character(0)

# Analysis defaults. Record any deviations when comparing runs.
random_seed <- 42L
loess_span <- 0.75
blank_ratio_threshold <- 3
qc_cv_threshold <- 30
permutations <- 9999L
fdr_threshold <- 0.05
log2_fc_threshold <- 0.58
