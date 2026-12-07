# Settings for the published analysis. Source after config.example.R (run.sh
# does this automatically). Supply authorised raw files at the default paths,
# or source this file from a private config and override data_file/batch_file.
# No additional sample-wise normalisation (including PQN) is applied.
excluded_samples <- read.csv("data/published/Table_S3_excluded_samples.csv")$Sample
rescue_metabolites <- read.csv("data/published/Table_S4_blank_exceptions.csv")$Metabolite
excluded_qc_samples <- "QC(12)"
batch_name_replacements <- c("QC(start 2)" = "QC(add)")
loess_span <- 0.75
blank_ratio_threshold <- 3
qc_cv_threshold <- 30
fdr_threshold <- 0.05
log2_fc_threshold <- 0.58
permutations <- 9999L
