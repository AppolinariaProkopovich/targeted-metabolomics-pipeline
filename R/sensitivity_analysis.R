# Revision analyses underlying Supplementary Tables S5, S6 and S8.
# Adapted from the November 2026 local revision and independently checked against
# the CSV files distributed with doi:10.1016/j.exer.2026.111343.

exact_two_group <- function(y, groups) {
  x <- t(y)
  n <- nrow(x)
  n1 <- sum(groups == unique(groups)[1])
  if (length(unique(groups)) != 2L || n1 < 2L || n - n1 < 2L) stop("Two replicated groups are required.")
  if (choose(n, n1) > 1e6) stop("Exact PERMANOVA is limited to 1,000,000 label allocations.")
  centered <- sweep(x, 2, colMeans(x), "-")
  total <- sum(centered^2)
  if (total <= 0) stop("PERMANOVA requires non-zero total variation.")
  between <- function(ix) sum(colMeans(centered[ix, , drop = FALSE])^2) * n1 * n / (n - n1)
  observed <- between(which(groups == unique(groups)[1]))
  permuted <- apply(combn(n, n1), 2, between)
  data.frame(R2 = observed / total, F_stat = observed / ((total - observed) / (n - 2)),
             p_value = mean(permuted >= observed - max(1e-10, abs(observed) * 1e-12)),
             Label_allocations = length(permuted))
}

run_sensitivity <- function(corrected, sample_groups, excluded_samples, excluded_qc,
                            rescue, output_dir, blank_threshold = 3, cv_threshold = 30,
                            fdr = 0.05) {
  group_levels <- c("Control_10min", "Control_45min", "THz_10min", "THz_45min", "IR_10min", "IR_45min")
  bio <- names(sample_groups)[sample_groups %in% group_levels]
  qc <- setdiff(names(sample_groups)[sample_groups == "QC"], excluded_qc)
  blank <- names(sample_groups)[sample_groups == "Blank"]
  snr <- rowMeans(corrected[, bio, drop = FALSE]) / (rowMeans(corrected[, blank, drop = FALSE]) + 1e-20)
  cv <- apply(corrected[, qc, drop = FALSE], 1, sd) / rowMeans(corrected[, qc, drop = FALSE]) * 100
  original <- rownames(corrected)[(snr > blank_threshold | rownames(corrected) %in% rescue) & is.finite(cv) & cv < cv_threshold]
  strict <- rownames(corrected)[snr > blank_threshold & is.finite(cv) & cv < cv_threshold]
  if (length(strict) < 2L) stop("Sensitivity analysis needs at least two strictly filtered metabolites.")
  y <- as.matrix(corrected[original, bio, drop = FALSE])
  y[y == 0] <- min(y[y > 0]) / 2
  y <- log2(y)
  # Names describe the operations; sample and feature counts are recorded below.
  scenarios <- list(
    original_samples_rescue = list(samples = setdiff(bio, excluded_samples), features = original),
    all_samples_rescue = list(samples = bio, features = original),
    original_samples_strict = list(samples = setdiff(bio, excluded_samples), features = strict),
    all_samples_strict = list(samples = bio, features = strict))
  pairs <- list(
    THz10_vs_Ctrl10 = c("THz_10min", "Control_10min"),
    THz45_vs_Ctrl45 = c("THz_45min", "Control_45min"),
    IR10_vs_Ctrl10 = c("IR_10min", "Control_10min"),
    IR45_vs_Ctrl45 = c("IR_45min", "Control_45min"),
    THz_vs_IR_10 = c("THz_10min", "IR_10min"),
    THz_vs_IR_45 = c("THz_45min", "IR_45min"),
    Time_in_Control = c("Control_45min", "Control_10min"),
    THz45_vs_THz10 = c("THz_45min", "THz_10min"),
    IR45_vs_IR10 = c("IR_45min", "IR_10min"))
  counts <- direct <- pairwise <- list()
  for (scenario in names(scenarios)) {
    sc <- scenarios[[scenario]]
    current <- y[sc$features, sc$samples, drop = FALSE]
    groups <- factor(sample_groups[sc$samples], levels = group_levels)
    validate_groups(groups)
    design <- model.matrix(~ 0 + groups)
    colnames(design) <- group_levels
    contrasts <- limma::makeContrasts(
      THz10_vs_Ctrl10 = THz_10min - Control_10min,
      THz45_vs_Ctrl45 = THz_45min - Control_45min,
      IR10_vs_Ctrl10 = IR_10min - Control_10min,
      IR45_vs_Ctrl45 = IR_45min - Control_45min,
      THz_vs_IR_10 = THz_10min - IR_10min,
      THz_vs_IR_45 = THz_45min - IR_45min,
      Time_in_Control = Control_45min - Control_10min,
      THz45_vs_THz10 = THz_45min - THz_10min, levels = design)
    fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(current, design), contrasts))
    for (contrast in colnames(contrasts)) {
      tt <- limma::topTable(fit, coef = contrast, number = Inf, sort.by = "none", confint = 0.95, adjust.method = "BH")
      counts[[paste(scenario, contrast)]] <- data.frame(
        Scenario = scenario, Contrast = contrast, N_samples = ncol(current), N_features = nrow(current),
        Significant = sum(tt$adj.P.Val < fdr))
      if (contrast == "THz45_vs_THz10") direct[[scenario]] <- data.frame(
        Scenario = scenario, Metabolite = rownames(tt), Contrast = contrast, tt, row.names = NULL)
    }
    pp <- do.call(rbind, lapply(names(pairs), function(contrast) {
      use <- as.character(groups) %in% pairs[[contrast]]
      data.frame(Scenario = scenario, Contrast = contrast,
                 exact_two_group(current[, use, drop = FALSE], as.character(groups[use])))
    }))
    pp$BH_across_9_pairs <- p.adjust(pp$p_value, "BH")
    pairwise[[scenario]] <- pp
  }
  write.csv(do.call(rbind, counts), file.path(output_dir, "sensitivity_counts.csv"), row.names = FALSE)
  write.csv(do.call(rbind, direct), file.path(output_dir, "direct_THz45_vs_THz10.csv"), row.names = FALSE)
  write.csv(do.call(rbind, pairwise), file.path(output_dir, "sensitivity_PERMANOVA_exact.csv"), row.names = FALSE)
}
