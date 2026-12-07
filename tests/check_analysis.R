#!/usr/bin/env Rscript
# Numerical consistency checks on actual published supplementary data.
source("R/validation.R")
source("R/sensitivity_analysis.R")
read_public <- function(name) read.csv(file.path("data/published", name), check.names = FALSE)
s3 <- read_public("Table_S3_excluded_samples.csv")
s5 <- read_public("Table_S5_sensitivity_counts.csv")
s6 <- read_public("Table_S6_direct_THz45_vs_THz10.csv")
s7 <- read_public("Table_S7_individual_abundances.csv")
s7$Previously_excluded <- as.logical(s7$Previously_excluded)
s8 <- read_public("Table_S8_pairwise_PERMANOVA.csv")
stopifnot(nrow(s5) == 32L, nrow(s6) == 920L, nrow(s7) == 360L, nrow(s8) == 36L)
for (scenario in unique(s6$Scenario)) {
  x <- s6[s6$Scenario == scenario, ]
  stopifnot(max(abs(p.adjust(x$P.Value, "BH") - x$adj.P.Val)) < 1e-12,
            all(x$CI.L < x$logFC), all(x$logFC < x$CI.R))
  expected <- s5[s5$Scenario == scenario & s5$Contrast == "THz45_vs_THz10", ]
  stopifnot(nrow(expected) == 1L, sum(x$adj.P.Val < 0.05) == expected$FDR05,
            nrow(x) == expected$N_features)
  p <- s8[s8$Scenario == scenario, ]
  stopifnot(nrow(p) == 9L, max(abs(p.adjust(p$p_value, "BH") - p$BH_across_9_pairs)) < 1e-12)
}
stopifnot(length(unique(s7$Sample)) == 30L, length(unique(s7$Metabolite)) == 12L,
          all(table(s7$Metabolite, s7$Group) == 5L),
          setequal(unique(s7$Sample[s7$Previously_excluded]), s3$Sample))
for (met in unique(s7$Metabolite)) {
  x <- s7[s7$Metabolite == met, ]
  expected <- 2^(x$Log2_abundance - mean(x$Log2_abundance[x$Group == "Control_10min"]))
  stopifnot(max(abs(expected - x$Relative_to_control10_geometric_mean)) < 1e-10)
}

# Independent check of the exact-test F statistic against vegan on real S7 data.
subset <- s7[s7$Group %in% c("THz_45min", "Control_45min"), ]
y <- as.matrix(xtabs(Log2_abundance ~ Metabolite + Sample, subset))
g <- subset$Group[match(colnames(y), subset$Sample)]
exact <- exact_two_group(y, g)
reference <- vegan::adonis2(dist(t(y)) ~ g, permutations = 0)
stopifnot(abs(exact$F_stat - reference$F[1]) < 1e-10,
          abs(exact$R2 - reference$R2[1]) < 1e-10,
          exact$Label_allocations == choose(10, 5),
          exact$p_value == exact_two_group(y[, ncol(y):1], g[ncol(y):1])$p_value)

# Fail clearly on malformed inputs and incomplete metadata, before fitting.
must_fail <- function(expr) stopifnot(inherits(tryCatch({force(expr); NULL}, error = identity), "error"))
good <- data.frame(Molecule = c("a", "b"), QC1 = c(1, 2), sample1 = c(2, 4))
validate_peak_table(good, "Molecule")
bad <- good; bad$Molecule[2] <- "a"; must_fail(validate_peak_table(bad, "Molecule"))
bad <- good; bad$sample1[1] <- NA_real_; must_fail(validate_peak_table(bad, "Molecule"))
bad <- good; bad$sample1[1] <- -1; must_fail(validate_peak_table(bad, "Molecule"))
bad <- good; names(bad)[3] <- "QC1"; must_fail(validate_peak_table(bad, "Molecule"))
order <- setNames(1:6, c(paste0("QC", 1:5), "sample1"))
validate_injection_order(order, names(order), paste0("QC", 1:5))
must_fail(validate_injection_order(order, c(names(order), "missing"), paste0("QC", 1:5)))
must_fail(validate_injection_order(order, names(order), c("QC1", "QC2")))
cat("Passed: published BH adjustments, counts, CIs, sample identities, abundance scaling, exact-test statistic and input guards.\n")
