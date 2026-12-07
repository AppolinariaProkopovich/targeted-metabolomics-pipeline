# Methods and output files

This repository implements the metabolomics component of
[Butikova et al.](https://doi.org/10.1016/j.exer.2026.111343), including the
published revision analyses. It does not analyse the study's cellular assays.

## Processing

1. Load and validate feature-by-injection signals. Diagnostic PCA uses log2 signals
   with centered, unit-variance-scaled features; constant features are omitted
   from the relevant PCA only.
2. Fit per-feature QC LOESS against injection order, span 0.75. Multiply signals
   by `median(QC) / fitted_QC_at_injection`. Blanks are not corrected. Signals with
   missing/non-positive predictions remain unchanged and are recorded in an audit.
3. Average biological technical injections after correction. The initial raw PCA
   separately averages uncorrected injections for diagnosis.
4. Require the biological-signal/blank ratio to exceed 3, with the original
   exceptions from Table S4 when using `config/study.R`. Require QC CV <30%.
5. Apply log2 transformation, replacing zeros with half the minimum positive
   signal. There is no additional sample-wise normalisation or PQN.
6. Fit a six-group limma model without an intercept, followed by contrasts and
   empirical Bayes variance moderation. BH correction is across features within
   each contrast, not across all contrasts. The original seven contrasts and the
   revision THz45–THz10 contrast are retained.

The original model has 28 samples and 235 features. Sensitivity analyses cross
the 28/30-sample sets with the 235/225-feature panels. They use the same log2
floor and preprocessing. Two exclusions came from review of PCA profiles;
the published supplement does not establish an independent technical defect.

PCA after LOESS and before feature filtering uses all 30 biological samples and
367 features. Later PCA plots describe different processing stages. These should
not be interchanged when matching a manuscript figure.

## Multivariate comparisons

Global PERMANOVA uses Euclidean distances on unscaled log2 signals, with treatment,
exposure duration and their interaction; the default is 9,999 permutations.
The historical pipeline also saves a Monte Carlo pairwise output with BH correction.

The revision module enumerates all two-group label allocations for nine comparisons
in each scenario and adjusts the nine exact p-values with BH. These **exact**
outputs are the ones corresponding to published Table S8. Group dispersions and
sample-inclusion sensitivity matter when interpreting whole-profile differences.

## Outputs

| Output under `results/tables/` | Purpose |
| --- | --- |
| `qc_drift_summary.csv` | Per-feature correction status and corrected/eligible injection counts |
| `metabolite_filtering.csv` | Signal/blank ratio, rescue flag, QC CV and retention |
| `limma_*.csv`, `limma_significant.csv` | Original contrasts and filtered significant results |
| `permanova_pairwise.csv` | Historical Monte Carlo comparisons with BH across nine tests |
| `sensitivity_counts.csv` | Eight contrasts × four sample/filter scenarios; compare to S5 |
| `direct_THz45_vs_THz10.csv` | Full revision contrast with 95% CIs; compare to S6 |
| `sensitivity_PERMANOVA_exact.csv` | Exact comparisons in four scenarios; compare to S8 |
| `analysis_settings.R`, `sessionInfo.txt` | Recorded settings and R/package versions |

The sensitivity output names describe the operations (`original_samples_rescue`,
`all_samples_rescue`, `original_samples_strict`, `all_samples_strict`). The
comparison script maps these to the published scenario names containing 28/30.

PDF figures under `results/figures/` include diagnostic PCA, QC drift before/after
correction, a heatmap, dot plot and exploratory lollipop plot. The heatmap/dot plot
use FDR <0.05 and |log2FC| >0.58. The lollipop and pathway-input export use nominal
p <0.05 and must not be interpreted as FDR-significant findings. A run with no
heatmap-eligible features produces an explicit empty-result page.

Pathway exports are input preparation only; this R pipeline does not run
MetaboAnalyst or reproduce its pathway-enrichment analysis.
