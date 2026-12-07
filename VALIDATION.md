# Validation of the publication update

Checked **7 December 2026** using R **4.5.2**, limma **3.62.2**, vegan **2.6.10**,
ggplot2 **4.0.2**, and tidyverse **2.0.0**.

The complete pipeline was run on the original local peak-area and injection-order
inputs using the published-study settings. Source files were not edited. Published
CSV references were downloaded independently from Elsevier and also matched the
final local revision files byte for byte.

| Reference | Comparison | Result |
| --- | --- | --- |
| Table S5 | Eight contrasts in four scenarios, 32 rows | All sample/feature counts and significant-feature counts match |
| Table S6 | Full THz duration comparison, 920 rows | logFC, 95% CI, test statistics, p-values and BH p-values agree within 6 × 10⁻¹⁴ |
| Table S8 | Nine exact comparisons in four scenarios, 36 rows | Exact p-values, BH corrections and label-allocation counts match; F and R² agree within 1.1 × 10⁻¹⁴ |

Reproduce the comparison after a full original-data run:

```bash
./run.sh config/config.R
Rscript scripts/compare_study_results.R results/tables
```

The publisher's measurement workbook has rounded values and simplified sample
labels. It is included for inspection but cannot replace the original full-precision
matrix and acquisition metadata in this exact comparison.

Automated checks also verify all seven publisher-file checksums, BH calculations
within scenarios, consistency of S5 with S6, S7 sample identities and control-relative
scaling, an independent comparison of the exact-test statistic with vegan, and
rejection of malformed peak tables or incomplete injection metadata.

The README figure is generated exclusively from published Table S7. CI runs the
public-data checks and figure generation; it does not have the original private
acquisition metadata and therefore does not rerun the full raw-data analysis.
