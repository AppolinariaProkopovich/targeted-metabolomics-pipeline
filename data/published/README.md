# Published supplementary data

**Source:** Butikova et al., *Biological effects of terahertz irradiation on human corneal stromal fibroblasts*. DOI: [10.1016/j.exer.2026.111343](https://doi.org/10.1016/j.exer.2026.111343).

Downloaded from Elsevier on **7 December 2026**. Files retain their original bytes; only filenames are made descriptive. The six CSV files also match the final local revision tables byte for byte. [manifest.json](manifest.json) records every URL, size, row count and SHA-256 checksum.

| Local file | Publisher attachment | Contents |
| --- | --- | --- |
| `metabolomics_measurements.xlsx` | `mmc4.xlsx` | Long table: `Molecule`, `name`, `value`, `group`; 367 features × 79 injections |
| `Table_S3_excluded_samples.csv` | `mmc5.csv` | Two original sample exclusions |
| `Table_S4_blank_exceptions.csv` | `mmc6.csv` | Eleven blank-filter exceptions; ten retained after QC filtering |
| `Table_S5_sensitivity_counts.csv` | `mmc7.csv` | 32 rows: eight contrasts × four scenarios |
| `Table_S6_direct_THz45_vs_THz10.csv` | `mmc8.csv` | 920 rows: full feature-level duration comparison in four scenarios |
| `Table_S7_individual_abundances.csv` | `mmc9.csv` | 360 rows: twelve metabolites × thirty samples |
| `Table_S8_pairwise_PERMANOVA.csv` | `mmc10.csv` | 36 rows: nine contrasts × four scenarios |

[Supplementary methods and table descriptions (DOCX)](https://ars.els-cdn.com/content/image/1-s2.0-S0014483526004999-mmc1.docx) and [published Figure S5 (PDF)](https://ars.els-cdn.com/content/image/1-s2.0-S0014483526004999-mmc3.pdf) are available directly from the publisher. The cellular microscopy supplement (`mmc2.docx`) is outside the scope of this metabolomics repository.

## Interpretation

All metabolomic sampling took place **72 hours after irradiation**. `10` and `45` refer to exposure duration in minutes. Thirty samples comprise six groups of five biological samples; each biological sample had two technical injections. The workbook additionally contains five blanks and fourteen QC injections.

The measurement workbook uses simplified labels (for example `THZ_10.1`) and rounded values. Its row order is not acquisition order. Do not infer the injection sequence or silently substitute these labels for the original sample identifiers. The original acquisition-order metadata are needed for QC-LOESS.

In Tables S5–S8, `original_28_rescue`, `all_30_rescue`, `original_28_strict` and `all_30_strict` describe the original/all-sample sets crossed with the 235-feature/225-feature panels. BH correction is applied within each contrast and scenario for limma, and across nine comparisons within each scenario for PERMANOVA.

Table S7 contains already processed `Log2_abundance`, not raw peak areas. `Relative_to_control10_geometric_mean` equals `2^(Log2_abundance - mean(Control_10min Log2_abundance))` for that metabolite. `Previously_excluded` flags samples omitted from the original 28-sample analysis.

Run `python3 scripts/verify_published_data.py` and `Rscript tests/check_analysis.R` from the repository root to verify the files and their numerical relationships. Source attribution and licensing are described in [DATA_POLICY.md](../../DATA_POLICY.md).
