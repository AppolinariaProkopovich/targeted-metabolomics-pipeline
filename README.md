# Targeted metabolomics of THz-exposed corneal fibroblasts

[![DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.exer.2026.111343-156d72)](https://doi.org/10.1016/j.exer.2026.111343)
[![Checks](https://github.com/AppolinariaProkopovich/targeted-metabolomics-pipeline/actions/workflows/checks.yml/badge.svg)](https://github.com/AppolinariaProkopovich/targeted-metabolomics-pipeline/actions/workflows/checks.yml)
[![R](https://img.shields.io/badge/R-%E2%89%A54.3-276dc3)](https://www.r-project.org/)
[![Code: MIT](https://img.shields.io/badge/code-MIT-64748b)](LICENSE)

**Analysis code and published supplementary data for:**

> Butikova, E. A., Surovtseva, M. A., Sotnikova, M. A., **Prokopovich, A. K.**, et al.<br>
> **Biological effects of terahertz irradiation on human corneal stromal fibroblasts.**<br>
> *Experimental Eye Research*, **275**, 111343.<br>
> [doi:10.1016/j.exer.2026.111343](https://doi.org/10.1016/j.exer.2026.111343)
>
> Published online **4 December 2026**; assigned to the **February 2027** issue.

This repository contains the targeted LC–MS/MS analysis for the study: instrument-drift correction, quality filtering, multivariate analysis, differential abundance, and the sample-inclusion and filtering sensitivity analyses added during revision. Maintained by [Appolinaria Prokopovich](https://orcid.org/0009-0003-3262-4192), a co-author of the article.

The experiment compares **control, terahertz (THz), and infrared (IR)** exposure, with **10- and 45-minute protocols**. Metabolomics was measured **72 hours after irradiation**. The two exposure durations are not post-irradiation sampling times.

## Published data, ready to explore

The repository includes **real measurements and results downloaded from the article's supplementary files**. Their original bytes, source URLs and SHA-256 checksums are recorded in [the data manifest](data/published/manifest.json).

![Individual metabolite abundances from published Table S7, with previously excluded samples marked by open diamonds](docs/assets/published_results.png)

*Selected metabolites from published Table S7. Each point is one biological sample; open diamonds mark the two samples excluded from the original analysis. Horizontal bars show means of all five samples per group. Values are log2 abundance relative to the Control 10-minute mean. Regenerate with [this script](scripts/plot_published_results.R).*

| File | Contents |
| --- | --- |
| [Measurement workbook](data/published/metabolomics_measurements.xlsx) | 367 analytical features × 79 injections; 28,993 published measurements in long format |
| [Table S3](data/published/Table_S3_excluded_samples.csv) | Two samples excluded from the original analysis |
| [Table S4](data/published/Table_S4_blank_exceptions.csv) | Eleven exceptions to the blank threshold and their QC statistics |
| [Table S5](data/published/Table_S5_sensitivity_counts.csv) | Eight contrasts across four sample/filter scenarios |
| [Table S6](data/published/Table_S6_direct_THz45_vs_THz10.csv) | Full THz duration comparison: effect sizes, 95% CIs and adjusted p-values |
| [Table S7](data/published/Table_S7_individual_abundances.csv) | Twelve metabolites in all 30 biological samples |
| [Table S8](data/published/Table_S8_pairwise_PERMANOVA.csv) | Exact pairwise PERMANOVA with correction across nine comparisons |

The workbook uses simplified injection labels and rounded values. The acquisition-order file and the original full-precision input are not included among these published files. The workbook alone therefore does not reproduce the original QC-LOESS analysis. See [data provenance and formats](data/published/README.md).

## What the sensitivity analysis shows

Numbers below are features with **BH-adjusted p < 0.05**, adjusted within each contrast and scenario (Table S5).

| Analysis | Samples | Features | THz 45 vs Control 45 | THz 45 vs THz 10 |
| --- | ---: | ---: | ---: | ---: |
| Original sample set, retained blank exceptions | 28 | 235 | 7 | 39 |
| All samples, retained blank exceptions | 30 | 235 | 1 | 9 |
| Original sample set, strict blank filtering | 28 | 225 | 7 | 41 |
| All samples, strict blank filtering | 30 | 225 | 1 | 9 |

Statistical support depends on sample inclusion. Returning the two excluded samples changes residual-variance estimates in the shared six-group limma model, including for contrasts between other groups. The strict blank filter alone preserves the seven original THz45–Control45 findings. These results are presented together so the original findings can be assessed alongside their sensitivity checks.

## Run

Requires **R ≥ 4.3**, Bash, and Python ≥ 3.9 for data verification. Install R dependencies once:

```bash
Rscript scripts/install_dependencies.R
```

**Explore and verify the published results** — no private inputs or network access required:

```bash
python3 scripts/verify_published_data.py
Rscript tests/check_analysis.R
Rscript scripts/plot_published_results.R
```

**Run the complete analysis** with authorised original peak-area and injection-order files:

```bash
cp config/study.R config/config.R
# Add data_file and batch_file paths to config/config.R.
./run.sh
```

Alternatively, pass a configuration explicitly: `./run.sh /path/to/config.R`. Relative input/output paths resolve from the repository root. See [input formats](docs/INPUTS.md) and [methods and outputs](docs/METHODS.md).

```mermaid
flowchart LR
    A[Peak areas + injection order] --> B[QC-based LOESS]
    B --> C[Average technical injections]
    C --> D[Blank and QC CV filters]
    D --> E[Log2 transformation]
    E --> F[PCA and PERMANOVA]
    E --> G[Six-group limma model]
    G --> H[Original contrasts + THz duration contrast]
    H --> I[Four sample/filter scenarios]
```

## Reproducibility

The updated pipeline was run on the original local inputs and compared against the publisher's CSVs. All **32 Table S5 counts** matched, the **920 Table S6 rows** agreed to floating-point precision, and all **36 Table S8 exact p-values and BH corrections** matched. Details and software versions are in [VALIDATION.md](VALIDATION.md).

GitHub Actions verifies published files and numerical consistency. Full raw-data reproduction requires the original acquisition metadata. Input validation, QC correction reports, feature-filtering reports, analysis settings and `sessionInfo()` are saved for each complete run.

## Repository map

```text
R/                         processing, validation and revision analyses
config/                    general defaults and published-study settings
data/published/            publisher-distributed measurements and Tables S3–S8
docs/                      methods, formats and figure assets
scripts/                   installation, data verification and figure generation
tests/                     statistical and input-validation checks
results/                   local generated outputs (not versioned)
CITATION.cff               article citation and software attribution
```

## Citation and licence

Use the article DOI above or GitHub's **Cite this repository** button. Full author metadata are in [CITATION.cff](CITATION.cff).

Analysis code is available under the [MIT licence](LICENSE). Published supplementary files retain their original attribution and source terms; the software licence does not relicense those files. See [DATA_POLICY.md](DATA_POLICY.md).
