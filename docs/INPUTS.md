# Input formats and configuration

Run the published-data checks and figure without private inputs using the commands
in the main README. This page describes the complete original-data pipeline.

## Peak-area matrix

CSV with a `Molecule` identifier column and one numeric column per injection.
The original instrument export has one metadata row before its header, so
`raw_skip <- 1` is the default. Set `raw_skip <- 0` for a normal CSV.
Set `metabolite_id_column` if your identifier column has another name.

Feature identifiers and trimmed injection names must be unique. Values must be
finite and non-negative; resolve missing/non-numeric values before running.
Zeros are replaced by half the smallest positive signal before log2 transforms.

The current workflow implements this six-group study design:

| Injection name | Meaning |
| --- | --- |
| `10-min-THz-1(1)` | THz, 10-minute protocol, sample 1, technical injection 1 |
| `10-min-THz-1(2)` | Same biological sample, second technical injection |
| `45-min-IR-3(1)` | IR, 45-minute protocol, sample 3, injection 1 |
| `10-min-control-2(1)` | Control for the 10-minute protocol |
| `45-min-control-1(1)` | Control for the 45-minute protocol; legacy `45min-control` is also recognised |
| `QC(0)` | QC injection; all QC names begin with uppercase `QC` |
| `blank-1` | Blank injection; all blank names begin with lowercase `blank` |

Suffixes such as `(1)` are removed only when averaging biological technical
injections. `excluded_samples` must use biological IDs without those suffixes.
At least three remaining biological samples in each of the six groups, five
non-excluded QC injections, and one blank are required. The exact pairwise
permutation routine is intended for small groups (at most one million allocations).

This is a study-specific analysis. Different experimental designs require changes
to grouping, contrasts and metadata, not just renamed files.

## Injection order

Preferred CSV format:

```csv
sample,injection
QC(0),1
10-min-THz-1(1),2
```

This illustrates the schema only; supply the actual acquisition sequence. Positions
must be unique positive numbers. All non-blank injections must match the peak-area
matrix. QC injections should bracket the sequence; values outside the fitted QC
range can remain unchanged and are reported in `qc_drift_summary.csv`.

The original headerless instrument export is also supported. The first column is
filtered to HILIC entries, excluding empty rows and `ACN`/`THz-C5` prefixes; the
legacy `C5-`/`THz-` prefixes and date suffixes are removed before matching. The
analysis reproduces that historical HILIC-based mapping. Named replacements in
`batch_name_replacements` reconcile any remaining identifiers. The published
measurement workbook does not supply this acquisition order.

## Configuration

`./run.sh` loads `config/config.example.R`, followed by `config/config.R` if
present. `./run.sh /path/to/config.R` or `METABOLOMICS_CONFIG=/path/to/config.R`
selects another file. An explicitly requested missing configuration is an error.
The runner works from any directory; relative input/output paths resolve from
the repository root. R configuration files are executable code and should be trusted.

For the published analysis, copy `config/study.R` to `config/config.R` and add:

```r
data_file <- "/path/to/original_peak_areas.csv"
batch_file <- "/path/to/original_injection_order.csv"
```

`config/study.R` reads sample exclusions and blank exceptions from published S3/S4,
sets the original `QC(12)` exclusion and the `QC(start 2)` → `QC(add)` replacement.
Changing these choices changes the analysis. General defaults in
`config/config.example.R` contain no exclusions or rescued features.

Private configuration and full-analysis outputs are ignored by git. The public
measurement workbook and supplementary tables remain unchanged by analysis runs.
