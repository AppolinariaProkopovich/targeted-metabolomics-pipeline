# Data provenance and availability

This repository distributes the measurement workbook and six CSV tables published as supplementary material to **Butikova et al., Experimental Eye Research, 275, 111343**, DOI [10.1016/j.exer.2026.111343](https://doi.org/10.1016/j.exer.2026.111343). They were retrieved directly from Elsevier on 7 December 2026 and preserved without modification. Source URLs and SHA-256 checksums are in [data/published/manifest.json](data/published/manifest.json).

The article and its supplementary materials retain their original attribution and source terms. The repository's MIT licence applies to the analysis code; it does not grant a new licence over publisher-distributed material.

Private manuscripts, correspondence, unpublished source measurements, acquisition metadata and local full-analysis outputs are not distributed. Public availability of the supplementary files does not establish public availability of those other materials. Keep local inputs under `data/` or at external paths, private settings in `config/config.R`, and generated study outputs under `results/`.

The `.gitignore` explicitly permits only the verified public files and the figure generated from published Table S7. The published workbook has rounded measurements and simplified injection labels; exact reproduction from raw measurements requires the original input and injection-order metadata.
