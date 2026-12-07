# Generated results

The full pipeline writes PDF figures to `results/figures/` and CSV tables, analysis settings and R session details to `results/tables/` by default. Configuration can override these paths. These local outputs are not versioned; they may contain unpublished measurements or metadata.

Publisher-distributed results are stored separately under `data/published/`. The README figure uses only published Table S7 and is regenerated with `Rscript scripts/plot_published_results.R`.
