# Maintaining the public repository

This project is already published at https://github.com/AppolinariaProkopovich/targeted-metabolomics-pipeline.

Before publishing an update, run:

```bash
python3 scripts/verify_published_data.py
Rscript tests/check_analysis.R
git diff --check
git status --short
```

Stage intended code, documentation and verified public supplementary files explicitly. Keep local configuration, unpublished data and manuscripts out of commits. Preserve the existing history and push an ordinary commit.

If the publisher updates a supplement, record its source and checksum in `data/published/manifest.json`, rerun the consistency checks and document the change in `CHANGELOG.md`. Do not silently overwrite published data with a local analysis output. Code is licensed under MIT; supplementary source terms are described in `DATA_POLICY.md`.
