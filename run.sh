#!/usr/bin/env bash
set -euo pipefail
if [[ $# -gt 1 ]]; then
  echo "Usage: $0 [path/to/config.R]" >&2
  exit 2
fi
if [[ $# -eq 1 ]]; then
  export METABOLOMICS_CONFIG="$(realpath -- "$1")"
elif [[ -n "${METABOLOMICS_CONFIG:-}" ]]; then
  export METABOLOMICS_CONFIG="$(realpath -- "$METABOLOMICS_CONFIG")"
fi
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
exec Rscript R/metabolomics_analysis.R
