#!/usr/bin/env bash
# Run from the repository root. Stop immediately if any stage fails.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
python scripts/00_download.py
python scripts/01_prepare.py
Rscript scripts/02_discovery.R
Rscript scripts/03_portal_sensitivity.R
Rscript scripts/04_pathways.R
Rscript scripts/05_survival.R
Rscript scripts/06_validation.R
python scripts/06_context.py
python scripts/07_figures.py
python scripts/08_check_results.py
