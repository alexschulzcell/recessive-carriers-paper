#!/usr/bin/env bash
# Draws all figures of the paper from the workflow results (run workflow/run_all.sh first).
#
# Usage (from the repository root):
#   export RC_DATA_DIR=/path/to/raw-data  RC_RESULTS_DIR=/path/to/results
#   bash figures/make_figures.sh
#
# Writes figures/main/fig1-6.{pdf,png}, figures/supplemental/figS1-S6.{pdf,png} and the values shown in each figure to
# figures/source_data/. Each figure is checked for overlapping text and font sizes before it is saved (check_layout.py).
set -eu
REPO="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO/figures"
export PYTHONPATH="$REPO/src${PYTHONPATH:+:$PYTHONPATH}"
PY=${PYTHON:-python}
for s in fig1 fig2 fig3 fig4 fig5 fig6 figS1 figS2 figS3 figS4_S6 figS5; do
  echo "== $s"
  "$PY" "$s.py"
done
