#!/usr/bin/env bash
# Draws Figs. 1 and 2 of the PNAS Brief Report and writes Datasets S1 and S2 (run workflow/run_all.sh first).
#
# Usage (from the repository root):
#   export RC_DATA_DIR=/path/to/raw-data  RC_RESULTS_DIR=/path/to/results
#   bash figures/brief_report/make_brief_report.sh
#
# Writes figures/brief_report/fig1.{pdf,png}, fig2.{pdf,png}, source_data/ and datasets/Dataset_S1.xlsx, Dataset_S2.xlsx.
# Each figure is checked for overlapping text and font sizes before it is saved (figures/check_layout.py).
set -eu
REPO="$(cd "$(dirname "$0")/../.." && pwd)"
export PYTHONPATH="$REPO/src${PYTHONPATH:+:$PYTHONPATH}"
PY=${PYTHON:-python}
cd "$REPO/figures/brief_report"
for s in fig1 fig2; do
  echo "== $s"
  "$PY" "$s.py"
done
cd "$REPO"
echo "== datasets"
"$PY" workflow/11_supplemental_tables/07_brief_report_datasets.py
