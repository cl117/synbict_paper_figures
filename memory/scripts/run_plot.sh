#!/bin/bash
# Draw Figure 2 i/j/k from the saved JSON. Reads nothing but memory/data/, so
# it re-runs in a second without repeating any measurement. The output lands at
# the repository root as figure_memory_row.png/.pdf, which is where
# plot_figure_2_combined.R expects row 4.
set -e
source "$(dirname "$0")/../env.sh"
python "$SCRIPTS/plot_memory_row.py" \
  --real "$DATA/loading_real.json" \
  --synth "$DATA/loading.json" \
  --annotation "$DATA/panel_k" \
  --out "$FIGURE_PREFIX"
