#!/bin/bash
# Draw a standalone copy of panels i/j/k from the saved JSON, as
# memory/figure_memory_row.{png,pdf}. Reads nothing but memory/data/, so it
# re-runs in a second without repeating any measurement.
#
# Figure 2 does not use this. plot_figure_2_combined.R draws the same three
# panels in ggplot from the same JSON, so that the whole figure comes out of
# one script. This script is for looking at the row on its own, and as the
# second implementation that the ggplot one was checked against.
set -e
source "$(dirname "$0")/../env.sh"
python "$SCRIPTS/plot_memory_row.py" \
  --real "$DATA/loading_real.json" \
  --synth "$DATA/loading.json" \
  --annotation "$DATA/panel_k" \
  --out "$FIGURE_PREFIX"
