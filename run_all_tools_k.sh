#!/usr/bin/env bash
# Pipeline for the all-tools (BLASTN / BWA / minimap2) results, BLASTN+Prokka, and the paper figure.
#
# Usage: ./run_all_tools_k.sh [SEED_SIZE] [OUT_CSV]
#   SEED_SIZE  seed size for the aligners (default 11)
#   OUT_CSV    all-tools CSV path (default all_tools_results_part_store_k<SEED_SIZE>.csv)
#
# Step 1: test_synbict_all_tools_new_parameter.py -> combined_all_tools_results_part_store_k<SEED_SIZE>.json
# Step 2: all_tools_json_to_csv.py               -> OUT_CSV
# Step 3: run_blast_prokka_1166.py               -> BLAST_PROKKA_CSV (BLASTN similar + Prokka all, 1,166 plasmids;
#         resumes from an existing CSV, so re-runs only do the missing plasmids)
# Step 4: plot_figure_2_combined.R               -> figure_2_combined_k<SEED_SIZE>.png
#         uses synbict_summary.csv (SYNBICT output), OUT_CSV, BLAST_PROKKA_CSV,
#         and MEMORY_ROW -- a rendered PNG of the loading/memory panels, dropped
#         in as row 4 (i j k). memory/scripts/run_plot.sh draws it from
#         memory/data/; step 4 calls that itself if the PNG is not here yet.
#         Set MEMORY_ROW=none for the a-h figure as it was before.
#
# FROM_STEP (default 1) starts at a later step, e.g. FROM_STEP=3 to run only Prokka and the figure.
#
# Environment overrides: PYTHON (default python3), RSCRIPT (default Rscript; e.g.
# ~/miniconda3/envs/synbict_r/bin/Rscript), SYNBICT_CSV (default synbict_summary.csv),
# BLAST_PROKKA_CSV (default addgene_blast_prokka_all_1166_v2.csv) and MEMORY_ROW
# (default figure_memory_row.png). Steps 3 and 4 need the
# synbict_conda env for Prokka: set PYTHON to ~/miniconda3/envs/synbict_conda/bin/python.
# Step 4 needs R with the 'png' or 'magick' package to composite row 4.
set -euo pipefail

cd "$(dirname "$0")"

SEED_SIZE="${1:-11}"
JSON_OUT="combined_all_tools_results_part_store_k${SEED_SIZE}.json"
CSV_OUT="${2:-all_tools_results_part_store_k${SEED_SIZE}.csv}"
PYTHON="${PYTHON:-python3}"
RSCRIPT="${RSCRIPT:-Rscript}"
SYNBICT_CSV="${SYNBICT_CSV:-synbict_summary.csv}"
BLAST_PROKKA_CSV="${BLAST_PROKKA_CSV:-addgene_blast_prokka_all_1166_v2.csv}"
FROM_STEP="${FROM_STEP:-1}"
MEMORY_ROW="${MEMORY_ROW:-figure_memory_row.png}"

if [ "$FROM_STEP" -le 1 ]; then
  echo "== Step 1: aligning (seed size ${SEED_SIZE}) -> ${JSON_OUT}"
  SEED_SIZE="$SEED_SIZE" OUT_FILE="$JSON_OUT" "$PYTHON" test_synbict_all_tools_new_parameter.py
fi

if [ "$FROM_STEP" -le 2 ]; then
  echo "== Step 2: JSON -> CSV -> ${CSV_OUT}"
  "$PYTHON" all_tools_json_to_csv.py "$JSON_OUT" "$CSV_OUT"
fi

if [ "$FROM_STEP" -le 3 ]; then
  echo "== Step 3: BLASTN+Prokka (seed ${SEED_SIZE}) -> ${BLAST_PROKKA_CSV}"
  SEED_SIZE="$SEED_SIZE" OUT_CSV="$BLAST_PROKKA_CSV" "$PYTHON" run_blast_prokka_1166.py
fi

if [ "$FROM_STEP" -le 4 ]; then
  # Row 4 is a rendered PNG, not data. memory/scripts/run_plot.sh draws it from
  # memory/data/*.json alone -- no aligners, no libraries, about a second -- so
  # just draw it if it is not here. Re-measuring it is a separate job; see
  # memory/README.md.
  if [ "$MEMORY_ROW" != "none" ] && [ ! -f "$MEMORY_ROW" ]; then
    if [ -x memory/scripts/run_plot.sh ]; then
      echo "== Step 4: drawing the memory row -> ${MEMORY_ROW}"
      case "$MEMORY_ROW" in /*) _pre="${MEMORY_ROW%.png}";; *) _pre="$PWD/${MEMORY_ROW%.png}";; esac
      FIGURE_PREFIX="$_pre" memory/scripts/run_plot.sh >/dev/null
    else
      echo "== Step 4: no memory row at ${MEMORY_ROW}; building rows a-h only" >&2
    fi
  fi

  FIG_OUT="figure_2_combined_k${SEED_SIZE}.png"
  echo "== Step 4: figure (SYNBICT: ${SYNBICT_CSV}, all tools: ${CSV_OUT}, BLASTN+Prokka: ${BLAST_PROKKA_CSV}, memory row: ${MEMORY_ROW}) -> ${FIG_OUT}"
  MEMORY_ROW="$MEMORY_ROW" \
    "$RSCRIPT" plot_figure_2_combined.R "$SYNBICT_CSV" "$CSV_OUT" "$FIG_OUT" "$BLAST_PROKKA_CSV"
fi
