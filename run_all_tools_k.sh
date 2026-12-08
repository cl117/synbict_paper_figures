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
# Step 4: plot_figure_2_combined.R               -> figure_2_combined_k<SEED_SIZE>.png + caption.tex
#                                                  + ..._loading.png + caption_loading.tex
#         uses synbict_summary.csv (SYNBICT output), OUT_CSV, BLAST_PROKKA_CSV,
#         and memory/data/*.json, from which it draws row 4 (panels i j k).
#         Set DRAW_MEMORY=0 for the a-h figure as it was before.
#
# FROM_STEP (default 1) starts at a later step, e.g. FROM_STEP=3 to run only Prokka and the figure.
#
# Environment overrides: PYTHON (default python3), RSCRIPT (default Rscript; e.g.
# ~/miniconda3/envs/synbict_r/bin/Rscript), SYNBICT_CSV (default synbict_summary.csv),
# BLAST_PROKKA_CSV (default addgene_blast_prokka_all_1166_v2.csv), DRAW_MEMORY
# (default 1), FIG_TEXT (none by default: the grey prose goes to caption.tex
# instead of into the figure; FIG_TEXT=all keeps it in), CAPTION_OUT
# (default caption.tex), LOAD_OUT and LOAD_CAPTION_OUT (the loading figure
# and its caption; by default the main names with _loading). Steps 3 and 4 need the
# synbict_conda env for Prokka: set PYTHON to ~/miniconda3/envs/synbict_conda/bin/python.
# Step 4 needs R with jsonlite, to read memory/data/*.json for row 4.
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
  FIG_OUT="figure_2_combined_k${SEED_SIZE}.png"
  echo "== Step 4: figures (SYNBICT: ${SYNBICT_CSV}, all tools: ${CSV_OUT}, BLASTN+Prokka: ${BLAST_PROKKA_CSV}, memory: memory/data) -> ${FIG_OUT} + loading figure"
  "$RSCRIPT" plot_figure_2_combined.R "$SYNBICT_CSV" "$CSV_OUT" "$FIG_OUT" "$BLAST_PROKKA_CSV"
fi
