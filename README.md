# Reproducing SYNBICT Figure 2 (figure_2_combined_k11.png)

Only the inputs and scripts needed to regenerate the combined Figure 2 are here. Everything else stays in `SYNBICT_experiment_and_analysis`.

## Contents

| Path | What it is |
|---|---|
| `run_all_tools_k.sh` | Driver: runs steps 1–4 (`FROM_STEP` to start later) |
| `test_synbict_all_tools_new_parameter.py` | Step 1: BLASTN, BWA, minimap2 on the 1,166 plasmids (seed 11) → `combined_all_tools_results_part_store_k11.json` |
| `all_tools_json_to_csv.py` | Step 2: JSON → `all_tools_results_part_store_k11.csv` |
| `run_blast_prokka_1166.py` | Step 3: BLASTN similar + Prokka (all) on the 1,166 plasmids → `addgene_blast_prokka_all_1166_v2.csv` (resumes from an existing CSV) |
| `plot_figure_2_combined.R` | Step 4: Figure 2 → `figure_2_combined_k11.png` |
| `synbict_summary.csv` | SYNBICT (FlashText) results per plasmid, input to step 4 |
| `addgene_summary.csv` | Original BLASTN exact/similar rows used by Figure 2 rows 1 and 3 (megablast-era data), input to step 4 |
| `data/addfull_sampled_100/` | 1,166 input SBOL files |
| `data/jet_libs/` | 10 feature libraries (SBOL) |

## External dependencies (not copied)

- **SYNBICT source** (`sequences_to_features` package and bundled `prokka-1.14.6/`). Default location `../SYNBICT`; set `SYNBICT_DIR` to override. Use the `part-store` branch, commit `4e07c9c` or later.
- **Conda env `synbict_conda`** (from `SYNBICT/environment.yml`) for steps 1–3. It must have `packaging<22`; `sbol2` 1.4.1 fails in similar mode with packaging 22+.
- **Conda env `synbict_r`** (R 4.5.3, with dplyr, ggplot2, tidyr, cowplot) for step 4.
- The scripts prepend `~/miniconda3/bin` to `PATH` (step 1). Adjust this if your conda layout differs.

## Run

```bash
cd synbict_paper_figures
PYTHON=~/miniconda3/envs/synbict_conda/bin/python \
RSCRIPT=~/miniconda3/envs/synbict_r/bin/Rscript \
./run_all_tools_k.sh 11
```

- Step 1 builds the part-store index in this folder (`test_part_store.*`), then aligns all 1,166 plasmids.
- Step 3 is the slow step: about 1 hour for 1,166 plasmids (≈3 s each).
- Output: `figure_2_combined_k11.png` (in this folder).

## Notes

- The output will not match the committed k11 files exactly if the BLASTN/BWA/minimap2 versions or the `packaging` version differ. In the test run, similar-mode results matched the k11 reference on 20/20 plasmids once `packaging<22` was in place.
- `synbict_summary.csv` is the committed copy. It was produced from `combined_exact_similar_combo_results_4_26.json`, which is not included here.
