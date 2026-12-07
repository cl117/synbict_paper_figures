# Reproducing SYNBICT Figure 2 (figure_2_combined_k11.png)

Only the inputs and scripts needed to regenerate the combined Figure 2 are here. Everything else stays in `SYNBICT_experiment_and_analysis`.

## Inputs to the figure

Everything the figure is drawn from is in this repository. Nothing else is read
at plot time.

**Step 4 (`plot_figure_2_combined.R`) reads five files:**

| file | panels | what it holds |
|---|---|---|
| `synbict_summary.csv` | a b c, d e | FlashText (SYNBICT 1), 1,166 plasmids x 1 method |
| `all_tools_results_part_store_k11.csv` | a b c, d e | BWA + Minimap2 + BLASTN, seed 11, 1,166 x 6 methods |
| `addgene_summary.csv` | a b c, d e, f g h | BLASTN exact/similar/+Prokka, megablast era, 5,829 x 3 |
| `addgene_blast_prokka_all_1166_v2.csv` | f g h | BLASTN similar + Prokka; **overrides** the `blast_similar_prokka_all` rows above |
| `figure_memory_row.png` | i j k | the whole memory row, already rendered |

The fourth is an override, not an addition: without it the R script falls back
to `addgene_summary.csv`'s own Prokka rows, which are a different run (median
13 annotations / 67% coverage against the committed figure's 10 / 65%), so the
f/g/h panels would come out wrong rather than missing.

**The memory row (`memory/scripts/run_plot.sh`) reads 42 JSON files:**

| file | panels | what it holds |
|---|---|---|
| `memory/data/loading_real.json` | i j, filled markers | loading sweep over real jet subsets, 100-4,889 parts |
| `memory/data/loading.json` | i j, open markers | loading sweep over the replicated library, 100-30,000 parts |
| `memory/data/panel_k/*.json` (40) | k | peak memory, 8 plasmids x 5 configs; 32 are drawn, the 8 Prokka runs are not |

Verified: with `V2_ROOT` and `V1_ROOT` pointed at nonexistent paths and a clean
environment, `memory/scripts/run_plot.sh` still reproduces
`figure_memory_row.png` byte for byte. A Python audit hook over the run shows
43 files opened, all of them inside this repository.

Not inputs to plotting, only to **re-measuring**: the SBOL and FASTA listed in
`data/jet_libs/FILES.txt` and `data/cello_sequences/FILES.txt`, plus the two
SYNBICT checkouts. See `memory/README.md` and `memory/scripts/check_inputs.sh`.

## Contents

| Path | What it is |
|---|---|
| `run_all_tools_k.sh` | Driver: runs steps 1–4 (`FROM_STEP` to start later) |
| `test_synbict_all_tools_new_parameter.py` | Step 1: BLASTN, BWA, minimap2 on the 1,166 plasmids (seed 11) → `combined_all_tools_results_part_store_k11.json` |
| `all_tools_json_to_csv.py` | Step 2: JSON → `all_tools_results_part_store_k11.csv` |
| `run_blast_prokka_1166.py` | Step 3: BLASTN similar + Prokka (all) on the 1,166 plasmids → `addgene_blast_prokka_all_1166_v2.csv` (resumes from an existing CSV) |
| `plot_figure_2_combined.R` | Step 4: Figure 2 → `figure_2_combined_k11.png` |
| `figure_memory_row.png` | Row 4 (panels i j k); drawn by `memory/scripts/run_plot.sh`, composited in by step 4 |
| `memory/` | The loading and annotation-memory experiments behind row 4: scripts, measured JSON, logs. See `memory/README.md` |
| `data/jet_libs/FILES.txt`, `data/cello_sequences/FILES.txt` | What the memory experiments read, and where those files live |
| `synbict_summary.csv` | SYNBICT (FlashText) results per plasmid, input to step 4 |
| `addgene_summary.csv` | Original BLASTN exact/similar rows used by Figure 2 rows 1 and 3 (megablast-era data), input to step 4 |
| `data/addfull_sampled_100/` | 1,166 input SBOL files |
| `data/jet_libs/` | 10 feature libraries (SBOL) |

## External dependencies (not copied)

- **SYNBICT source** (`sequences_to_features` package and bundled `prokka-1.14.6/`). Default location `../SYNBICT`; set `SYNBICT_DIR` to override. Use the `part-store` branch, commit `4e07c9c` or later.
- **Conda env `synbict_conda`** (from `SYNBICT/environment.yml`) for steps 1–3. It must have `packaging<22`; `sbol2` 1.4.1 fails in similar mode with packaging 22+.
- **Conda env `synbict_r`** (R 4.5.3, with dplyr, ggplot2, tidyr, cowplot) for step 4.
  Step 4 also needs **`png`** or **`magick`** to composite row 4; without either it
  warns and builds rows a–h only.
- **The memory row** (`figure_memory_row.png`, panels i j k) now lives here, in
  `memory/`. `memory/scripts/run_plot.sh` draws it from `memory/data/*.json` in
  about a second -- no aligners, no libraries -- and step 4 calls it itself if
  the PNG is missing. Re-measuring the data behind it is a separate job with
  its own inputs; see `memory/README.md` and `memory/scripts/check_inputs.sh`.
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
- Output: `figure_2_combined_k11.png` (in this folder), 16 x 18.9 in at 200 dpi,
  rows a-k.

### The memory row

Row 4 is dropped in as a rendered PNG rather than redrawn in ggplot. It is
4,250 px wide and lands in 3,200 px, so it is downscaled, not stretched; at
that scale its 20 pt panel letters read as 18.8 pt against the figure's 18 pt,
and its 13/10 pt titles and axis labels as 12.2/9.4 pt.

```bash
MEMORY_ROW=none FROM_STEP=4 ./run_all_tools_k.sh 11   # the a-h figure, as before
MEMORY_ROW=other.png FROM_STEP=4 ./run_all_tools_k.sh 11
```

**Caveat.** `NO_SECTION_TITLES=1` drops the grey section line above rows 1-3,
but row 4 carries its own inside the PNG, so the journal variant comes out
inconsistent. Regenerate the PNG without its subtitle first if that variant is
wanted.

## Notes

- The output will not match the committed k11 files exactly if the BLASTN/BWA/minimap2 versions or the `packaging` version differ. In the test run, similar-mode results matched the k11 reference on 20/20 plasmids once `packaging<22` was in place.
- `synbict_summary.csv` is the committed copy. It was produced from `combined_exact_similar_combo_results_4_26.json`, which is not included here.
