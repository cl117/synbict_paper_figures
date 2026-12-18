# Reproducing SYNBICT Figure 2 (figure_2_combined_k11.png)

Only the inputs and scripts needed to regenerate the combined Figure 2 are here. Everything else stays in `SYNBICT_experiment_and_analysis`.

## Inputs to the figure

Everything the figure is drawn from is in this repository. Nothing else is read
at plot time.

**Step 4 (`plot_figure_2_combined.R`) reads four CSVs and 42 JSON files:**

| file | panels | what it holds |
|---|---|---|
| `synbict_summary.csv` | a b c, d e | FlashText (SYNBICT 1), 1,166 plasmids x 1 method |
| `all_tools_results_part_store_k11.csv` | a b c, d e | BWA + Minimap2 + BLASTN, seed 11, 1,166 x 6 methods |
| `addgene_summary.csv` | a b c, d e, f g h | BLASTN exact/similar/+Prokka, megablast era, 5,829 x 3 |
| `addgene_blast_prokka_all_1166_v2.csv` | f g h | BLASTN similar + Prokka; **overrides** the `blast_similar_prokka_all` rows above |
| `memory/data/loading_real.json` | i j, filled markers | loading sweep over real jet subsets, 100-4,889 parts |
| `memory/data/loading.json` | i j, open markers | loading sweep over the replicated library, 100-30,000 parts |
| `memory/data/panel_k/*.json` (40) | k | peak memory, 8 plasmids x 5 configs; 32 are drawn, the 8 Prokka runs are not |

The fourth is an override, not an addition: without it the R script falls back
to `addgene_summary.csv`'s own Prokka rows, which are a different run (median
13 annotations / 67% coverage against the committed figure's 10 / 65%), so the
f/g/h panels would come out wrong rather than missing.

Panels i, j and k are drawn in ggplot from that JSON, not composited from a
rendered image, so the whole figure comes out of one script with one set of
fonts, scales and themes. `memory/scripts/plot_memory_row.py` draws the same
three panels in matplotlib from the same JSON; the two were cross-checked and
agree exactly (33 loading rows identical; panel k means 1506.545 / 87.877 /
133.678 / 151.191 MB from both). That script is kept for a standalone copy of
the row, at `memory/figure_memory_row.png`, and as the second implementation.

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
| `memory/` | Panel f and the loading figure: the loading and annotation-memory experiments and their measured JSON, which step 4 reads. See `memory/README.md` |
| `data/jet_libs/FILES.txt`, `data/cello_sequences/FILES.txt` | What the memory experiments read, and where those files live |
| `synbict_summary.csv` | SYNBICT (FlashText) results per plasmid, input to step 4 |
| `addgene_summary.csv` | Original BLASTN exact/similar rows used by Figure 2 rows 1 and 3 (megablast-era data), input to step 4 |
| `data/addfull_sampled_100/` | 1,166 input SBOL files |
| `data/jet_libs/` | 10 feature libraries (SBOL) |

## External dependencies (not copied)

- **SYNBICT source** (`sequences_to_features` package and bundled `prokka-1.14.6/`). Default location `../SYNBICT`; set `SYNBICT_DIR` to override. Use the `part-store` branch, commit `4e07c9c` or later.
- **Conda env `synbict_conda`** (from `SYNBICT/environment.yml`) for steps 1–3. It must have `packaging<22`; `sbol2` 1.4.1 fails in similar mode with packaging 22+.
- **Conda env `synbict_r`** (R, with dplyr, ggplot2, tidyr, cowplot and
  **jsonlite**) for step 4. Verified on R 4.4.3 / ggplot2 4.0.5. Without the
  memory JSON the script warns and builds panels a–e only.
- **The memory experiments** behind panel f and the loading figure live here, in `memory/`.
  Re-measuring them is a separate job with its own inputs (aligners, the
  SYNBICT checkouts, the part libraries); see `memory/README.md` and
  `memory/scripts/check_inputs.sh`. Plotting needs none of that.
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
- Output, both in this folder, at 200 dpi, about 7 s:
  - `figure_2_combined_k11.png`, 9.75 x 7.9 in, panels a-h (main text)
  - `figure_2_combined_k11_loading.png`, 9 x 5 in, panels a-b (supplement)

  The canvases are narrow on purpose. Type scales with the canvas, so a point
  size is legible in print only if `size * print_width / FIG_W` stays at 8 pt or
  more. At 9.75 in the 12 pt axis text prints at 8.0 pt across the 6.5 in
  `\linewidth` of the ACS manuscript and 8.6 pt in a 7 in `figure*`.

### Row 4

```bash
DRAW_MEMORY=0 FROM_STEP=4 ./run_all_tools_k.sh 11        # the a-e figure, without the memory panel
PROKKA_SPLIT=facet Rscript plot_figure_2_combined.R synbict_summary.csv all_tools_results_part_store_k11.csv figure_2_combined_k11_facet.png addgene_blast_prokka_all_1166_v2.csv   # a-c with facet strips instead of the dashed rule (also rewrites caption.tex; set CAPTION_OUT to keep it)
MEM_DIR=other/data FROM_STEP=4 ./run_all_tools_k.sh 11   # a different set of measurements
```

`MEM_REAL`, `MEM_SYNTH` and `MEM_PANELK` override the three paths
individually.

### Two figures, one run

One `Rscript` call over one set of inputs writes two figures:

| | panels | size | for |
|---|---|---|---|
| `figure_2_combined_k<N>.png` | a-h: boxplots (aligners, then BLASTN+Prokka right of the dashed rule), bar charts, library loading | 9.75 x 7.9 in | a two-column journal figure |
| `figure_2_combined_k<N>_loading.png` | a-b: library loading time and memory | 9 x 5 in | a single-column supplement page |

They were one 11-panel figure until the arithmetic was done. The canvas was
16 in wide, so at a ~7 in journal column a 12 pt axis label printed at about
5 pt. Type scales with the canvas, so a size is only legible if
`size x print_width / FIG_W` stays at 8 pt or more; splitting the loading row
off and narrowing the canvas puts it back. `LOAD_OUT` overrides the second
figure's path.

### Where the words go

By default the figure carries no grey prose: no section lines above the rows,
no panel subtitles, no small print under them. That text is written to
`caption.tex` instead, by the same script, from the same objects the panels are
drawn from -- so the numbers in the caption cannot drift from the numbers in the
plot. `\input{}` it inside the figure environment:

```latex
\begin{figure*}[t]
  \centering
  \includegraphics[width=\textwidth]{figure_2_combined_k11.png}
  \input{caption.tex}
\end{figure*}
```

Each figure gets its own caption file: `caption.tex` and `caption_loading.tex`.
`FIG_TEXT=all` puts the prose back in the figures, for slides or for reading them
on their own; `CAPTION_OUT` and `LOAD_CAPTION_OUT` redirect the two files.

## Notes

- The output will not match the committed k11 files exactly if the BLASTN/BWA/minimap2 versions or the `packaging` version differ. In the test run, similar-mode results matched the k11 reference on 20/20 plasmids once `packaging<22` was in place.
- `synbict_summary.csv` is the committed copy. It was produced from `combined_exact_similar_combo_results_4_26.json`, which is not included here.

## SeqImprove figure (paper Figure 2)

Not generated here. `SYNBICT/paper/Figures/screenshot_seqimprove_2.pdf` is a
three-panel export made by hand (sequence view, annotation list, configuration
panel), each panel cropped and enlarged separately so its UI text lands at
7-9 pt when the figure is printed at the 6.5 in \linewidth. An earlier attempt
stitched two full-window screenshots with a script; side by side at native
width the arithmetic caps out near 5 pt, so it was dropped. The raw shots are
kept in `seqimprove/` for reference.
