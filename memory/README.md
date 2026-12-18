# Figure 2 i/j/k — library loading and annotation memory

Everything needed to regenerate the three memory panels: the scripts and the
measured data. Figure 2 reads `data/*.json` directly -- `plot_figure_2_combined.R`
draws panels i, j and k in ggplot -- so nothing here has to run for the figure
to be redrawn. The three measurement steps take roughly 25 minutes together and
overwrite `data/`.

`scripts/run_plot.sh` draws the same three panels in matplotlib, as
`figure_memory_row.png`, for looking at the row on its own. The two
implementations were cross-checked against each other and agree exactly.

| panel | what it shows |
|---|---|
| **i** | library loading **time** vs library size, three stages |
| **j** | library loading **peak memory** vs library size, same three stages |
| **k** | annotation **peak memory** per plasmid, by matching tool |

The three stages in i and j are the thing the figure is actually about:

| stage | paid | cost at 4,889 real parts |
|---|---|---|
| SYNBICT 1: load library + build trie | every process | 28.6 s / 1,092 MB |
| SYNBICT 2: `-bi` build store | once per library | 1.2 s / 15 MB |
| SYNBICT 2: open store | every process | 2.1 ms / 1.2 MB |

Two series are drawn in i and j. **Filled markers** are subsets of the real jet
libraries, which run out at 4,889 DNA parts. **Open markers** are the 133 CIDAR
MoClo parts replicated to 30,000, which carry the trend past the real library.
They agree where they overlap (at 3,000 parts: 13.19 s real vs 12.59 s
replicated), which is why they can be drawn together.

## Versions measured

| | branch | commit |
|---|---|---|
| **SYNBICT 1** | `master` | `ad4d663` — one file, FlashText only, whole library in pySBOL2 + a trie |
| **SYNBICT 2** | `part-store` | `4e07c9c` — BWA / Minimap2 / BLASTN / Prokka over an SQLite part store |

## Layout

```
env.sh                      paths; source this before any run_*.sh
scripts/
  run_libraries.sh    1.  build every library the sweeps read
  run_loading.sh      2.  panels i and j
  run_panel_k.sh      3.  panel k
  run_annotation.sh   (.) per-plasmid annotation timings, not in the figure
  run_plot.sh         (.) standalone figure_memory_row.{png,pdf} from data/
  check_inputs.sh         are all the inputs present?
  subset_library.py       N real parts cut from the jet libraries
  make_library.py         the 133 CIDAR parts replicated to N
  bench_loading.py        the three loading stages, one process each
  bench_annotation.py     per-plasmid time, all tools, both modes
  mem_profile_peak.py     peak RSS of a whole process tree, by phase
  plot_memory_row.py      the figure
  real_v1.py              SYNBICT 1 on the full jet library, stage by stage
  measure_representation_sizes.py   XML vs SQLite vs pySBOL2 vs trie
data/
  loading_real.json       panels i/j, filled markers
  loading.json            panels i/j, open markers
  panel_k/*.json          panel k: 8 plasmids x 6 configs (flashtext = SYNBICT 1, flashtext_store = FlashText in SYNBICT 2)
  single_sample/*.json    the first one-plasmid runs, kept for comparison
  annotation.json         per-plasmid time, all tools, both modes
  logs/                   console output of the runs the JSON came from
RESULTS_peak_memory.md      what the panel k runs found, and the method
memory_section_notes.md     working notes and the paper prose drafts
```

## Setup

`env.sh` holds every path. Its defaults assume:

- a conda env `synbict_conda` on `PATH` with pySBOL2, bwa, minimap2, blast+ and prokka;
- `$V2_ROOT` = `~/git_repo/SYNBICT` on `part-store`;
- `$V1_ROOT` = `~/git_repo/synbict-v1`, a worktree of `master`:

  ```bash
  git -C ~/git_repo/SYNBICT worktree add ~/git_repo/synbict-v1 master
  ```

- `$WORK` = `/tmp/synbict_fig2`, scratch for generated libraries and indexes
  (~1.5 GB, safe to delete);
- `$FIGURE_PREFIX` = `memory/figure_memory_row`, for the standalone row.

Neither input set is copied into this repository: `data/**/*.xml` is ignored and
the FASTAs are already tracked in SYNBICT. `data/jet_libs/` and
`data/cello_sequences/` hold a `FILES.txt` naming exactly what is read, and
`env.sh` uses those folders when they are populated and the SYNBICT checkout
otherwise.

Override any of them in the environment: `WORK=/data/fig2 ./scripts/run_loading.sh`.

> **Do not pip-install Jupyter into `synbict_conda`.** SYNBICT pins
> `packaging<22` (pySBOL2 1.4.1 uses `packaging.version.NegativeInfinity`, which
> `packaging` 22 removed); `ipykernel` requires `packaging>=22`. Installing one
> silently breaks the other. Recovery:
> `pip install --force-reinstall --no-deps 'packaging==21.3'`.

## Inputs

```bash
./scripts/check_inputs.sh      # verifies everything below
```

**The figure itself needs nothing outside this directory.** Both plotters read
only `data/*.json`, all of which are committed here -- the R one needs
`jsonlite`, the Python one `matplotlib`. Rows i/j/k can be redrawn on a bare
checkout.

**Re-measuring** additionally needs, none of it copied here:

| | where | tracked? |
|---|---|---|
| 10 jet part libraries (30 MB) | `$JET_LIBS` -> `../data/jet_libs/`, else `SYNBICT/example/jet_libs/` -- list in `../data/jet_libs/FILES.txt` | yes, in SYNBICT |
| 8 cello plasmid FASTAs | `$SEQ_DIR` -> `../data/cello_sequences/`, else `SYNBICT/test_bundle/cello/sequences/` -- list in `../data/cello_sequences/FILES.txt` | yes, in SYNBICT |
| SYNBICT 2 source | `$V2_ROOT`, branch `part-store` @ `4e07c9c` | yes |
| SYNBICT 1 source | `$V1_ROOT`, branch `master` @ `ad4d663` (a worktree) | yes |
| sbol2 1.4.1, lxml, numpy, pysam, biopython, packaging **<22** | conda env `synbict_conda` | env only |
| bwa, minimap2, blastn, makeblastdb | same env | env only |
| **prokka 1.14.6** | `$PROKKA_HOME` = `SYNBICT/prokka-1.14.6/` | **no** |

Prokka is the one gap. SYNBICT's `.gitignore` excludes the bundled
`prokka-1.14.6/`, so a fresh clone does not have it, and it is not in the conda
env either. It is needed by exactly one of `run_panel_k.sh`'s five configs
(`prokka_blast_exact`), and **that config is not drawn** — Prokka is left out of
panel k. Without it the other four still run and the figure is unaffected;
`check_inputs.sh` reports it as a warning, not a failure.

## Running it

```bash
cd memory
./scripts/check_inputs.sh     #    ~2 s, is everything here?
./scripts/run_libraries.sh    #  ~3 min, writes $WORK/{real,libs}/*.xml
./scripts/run_loading.sh      # ~17 min, writes data/loading_real.json, data/loading.json
./scripts/run_panel_k.sh      #  ~6 min, writes data/panel_k/*.json
./scripts/run_plot.sh         #    ~1 s, writes figure_memory_row.{png,pdf}
```

None of these is needed to redraw Figure 2: `../run_all_tools_k.sh` with
`FROM_STEP=4` reads `data/*.json` and draws the panels itself.

Most of `run_loading.sh` is one measurement: SYNBICT 1 at 30,000 parts takes
12.7 minutes by itself. `MAXMEM_GB=22` caps the address space so a stage that
would exhaust RAM raises `MemoryError` in its own process rather than handing
the OOM killer the choice of victim; `TIMEOUT=3000` bounds the wall clock. A
library that hits either limit is recorded as an error row and the sweep
continues. 100,000 parts is **not** measured — it extrapolates to ~1.9 h and
~22 GB.

Optional, not in the figure:

```bash
source env.sh && python scripts/real_v1.py        # the full jet library, stage by stage
./scripts/run_annotation.sh                       # per-plasmid timings, all tools, both modes
```

## How peak memory is measured

**Panel k sums the process tree.** `mem_profile_peak.py` samples
`/proc/<pid>/statm` 200x/s for the parent Python process and every `exec`'d
child, and reports the maximum of their sum, attributed to the phase that was
running. That is the memory the machine has to provide.

Two rules behind that, both of which were got wrong first:

- **`/usr/bin/time -f %M` is not the answer.** It reports the largest *single*
  process in the tree, so it never reports the aligner. On one `blast_exact`
  run `%M` said 76.6 MB where the real total was 147.2 MB — it was reporting
  the Python parent, while `blastn` alone used 72.0 MB. Under `%M` all four
  SYNBICT 2 configs looked identical at ~85 MB.
- **A forked-but-not-`exec`'d child is not added.** It shares copy-on-write
  pages with its parent; summing them double-counts the same physical memory.
  Only a child that has `exec`'d a new binary has pages of its own.

`data/annotation.json` predates this and uses `%M`. Its **timings are good**;
ignore its `peak_mb`.

## What panel k found

| | tool | peak (MB) | of which the aligner |
|---|---|---|---|
| SYNBICT 1 | FlashText | **1,506.5** | — |
| SYNBICT 2 | BWA | 87.9 | 8.9 |
| SYNBICT 2 | Minimap2 | 133.7 | 54.7 |
| SYNBICT 2 | BLASTN | 151.2 | 72.2 |

Mean over 8 cello plasmids, exact mode, the real 4,889-part library. Spread
across plasmids is negligible (FlashText 1,506.4–1,506.7).

The peak phase was `align` in all 32 SYNBICT 2 runs — **not** `annotate`. For
FlashText the peak phase is `annotate`, but only as a high-water mark:
`build_trie` had already reached 1,506 MB and annotation added about 1 MB.
FlashText's figure is the resident library, not the plasmid.

**Prokka is left out of panel k.** It measures 502.7 MB, of which 423.5 MB is
Prokka's own tool pipeline (`hmmer`, `prodigal`, `blastp`), not SYNBICT. It is
not comparable with a single aligner invocation, so putting it in the same bar
chart would misattribute a third-party pipeline's memory to SYNBICT 2.
`data/panel_k/*_prokka_blast_exact.json` holds the numbers if they are wanted.

## Caveats on the data

- `data/annotation.json` peak memory uses the `%M` convention — see above.
- `data/single_sample/` is the first pass, one plasmid (`0x01`) per config,
  kept only so the 8-plasmid runs can be checked against it.
- The replicated libraries (`make_library.py`) apply ~1% substitutions so every
  replicate is a distinct sequence. Without them FlashText deduplicates
  identical keywords and SYNBICT 1's memory is understated.
- Both generators are seeded (`20261206`), so `real_N.xml` and `lib_N.xml`
  reproduce byte for byte.
