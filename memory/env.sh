# Paths for the memory experiments (Figure 2 panels i, j, k).
# `source memory/env.sh` before any memory/scripts/run_*.sh.
# Every value can be overridden from the caller's environment.

# The conda environment holding pySBOL2, pysam, bwa, minimap2 and blast+.
# SYNBICT pins packaging<22, which conflicts with ipykernel>=22 -- installing
# Jupyter into this environment breaks pySBOL2 (packaging.version.NegativeInfinity).
export PATH="$HOME/miniforge3/envs/synbict_conda/bin:$PATH"

export REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export MEM_DIR="$REPO/memory"
export SCRIPTS="$MEM_DIR/scripts"
export DATA="$MEM_DIR/data"

# ── SYNBICT source, two branches ─────────────────────────────────────────────
# SYNBICT 2: the part-store branch. Measured at 4e07c9c.
export V2_ROOT=${V2_ROOT:-$HOME/git_repo/SYNBICT}
# SYNBICT 1: master. Measured at ad4d663. Create the worktree with
#   git -C "$V2_ROOT" worktree add "$V1_ROOT" master
export V1_ROOT=${V1_ROOT:-$HOME/git_repo/synbict-v1}

# Prokka is neither in the conda env nor in version control: SYNBICT's
# .gitignore excludes the bundled prokka-1.14.6/. Only run_panel_k.sh's
# prokka_blast_exact config needs it, and that config is NOT drawn -- Prokka is
# left out of panel k. Without it the other four configs still run.
export PROKKA_HOME=${PROKKA_HOME:-$V2_ROOT/prokka-1.14.6}
[ -d "$PROKKA_HOME/bin" ] && export PATH="$PATH:$PROKKA_HOME/bin"

# ── inputs ───────────────────────────────────────────────────────────────────
# Each lives in this repo under data/, which carries a FILES.txt naming exactly
# what is read. The SBOL/FASTA themselves are not committed (data/**/*.xml is
# ignored, and they are large), so when the folder is empty the SYNBICT
# checkout is used instead -- it tracks both sets already.
_pick() { [ -n "$(ls $1/$3 2>/dev/null)" ] && echo "$1" || echo "$2"; }
export JET_LIBS=${JET_LIBS:-$(_pick "$REPO/data/jet_libs" \
                                    "$V2_ROOT/example/jet_libs" '*.xml')}
export SEQ_DIR=${SEQ_DIR:-$(_pick "$REPO/data/cello_sequences" \
                                  "$V2_ROOT/test_bundle/cello/sequences" '0x*.fasta')}

# ── outputs ──────────────────────────────────────────────────────────────────
# A standalone rendering of the memory row, for looking at it on its own.
# Figure 2 does NOT read this: plot_figure_2_combined.R draws panels i j k
# itself, from the same memory/data/*.json.
export FIGURE_PREFIX=${FIGURE_PREFIX:-$MEM_DIR/figure_memory_row}

# Scratch: generated libraries, part stores, aligner indexes, annotation
# output. Reaches ~1.5 GB with the replicated sweep. Safe to delete.
export WORK=${WORK:-/tmp/synbict_fig2}
mkdir -p "$WORK" "$DATA"
