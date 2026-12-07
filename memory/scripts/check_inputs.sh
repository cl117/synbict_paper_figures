#!/bin/bash
# Is everything needed actually here? Checks the figure's own inputs first,
# then what a full re-measurement additionally needs. Exits non-zero if any
# input the figure itself needs is missing.
source "$(dirname "$0")/../env.sh"
miss=0; soft=0
ok()   { printf '  \033[32mok\033[0m    %-22s %s\n' "$1" "$2"; }
bad()  { printf '  \033[31mMISS\033[0m  %-22s %s\n' "$1" "$2"; miss=$((miss+1)); }
warn() { printf '  \033[33mwarn\033[0m  %-22s %s\n' "$1" "$2"; soft=$((soft+1)); }

have_file() { [ -f "$2" ] && ok "$1" "$2" || bad "$1" "$2"; }
have_n() {   # label, dir, glob, expected count
  n=$(ls "$2"/$3 2>/dev/null | wc -l)
  [ "$n" -ge "$4" ] && ok "$1" "$n files in $2" || bad "$1" "$n/$4 in $2"
}

echo "== the figure itself (scripts/run_plot.sh) =="
have_file "loading_real.json" "$DATA/loading_real.json"
have_file "loading.json"      "$DATA/loading.json"
have_n    "panel_k JSON"      "$DATA/panel_k" '*.json' 32
python - <<'PY' && ok "python: matplotlib" "$(python -c 'import matplotlib;print(matplotlib.__version__)')" || bad "python: matplotlib" "not importable"
import matplotlib
PY

[ -w "$(dirname "$FIGURE_PREFIX")" ] && ok "output dir writable" "$(dirname "$FIGURE_PREFIX")" \
  || bad "output dir writable" "$(dirname "$FIGURE_PREFIX")"

echo
echo "== re-measuring: inputs (see data/*/FILES.txt) =="
have_n "jet libraries"   "$JET_LIBS" '*.xml' 10
have_n "cello plasmids"  "$SEQ_DIR"  '0x*.fasta' 8
[ -d "$V2_ROOT/sequences_to_features" ] && ok "V2_ROOT (part-store)" "$V2_ROOT" || bad "V2_ROOT (part-store)" "$V2_ROOT"
if [ -d "$V1_ROOT/sequences_to_features" ]; then ok "V1_ROOT (master)" "$V1_ROOT"
else bad "V1_ROOT (master)" "$V1_ROOT -- git -C $V2_ROOT worktree add $V1_ROOT master"; fi

echo
echo "== re-measuring: python =="
for m in sbol2 lxml numpy pysam Bio packaging; do
  v=$(python -c "import $m,sys;sys.stdout.write(getattr($m,'__version__','?'))" 2>/dev/null) \
    && ok "python: $m" "$v" || bad "python: $m" "not importable"
done
pv=$(python -c "import packaging;print(packaging.__version__)" 2>/dev/null)
case "$pv" in 2[2-9].*|[3-9][0-9].*) bad "packaging<22" "$pv -- sbol2 1.4.1 needs NegativeInfinity";; esac

echo
echo "== re-measuring: aligners =="
for t in bwa minimap2 blastn makeblastdb; do
  p=$(command -v "$t") && ok "$t" "$p" || bad "$t" "not on PATH"
done
p=$(command -v prokka) && ok "prokka" "$p" \
  || warn "prokka" "not on PATH ($PROKKA_HOME) -- only run_panel_k.sh's prokka_blast_exact needs it, and that config is not in the figure"

echo
if [ "$miss" -eq 0 ]; then
  echo "all required inputs present${soft:+ ($soft optional missing)}"
else
  echo "$miss required input(s) missing"
fi
exit $((miss > 0))
