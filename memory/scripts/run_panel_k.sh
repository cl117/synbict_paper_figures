#!/bin/bash
# Step 3. Panel k: annotation peak memory, measured as total RSS -- the parent
# Python process plus every exec'd child, sampled 200x/s and summed.
# /usr/bin/time -f %M reports only the largest single process, so it never
# reports the aligner; on one blast_exact run it said 76.6 MB where the real
# total was 147.2 MB. A forked-but-not-exec'd child is NOT summed: it shares
# copy-on-write pages with its parent.
#
# 8 plasmids x 6 configs, one process per run, ~7 min total. CONFIGS="..."
# reruns a subset; the other configs' JSON files are left as they are.
set -e
source "$(dirname "$0")/../env.sh"
OUT=${OUT:-$DATA/panel_k}
mkdir -p "$OUT"

# The part store, library FASTAs and the three aligner indexes, built once.
# Not charged to any run: panel k measures annotation, and -bi is measured by
# run_loading.sh. Delete $WORK/memprof to force a rebuild.
if [ ! -f "$WORK/memprof/test.parts.sqlite" ]; then
  python -I -W ignore "$SCRIPTS/mem_profile_peak.py" prep --workdir "$WORK/memprof"
fi

for t in 0x01 0x04 0x06 0x07 0x08 0x0B 0x0E 0x19; do
  for c in ${CONFIGS:-flashtext flashtext_store bwa_exact blast_exact minimap2_exact prokka_blast_exact}; do
    printf '%-6s %-20s ' "$t" "$c"
    python -I -W ignore "$SCRIPTS/mem_profile_peak.py" "$c" \
      --target "$SEQ_DIR/$t.fasta" --workdir "$WORK/memprof" \
      --json "$OUT/${t}_${c}.json" 2>/dev/null \
      | awk '/^peak phase:/{print $3, $4, $5}'
  done
done
echo DONE
