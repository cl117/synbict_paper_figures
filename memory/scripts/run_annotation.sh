#!/bin/bash
# Per-plasmid annotation wall time: all tools, both modes, the real 4,889-part
# library, 8 cello plasmids. Peak memory here comes from /usr/bin/time -f %M,
# which reports the largest *single* process and so never sees the aligner --
# panel k uses run_panel_k.sh instead. This run supplies the timings.
set -e
source "$(dirname "$0")/../env.sh"
LIB="$WORK/real/real_4889.xml"
export WORK="$WORK/annwork"
rm -rf "$WORK"

python "$SCRIPTS/bench_annotation.py" "$DATA/annotation.json" "$LIB" \
  "$SEQ_DIR"/{0x01,0x04,0x06,0x07,0x08,0x0B,0x0E,0x19}.fasta
