#!/bin/bash
# Step 1. Build every library the sweeps read, into $WORK.
#
#   real/real_N.xml   N real parts cut from the jet libraries, seeded, N <= 4889
#                     -> panels i/j, filled markers
#   libs/lib_N.xml    the 133 CIDAR MoClo parts replicated to N, each replicate
#                     a distinct identity with ~1% substitutions
#                     -> panels i/j, open markers; carries the trend past 4,889
set -e
source "$(dirname "$0")/../env.sh"
mkdir -p "$WORK/real" "$WORK/libs"

for n in 100 300 1000 3000 4889; do
  python "$SCRIPTS/subset_library.py" "$n" "$WORK/real/real_$n.xml" "$JET_LIBS"/*.xml
done

CIDAR=("$JET_LIBS"/*CIDAR*.xml)
for n in 100 300 1000 3000 5000 10000 15000 20000 25000 30000; do
  python "$SCRIPTS/make_library.py" "$n" "$WORK/libs/lib_$n.xml" "${CIDAR[@]}"
done
