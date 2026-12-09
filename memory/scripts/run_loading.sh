#!/bin/bash
# Step 2. Panels i and j: what each version pays to make a library usable.
# Three stages per library, each in its own process:
#   v1        load_sbol -> FeatureLibrary -> FeatureAnnotater (builds the trie)
#   v2_build  PartStore.build -- the one-time -bi step
#   v2_open   PartStore(path) + StoreFeatureLibrary -- every run
#
# MAXMEM_GB caps the address space so a stage that would exhaust RAM raises
# MemoryError in its own process instead of handing the OOM killer the choice.
# At 30,000 parts v1 takes ~13 min; 100,000 was not measured (it extrapolates
# to ~1.9 h and ~22 GB).
set -e
source "$(dirname "$0")/../env.sh"
export TIMEOUT=${TIMEOUT:-3000} MAXMEM_GB=${MAXMEM_GB:-22}

python "$SCRIPTS/bench_loading.py" "$DATA/loading_real.json" \
  "$WORK"/real/real_{100,300,1000,3000,4889}.xml

python "$SCRIPTS/bench_loading.py" "$DATA/loading.json" \
  "$WORK"/libs/lib_{100,300,1000,3000,5000,10000,15000,20000,25000,30000}.xml
