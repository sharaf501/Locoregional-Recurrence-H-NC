#!/bin/bash
# Round 2 grid EXTENSION without SLURM (e.g. under nohup on a large node).
# Runs all 136 extension points, P at a time, each with NUMBA_NUM_THREADS threads.
# From the bundle root:
#   nohup bash cluster/run_field_grid_ext_nohup.sh > cluster/logs/ext.log 2>&1 &
# Defaults use 8 x 4 = 32 cores; set P and NUMBA_NUM_THREADS to fit your node.
# Expected: about 20-25 CPU-hours in total, so about 45 min to 1 h on 32 cores.
set -euo pipefail
cd "$(dirname "$0")/.."
P=${P:-8}
export NUMBA_NUM_THREADS=${NUMBA_NUM_THREADS:-4}
export NUMBA_CACHE_DIR=${NUMBA_CACHE_DIR:-${TMPDIR:-/tmp}/numba_cache_fieldrec}
FIELDS=${FIELDS:-1000}           # leave at 1000 (smaller values only for testing)
POINTS=${POINTS:-$(seq 0 135)}
OUT=${OUT:-data/derived/field_grid_hp}
echo "start $(date)  P=$P threads=$NUMBA_NUM_THREADS fields=$FIELDS out=$OUT"
printf '%s\n' $POINTS | xargs -P "$P" -I{} python3 scripts/13_pilot_field_grid.py \
    --point {} --fields "$FIELDS" --K 1 --grid ext --out "$OUT"
echo "end $(date)"
python3 cluster/check_grid.py "$OUT" --ext
