#!/bin/bash
# Round 4 WITHOUT SLURM (one big node):
#   nohup bash cluster/run_round4_nohup.sh > cluster/logs/round4.log 2>&1 &
# Runs job 1 (grid extension 2, 140 points) then job 2 (calibration of model C, 200 replicates).
# Total ~190 CPU-hours: ~6-7 h on 32 cores. Finished items are skipped on re-run.
set -euo pipefail
cd "$(dirname "$0")/.."
P=${P:-8}; THREADS=${THREADS:-4}
export NUMBA_CACHE_DIR=${NUMBA_CACHE_DIR:-${TMPDIR:-/tmp}/numba_cache_fieldrec}
echo "job 1 start $(date)"
NUMBA_NUM_THREADS=$THREADS seq 0 139 | xargs -P "$P" -I{} python3 scripts/13_pilot_field_grid.py \
    --point {} --fields 1000 --K 1 --grid ext2 --out data/derived/field_grid_hp
python3 cluster/check_grid.py data/derived/field_grid_hp --ext2
echo "job 2 start $(date)"
NUMBA_NUM_THREADS=1 seq 0 199 | xargs -P "$P" -I{} sh -c \
    "python3 scripts/22_calibration_bootstrap_X.py --cancer hnsc --model C --rep {} --processes $THREADS || true"
echo "end $(date); calibration replicates: $(ls tables/calibration_hnsc_C/rep_*.json 2>/dev/null | wc -l)/200"
