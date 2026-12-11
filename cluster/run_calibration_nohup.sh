#!/bin/bash
# Round 3 calibration WITHOUT SLURM (one big node, e.g. under nohup):
#   nohup bash cluster/run_calibration_nohup.sh > cluster/logs/calib.log 2>&1 &
# Defaults: 16 replicates at a time x 2 processes = 32 cores; about 27 CPU-hours
# in total, so about 1 hour on 32 cores. Finished replicates are skipped on re-run.
set -euo pipefail
cd "$(dirname "$0")/.."
P=${P:-16}; PROC=${PROC:-2}
export NUMBA_NUM_THREADS=1
export NUMBA_CACHE_DIR=${NUMBA_CACHE_DIR:-${TMPDIR:-/tmp}/numba_cache_fieldrec}
REPS=${REPS:-$(seq 0 199)}
echo "start $(date)  P=$P processes/replicate=$PROC"
printf '%s\n' $REPS | xargs -P "$P" -I{} sh -c "python3 scripts/18_calibration_bootstrap.py --rep {} --processes $PROC || true"
echo "end $(date)"
echo "replicates done: $(ls tables/calibration/rep_*.json 2>/dev/null | wc -l)/200"
