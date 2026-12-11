#!/bin/bash
# Round 4, job 2: calibration of head & neck MODEL C (margin + adjuvant RT + stage + oral cavity; 200 replicates,
# ~30 CPU-min each; ~8 min on 4 cores). Independent of job 1; submit both.
#SBATCH --job-name=fieldrec_calibC
#SBATCH --array=0-199
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=cluster/logs/calibC_%A_%a.out
##SBATCH --partition=YOUR_PARTITION
##SBATCH --account=YOUR_ACCOUNT
set -euo pipefail
export NUMBA_NUM_THREADS=1
export NUMBA_CACHE_DIR=${TMPDIR:-/tmp}/numba_cache_${SLURM_ARRAY_JOB_ID:-0}_${SLURM_ARRAY_TASK_ID:-0}
python3 scripts/22_calibration_bootstrap_X.py --cancer hnsc --model C --rep "${SLURM_ARRAY_TASK_ID}" \
    --processes "${SLURM_CPUS_PER_TASK:-4}"
