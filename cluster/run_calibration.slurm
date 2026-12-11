#!/bin/bash
# Round 3: parametric-bootstrap calibration of the head & neck fit.
# 200 array tasks, one synthetic cohort + full refit each (~8 CPU-minutes).
# Submit from the bundle root:   sbatch cluster/run_calibration.slurm
#SBATCH --job-name=fieldrec_calib
#SBATCH --array=0-199
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:45:00
#SBATCH --output=cluster/logs/calib_%A_%a.out
##SBATCH --partition=YOUR_PARTITION
##SBATCH --account=YOUR_ACCOUNT
set -euo pipefail
# module load python/3.11 ; source ~/envs/fieldrec/bin/activate
export NUMBA_NUM_THREADS=${SLURM_CPUS_PER_TASK:-2}
export NUMBA_CACHE_DIR=${TMPDIR:-/tmp}/numba_cache_${SLURM_ARRAY_JOB_ID:-0}_${SLURM_ARRAY_TASK_ID:-0}
python3 scripts/18_calibration_bootstrap.py --rep "${SLURM_ARRAY_TASK_ID}" --processes "${SLURM_CPUS_PER_TASK:-2}"
