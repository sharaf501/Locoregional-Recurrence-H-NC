#!/bin/bash
# Round 4, job 1: grid extension 2 (140 points: doubling 140/220/365 d; log10 u3 -7.5).
# Slowest points ~100 CPU-min (~30 min on 4 cores). Submit from the bundle root.
#SBATCH --job-name=fieldrec_ext2
#SBATCH --array=0-139
#SBATCH --cpus-per-task=4
#SBATCH --mem=2G
#SBATCH --time=02:00:00
#SBATCH --output=cluster/logs/ext2_%A_%a.out
##SBATCH --partition=YOUR_PARTITION
##SBATCH --account=YOUR_ACCOUNT
set -euo pipefail
export NUMBA_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
export NUMBA_CACHE_DIR=${TMPDIR:-/tmp}/numba_cache_${SLURM_ARRAY_JOB_ID:-0}_${SLURM_ARRAY_TASK_ID:-0}
python3 scripts/13_pilot_field_grid.py --point "${SLURM_ARRAY_TASK_ID}" --fields 1000 --K 1 --grid ext2 \
    --out data/derived/field_grid_hp
