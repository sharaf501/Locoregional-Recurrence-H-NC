#!/bin/bash
# EXTENSION of the high-precision field grid (round 2): 136 array tasks, one
# new grid point each (faster growth 8-12 d; rarer transformation 1e-7, 1e-6.5).
# Submit from the project root:   sbatch cluster/run_field_grid_ext.slurm
# Edit the #SBATCH lines (partition, account, module loads) for your cluster.
#SBATCH --job-name=fieldrec_grid_ext
#SBATCH --array=0-135
#SBATCH --cpus-per-task=4
#SBATCH --mem=2G
#SBATCH --time=01:00:00
#SBATCH --output=cluster/logs/grid_%A_%a.out
##SBATCH --partition=YOUR_PARTITION
##SBATCH --account=YOUR_ACCOUNT

set -euo pipefail
# module load python/3.11          # <- if your cluster uses modules
# source ~/envs/fieldrec/bin/activate
export NUMBA_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
export NUMBA_CACHE_DIR=${TMPDIR:-/tmp}/numba_cache_${SLURM_ARRAY_JOB_ID:-0}_${SLURM_ARRAY_TASK_ID:-0}
python3 scripts/13_pilot_field_grid.py --point "${SLURM_ARRAY_TASK_ID}" --fields 1000 --K 1 --grid ext \
    --out data/derived/field_grid_hp
