# Cluster jobs

The field grid and the parametric bootstraps are the only expensive steps. Their outputs are already included
(`bundled/`), so you only need these scripts to regenerate them or to extend the grid. Submit from the repository
root; edit the `#SBATCH` partition/account lines and the environment activation for your cluster first.

| Step | SLURM | Without SLURM (one large node) | Output | Array size |
|---|---|---|---|---|
| Field grid, base (120 points) | `run_field_grid.slurm` | - | `data/derived/field_grid_hp/` | 0-119 |
| Field grid, extension 1 (136 points: faster growth, rarer transformation) | `run_field_grid_ext.slurm` | `run_field_grid_ext_nohup.sh` | same | 0-135 |
| Field grid, extension 2 (140 points: doubling 140-365 days, log10 mu3 -7.5) | `run_round4_ext2.slurm` | `run_round4_nohup.sh` (job 1) | same | 0-139 |
| Model A bootstrap (200 replicates) | `run_calibration.slurm` | `run_calibration_nohup.sh` | `tables/calibration/` | 0-199 |
| Model C bootstrap (200 replicates) | `run_round4_calib.slurm` | `run_round4_nohup.sh` (job 2) | `tables/calibration_hnsc_C/` | 0-199 |

Each grid point uses 1,000 independent fields and a fixed seed (130000, 140000 or 150000 plus the point index),
so results are reproducible across machines. Finished points and replicates are skipped on re-run. The bootstraps
need the cohort tables (`data/derived/tcga_cohorts.csv`, built by `scripts/07_build_tcga_cohorts.py`) and the
field grid.

Environment: `pip install -r cluster/requirements_cluster.txt` (Python >= 3.9). Quick test before submitting:

```bash
python3 scripts/13_pilot_field_grid.py --point 0 --fields 5 --K 1 --grid ext2 --out /tmp/fieldrec_test
python3 cluster/check_grid.py data/derived/field_grid_hp --ext2      # completeness check after the run
```

Write test output outside `data/derived/field_grid_hp`, or the test file will be taken as a finished grid point.
