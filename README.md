# fieldrec: residual disease and field cancerization as sources of locoregional recurrence

Code for the mechanistic model of locoregional recurrence after cancer resection described in

> Abubakar SD, Haeno H. *Residual disease and field cancerization as sources of locoregional recurrence after resection of head and neck cancer: a mechanistic modeling study.* Manuscript in preparation.

It supersedes the C++ code of Abubakar, Takaki and Haeno, *Front Oncol* 2023;13:1116210 ([doi:10.3389/fonc.2023.1116210](https://doi.org/10.3389/fonc.2023.1116210)), which is kept in `legacy_check/original_cpp/` for the parity checks.

## What the model does

A spatial stochastic model of carcinogenesis (death-birth process on a 50 × 50 lattice, two premalignant steps, branching malignant clones) produces a primary tumour inside a premalignant field. At surgery, tissue within an excision radius is removed and, with a covariate-dependent probability, a residual clone is left behind. A locoregional recurrence is the first clone to reach clinical size, from either source; distant recurrence and death are competing events. The model is fitted to clinical cohorts by profile likelihood over a simulated field grid, with uncertainty from a parametric bootstrap. Details: [`docs/model.md`](docs/model.md).

## Repository layout

```
src/fieldrec/          the package
  engine.py            core lattice simulator (spatial / non-spatial; corrected and legacy-2023 update rules)
  model2.py            surgery, excision radius, residual disease, synchronous foci, field reuse, follow-up horizon
  obs.py               observation model: locoregional cumulative incidence under competing events
  fit.py               residual regrowth (branching process), likelihood, profile over the field grid, bootstrap helpers
scripts/               numbered, standalone analysis steps (01-28; see the table below)
cluster/               SLURM / nohup wrappers for the field grid and the bootstrap (array jobs)
legacy_check/          original 2023 C++ code, build script and seeded reference outputs for the parity checks
bundled/               zipped simulation outputs (no patient data), unpacked by scripts/00_unpack_bundled_outputs.sh:
  field_grids.zip            field-survival curves, 396 grid points x 1,000 fields (+ 60-field pilot grid)
  bootstrap_replicates.zip   200 parametric-bootstrap refits each for models A and C
docs/model.md          detailed model and methods
tests/                 quick smoke tests (run in CI)
```

Patient-level clinical data are **not** included; see [`data/README.md`](data/README.md) for how to obtain them.

## Installation

```bash
git clone https://github.com/<your-username>/fieldrec.git
cd fieldrec
conda env create -f environment.yml && conda activate fieldrec
# or: python -m venv .venv && source .venv/bin/activate && pip install -r requirements.txt
bash scripts/00_unpack_bundled_outputs.sh   # unpack the included simulation outputs
python -m pytest tests -q                   # under a minute, mostly Numba compilation
```

Tested with Python 3.13 (NumPy 2.5, Numba 0.68, SciPy 1.18, pandas 2.3, lifelines 0.30) and, for the cluster jobs, Python 3.9 (NumPy 2.0, Numba 0.60). Rebuilding the original C++ needs a C++ compiler (`g++`).

## Reproducing the analysis

```bash
bash run_all.sh
```

Steps that need data you must download first are skipped or fail with a message (see `data/README.md`). Useful switches: `SKIP_CPP=1` (reuse the C++ reference outputs), `SKIP_PHASE0=1`, `SKIP_PHASE1=1`, `SKIP_PHASE3=1`, `SKIP_ROUND5=1`.

The expensive parts were run on a cluster; their outputs are included (zipped in `bundled/`, unpacked automatically by `run_all.sh`), so the fits can be reproduced on a laptop:

| Output | Script | Cost | Included |
|---|---|---|---|
| Field grid, 396 points x 1,000 fields | `13_pilot_field_grid.py` via `cluster/run_field_grid*.slurm`, `cluster/run_round4_ext2.slurm` | several tens of CPU-hours (three cluster rounds) | `bundled/field_grids.zip` |
| Model A bootstrap, 200 replicates | `18_calibration_bootstrap.py` via `cluster/run_calibration.slurm` | about 27 CPU-hours | `bundled/bootstrap_replicates.zip` |
| Model C bootstrap, 200 replicates | `22_calibration_bootstrap_X.py` via `cluster/run_round4_calib.slurm` | about 85 CPU-hours | `bundled/bootstrap_replicates.zip` |

`python3 cluster/check_grid.py data/derived/field_grid_hp` checks a grid for completeness. Cluster instructions: [`cluster/README.md`](cluster/README.md).

## Scripts

| Script | Purpose |
|---|---|
| 01-04 | Engine validation against analytic results; parity with the 2023 C++ (non-spatial, spatial OSCC); benchmark |
| 00 | Unpack the bundled simulation outputs |
| 05 | Download public clinical files (cBioPortal datahub) |
| 06-09 | Build MSK-CHORD and TCGA cohorts; competing-risks description; NSCLC intrathoracic calibration |
| 10-12 | Validation and benchmark of the extended model; mechanism illustration |
| 13 | Field-grid simulation (resumable; cluster mode with `--point`) |
| 14-16 | Residual formula and likelihood checks; synthetic identifiability; field precision |
| 17-20 | Head and neck fit (model A), bootstrap calibration and summary |
| 21-22 | Covariate models (A, B, C) for head and neck, NSCLC and thyroid; bootstrap replicate for covariate models |
| 23-26 | HANCOCK cohort, external evaluation, model C calibration summary, margin-distance analysis |
| 27-28 | Manuscript figures (PNG and PDF) and supplementary tables workbook |

## Using the simulator directly

```python
import sys; sys.path.insert(0, "src")
import numpy as np
from fieldrec.model2 import run_cohort2

g = np.log(2) / (15 / 30.4375)                    # growth rate for a 15-day doubling time (per month)
p = dict(d=2.0, r1=1.02, r2=1.04, u1=1e-3, u2=1e-3, u3=1e-6, rS=2 * g, dS=g,
         R_margin=5.0, pi_neg=0.14, pi_pos=0.13, log10_nres_mean=5.4, log10_nres_sd=1.6)
df = run_cohort2(p, n_fields=50, K=1, margin_pos=np.zeros(50, bool), seed=1, horizon=120.0)
df[["t_rec", "source"]].head()                    # source: 0 none by the horizon, 1 field-derived, 2 residual disease
```

`fieldrec.engine.run_cohort(..., legacy=True)` reproduces the 2023 C++ including its non-spatial update-rule error (a dying type 1 cell was replaced using the frequency of type S-1 cells); use it only for parity checks. The corrected rule is the default.

## Data and licences

- TCGA clinical data: [Genomic Data Commons](https://portal.gdc.cancer.gov/). HANCOCK: [hancock.research.fau.eu](https://hancock.research.fau.eu/) (Dörrich et al., *Nat Commun* 2025). MSK-CHORD: CC BY-NC-ND 4.0. Do not commit patient-level files; `.gitignore` excludes them.
- Code: MIT licence (see `LICENSE`).

## Citation

See [`CITATION.cff`](CITATION.cff). Until the paper is published, please cite the 2023 paper and this repository.

## Acknowledgement of AI assistance

The Python implementation, validation and analysis scripts were written with the help of Claude (Anthropic) and reviewed by the authors, who take responsibility for the code.
