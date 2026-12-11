"""18 - Parametric-bootstrap calibration of the head & neck fit (one
replicate per call; cluster array job).

Each replicate:
  1. simulates a cohort like TCGA head & neck from the FITTED model (best
     grid point of script 17 with its residual parameters): fresh field
     simulation (one patient per field, seed 180000 + rep), residual times
     from the branching formula, real margin mix and censoring;
  2. refits it with exactly the script-17 pipeline (256-point grid, local
     interpolation, profile likelihood);
  3. records: deviance of the generating point (calibrates the LR
     threshold), the refit's best point and residual parameters, and the
     derived clinical quantities at the refit's best point (their spread
     across replicates gives bootstrap intervals).

Usage: python3 scripts/18_calibration_bootstrap.py --rep I [--processes 2]
Output: tables/calibration/rep_<I>.json
"""
import sys, pathlib, importlib.util, json, argparse, time, platform
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
from fieldrec.model2 import run_cohort2
from fieldrec.fit import (GridInterpolator, load_grid_curves, profile_grid_emulated, prepare,
                          derived_quantities, synthetic_cohort, ResidualCRN)

ap = argparse.ArgumentParser()
ap.add_argument("--rep", type=int, required=True)
ap.add_argument("--processes", type=int, default=2)
a = ap.parse_args()
out_dir = ROOT / "tables" / "calibration"; out_dir.mkdir(parents=True, exist_ok=True)
fout = out_dir / f"rep_{a.rep}.json"
if fout.exists():
    sys.exit(f"rep {a.rep} already done")
t0 = time.time()
spec = importlib.util.spec_from_file_location("g13", ROOT / "scripts" / "13_pilot_field_grid.py")
g13 = importlib.util.module_from_spec(spec); spec.loader.exec_module(g13)
HP = ROOT / "data" / "derived" / "field_grid_hp"
GRID = g13.grid("full")
PTS, CUR = load_grid_curves(HP, GRID, g13.key, tq=np.arange(0, 121, 1.0))
EM = GridInterpolator(PTS, CUR, n_fields=1000)
CRN = ResidualCRN(40000, 17)

fit = pd.read_csv(ROOT / "tables" / "17_hnsc_profile_grid.csv")
truth = fit.iloc[0].to_dict()
tc = pd.read_csv(ROOT / "data/derived/tcga_cohorts.csv", index_col=0)
real = prepare(tc[(tc.project == "HNSC") & (tc.cohort == "inception")])

rng = np.random.default_rng(18000 + a.rep)
n = len(real["time"])
TF = run_cohort2(g13.params(truth["dt"], truth["lu3"], truth["R"]), int(n * 1.6), K=1,
                 seed=180000 + a.rep, horizon=120.0).t_rec.to_numpy()
data = synthetic_cohort(truth, real, TF, rng)
prof = profile_grid_emulated(data, EM, GRID, processes=a.processes, seed=a.rep)
b = prof.iloc[0].to_dict()
tr = prof[(prof["dt"] == truth["dt"]) & (prof["lu3"] == truth["lu3"]) & (prof["R"] == truth["R"])].iloc[0]
res = dict(rep=a.rep, loco_events=int(data["loco"].sum()),
           truth_point=[truth["dt"], truth["lu3"], truth["R"]],
           truth_deviance=float(tr["dev"]),
           best_point=[b["dt"], b["lu3"], b["R"]],
           best=dict(pi_neg=b["pi_neg"], pi_pos=b["pi_pos"], log10_nres_mean=b["log10_nres_mean"],
                     log10_nres_sd=b["log10_nres_sd"]),
           derived_best=derived_quantities(b, EM, CRN),
           derived_truth=derived_quantities(truth, EM, CRN),
           # deviance and derived values of every point, for calibrated-set coverage later
           grid_dev=prof[["dt", "lu3", "R", "dev", "pi_neg", "pi_pos", "log10_nres_mean",
                          "log10_nres_sd"]].round(5).values.tolist(),
           seconds=round(time.time() - t0, 1), python=platform.python_version(), host=platform.node())
tmp = fout.with_suffix(".tmp")
tmp.write_text(json.dumps(res)); tmp.rename(fout)
print(json.dumps({k: res[k] for k in ("rep", "loco_events", "truth_deviance", "best_point", "seconds")}))
