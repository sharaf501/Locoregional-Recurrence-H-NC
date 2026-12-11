"""22 - Parametric-bootstrap calibration for the COVARIATE residual model
(script 21, model B), one replicate per call (cluster array job).

Each replicate simulates a cohort from the fitted model B (best grid point,
its beta coefficients and residual-size distribution), resampling patients'
covariate rows (margin, adjuvant RT, RT unknown, stage) from the real cohort,
then refits model B on the grid. Records the generating point's deviance,
the refit's best point, beta coefficients and group residual probabilities.

Usage: python3 scripts/22_calibration_bootstrap_X.py --cancer hnsc --model B --rep I [--processes 2]
Output: tables/calibration_<cancer>_<model>/rep_<I>.json
"""
import sys, pathlib, importlib.util, json, argparse, time, platform
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
from fieldrec.model2 import run_cohort2
from fieldrec.fit import GridInterpolator, load_grid_curves, prepare_X, profile_grid_X, synthetic_cohort_X

ap = argparse.ArgumentParser()
ap.add_argument("--cancer", default="hnsc", choices=["hnsc", "nsclc", "thca"])
ap.add_argument("--model", default="B", choices=["A", "B", "C"])
ap.add_argument("--rep", type=int, required=True)
ap.add_argument("--processes", type=int, default=2)
ap.add_argument("--grid", default="full", choices=["full", "full2"])
ap.add_argument("--test-subset", type=int, default=0,
                help="TESTING ONLY: fit just N grid points (incl. the generating point); output goes to a _test folder")
a = ap.parse_args()
out_dir = ROOT / "tables" / (f"calibration_{a.cancer}_{a.model}" + ("_test" if a.test_subset else ""))
out_dir.mkdir(parents=True, exist_ok=True)
fout = out_dir / f"rep_{a.rep}.json"
if fout.exists():
    sys.exit(f"rep {a.rep} already done")
t0 = time.time()
LABEL = {"hnsc": "Head & neck", "nsclc": "NSCLC (TCGA)", "thca": "Thyroid"}[a.cancer]
COVS = {"A": ["margin_pos"], "B": ["margin_pos", "adj_rt_yes", "adj_rt_unknown", "advanced_stage"],
        "C": ["margin_pos", "adj_rt_yes", "adj_rt_unknown", "advanced_stage", "oral_cavity"]}[a.model]
spec = importlib.util.spec_from_file_location("g13", ROOT / "scripts" / "13_pilot_field_grid.py")
g13 = importlib.util.module_from_spec(spec); spec.loader.exec_module(g13)
HP = ROOT / "data" / "derived" / "field_grid_hp"
GRID = g13.grid(a.grid)
PTS, CUR = load_grid_curves(HP, GRID, g13.key, tq=np.arange(0, 121, 1.0))
EM = GridInterpolator(PTS, CUR, n_fields=1000)

fit = pd.read_csv(ROOT / "tables" / f"21_{a.cancer}_{a.model}_profile.csv")
truth = fit.iloc[0]
names = ["intercept"] + COVS
beta = np.array([truth[f"beta_{n}"] for n in names])
tc = pd.read_csv(ROOT / "data/derived/tcga_cohorts.csv", index_col=0)
real = prepare_X(tc[(tc.cancer == LABEL) & (tc.cohort == "inception")], COVS)

rng = np.random.default_rng(22000 + a.rep)
n = len(real["time"])
TF = run_cohort2(g13.params(truth["dt"], truth["lu3"], truth["R"]), int(n * 1.5), K=1,
                 seed=220000 + a.rep, horizon=120.0).t_rec.to_numpy()
data = synthetic_cohort_X(beta, truth["log10_nres_mean"], truth["log10_nres_sd"], truth["dt"], real, TF, rng)
FIT_GRID = GRID
if a.test_subset:
    tp = (truth["dt"], truth["lu3"], truth["R"])
    FIT_GRID = [q for q in GRID if q == tp] + [q for q in GRID if q != tp][: a.test_subset - 1]
prof = profile_grid_X(data, EM, FIT_GRID, processes=a.processes, seed=a.rep)
b = prof.iloc[0]
tr = prof[(prof["dt"] == truth["dt"]) & (prof["lu3"] == truth["lu3"]) & (prof["R"] == truth["R"])].iloc[0]
res = dict(rep=a.rep, cancer=a.cancer, model=a.model, loco_events=int(data["loco"].sum()),
           truth_point=[float(truth["dt"]), float(truth["lu3"]), float(truth["R"])],
           truth_deviance=float(tr["dev"]), best_point=[float(b["dt"]), float(b["lu3"]), float(b["R"])],
           beta_truth=dict(zip(names, beta.tolist())),
           beta_best={nm: float(b[f"beta_{nm}"]) for nm in names},
           nres_best=[float(b["log10_nres_mean"]), float(b["log10_nres_sd"])],
           seconds=round(time.time() - t0, 1), python=platform.python_version(), host=platform.node())
tmp = fout.with_suffix(".tmp"); tmp.write_text(json.dumps(res)); tmp.rename(fout)
print(json.dumps({k: res[k] for k in ("rep", "loco_events", "truth_deviance", "best_point", "beta_best", "seconds")}))
