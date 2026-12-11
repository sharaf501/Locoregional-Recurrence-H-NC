"""15 - Synthetic identifiability test for the Phase 3 pilot.

Simulate TCGA-HNSC-like cohorts from KNOWN parameters, fit them with exactly
the pipeline used on real data (field grid + profile likelihood), and check
what is recovered.

Truth: doubling time 40 days, log10 u3 = -5.0, excision radius 10 cells
(a grid point), pi_neg = 0.08, pi_pos = 0.30, log10 n_res ~ N(4.0, 1.0).
Cohort: 362 patients with the real HNSC margin mix (51 margin-positive);
landmark 3 months. Field-derived times come from a FRESH simulation (one
field per patient, new seeds), not from the cached grid, to avoid fitting
data to the very sample used by the model. Censoring (distant recurrence,
death, loss to follow-up) is drawn from the real cohort's distribution of
non-locoregional exit times (Kaplan-Meier with locoregional events censored).
3 replicate cohorts per truth. Second truth (--truthB): doubling time 25
days, log10 u3 = -5.5, radius 5 cells, pi_neg = 0.15, pi_pos = 0.45,
log10 n_res ~ N(5.0, 0.7).

The field survival curve S_F is taken from a polynomial emulator fitted
across all 120 grid points (fit.FieldEmulator), not from each point's own
600-patient sample: a first run using per-point samples rejected the truth
(deviance 37-86) because Monte Carlo noise was treated as signal.

Recovered if: the true field grid point lies inside the 95% likelihood-ratio
set (deviance <= 7.81, chi-square 3 df), and residual estimates at the best
point are reported against the truth.
Output: tables/15_synthetic_identifiability.csv, tables/15_synthetic_grid_rep*.csv
"""
import sys, pathlib, importlib.util
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
from fieldrec.model2 import run_cohort2
from fieldrec.fit import (residual_cdf, ResidualCRN, prepare, TGRID, FieldEmulator,
                          GridInterpolator, load_grid_curves, profile_grid_emulated)
from fieldrec.obs import km_left_truncated

spec = importlib.util.spec_from_file_location("g13", ROOT / "scripts" / "13_pilot_field_grid.py")
g13 = importlib.util.module_from_spec(spec); spec.loader.exec_module(g13)

# GRID = "hp" (default): high-precision cluster grid (1,000 independent fields per
# point) with local interpolation. GRID = "pilot": original 60-field grid with
# the cubic emulator (kept for the record; it fails, see the report).
GRID = "pilot" if "--pilot" in sys.argv else "hp"
if GRID == "hp":
    HP = ROOT / "data" / "derived" / "field_grid_hp"
    PTS, CUR = load_grid_curves(HP, g13.grid(), g13.key, tq=np.arange(0, 121, 1.0))
    EM = GridInterpolator(PTS, CUR, n_fields=1000)
else:
    PTS, CUR = load_grid_curves(g13.OUT, g13.grid(), g13.key)
    EM = FieldEmulator(PTS, CUR, n_eff=120.0)
PFX = ("15hp" if GRID == "hp" else "15") + ("B" if "--truthB" in sys.argv else "")
TRUTH = dict(dt=40, lu3=-5.0, R=10.0, pi_neg=0.08, pi_pos=0.30, mu=4.0, sd=1.0)
if "--truthB" in sys.argv:   # second truth: faster growth, rarer transformation, narrow margin
    TRUTH = dict(dt=25, lu3=-5.5, R=5.0, pi_neg=0.15, pi_pos=0.45, mu=5.0, sd=0.7)
tc = pd.read_csv(ROOT / "data/derived/tcga_cohorts.csv", index_col=0)
real = prepare(tc[(tc.project == "HNSC") & (tc.cohort == "inception")])
n, n_pos = len(real["time"]), int(real["margin_pos"].sum())
# censoring distribution from the real cohort (locoregional events censored)
ts, S = km_left_truncated(np.full(n, 3.0), real["time"], ~real["loco"])
def draw_C(rng, m):
    u = rng.random(m)
    idx = np.searchsorted(-S, -u, side="left")   # first time S <= u
    return np.where(idx < len(ts), ts[np.minimum(idx, len(ts) - 1)], real["time"].max())

g = np.log(2) / (TRUTH["dt"] / 30.4375)
def draw_TR(rng, m, pi):
    crn = ResidualCRN(m, int(rng.integers(1e9)))
    # inverse-CDF sampling from the validated residual formula
    F = residual_cdf(g, TRUTH["mu"], TRUTH["sd"], ResidualCRN(40000, int(rng.integers(1e9))))
    u = rng.random(m)
    T = np.interp(u, F, TGRID, right=np.inf)
    T[u > F[-1]] = np.inf
    T[rng.random(m) >= pi] = np.inf
    return T

import json
def summarise(rep, prof, meta):
    best = prof.iloc[0]
    tr = prof[(prof["dt"] == TRUTH["dt"]) & (prof["lu3"] == TRUTH["lu3"]) & (prof["R"] == TRUTH["R"])].iloc[0]
    inset = prof[prof["dev"] <= 7.81]
    return dict(rep=rep, n=meta["n"], loco_events=meta["loco_events"],
                best_dt=best["dt"], best_lu3=best["lu3"], best_R=best["R"],
                truth_deviance=round(tr["dev"], 2), truth_in_95_set=bool(tr["dev"] <= 7.81),
                n_points_in_95_set=len(inset), of_points=len(prof),
                dt_range_in_set=f"{inset['dt'].min()}-{inset['dt'].max()}",
                lu3_range_in_set=f"{inset['lu3'].min()}-{inset['lu3'].max()}",
                R_range_in_set=f"{inset['R'].min()}-{inset['R'].max()}",
                pi_neg_at_best=round(best["pi_neg"], 3), pi_pos_at_best=round(best["pi_pos"], 3),
                mu_at_best=round(best["log10_nres_mean"], 2), sd_at_best=round(best["log10_nres_sd"], 2),
                pi_neg_at_truth=round(tr["pi_neg"], 3), pi_pos_at_truth=round(tr["pi_pos"], 3),
                mu_at_truth=round(tr["log10_nres_mean"], 2), sd_at_truth=round(tr["log10_nres_sd"], 2))


results = []
for rep in range(3):
    gfile = ROOT / f"tables/{PFX}_synthetic_grid_rep{rep}.csv"
    mfile = ROOT / f"tables/{PFX}_synthetic_meta_rep{rep}.json"
    if gfile.exists() and mfile.exists():          # resumable: reuse a finished replicate
        prof = pd.read_csv(gfile); meta = json.loads(mfile.read_text())
        results.append(summarise(rep, prof, meta)); continue
    reps = [a for a in sys.argv[1:] if not a.startswith("--")]
    if reps and str(rep) not in reps[0].split(","):
        continue
    rng = np.random.default_rng(1500 + rep)
    p = g13.params(TRUTH["dt"], TRUTH["lu3"], TRUTH["R"])
    pool_n = int(n * 1.6)
    TF = run_cohort2(p, pool_n, K=1, seed=15000 + 100 * rep, horizon=120.0).t_rec.to_numpy()
    mpos = np.r_[np.ones(n_pos, bool), np.zeros(pool_n - n_pos, bool)]
    T = np.minimum(TF, np.where(mpos, draw_TR(rng, pool_n, TRUTH["pi_pos"]),
                                draw_TR(rng, pool_n, TRUTH["pi_neg"])))
    C = draw_C(rng, pool_n)
    time = np.minimum(T, C); loco = T <= C
    ok = time > 3.0
    pos_idx = np.where(ok & mpos)[0][:n_pos]; neg_idx = np.where(ok & ~mpos)[0][: n - n_pos]
    idx = np.r_[pos_idx, neg_idx]
    data = dict(time=np.minimum(time[idx], 120.0), loco=loco[idx] & (time[idx] <= 120.0),
                margin_pos=mpos[idx])
    prof = profile_grid_emulated(data, EM, g13.grid(), seed=rep)
    prof.to_csv(gfile, index=False)
    meta = dict(n=int(len(idx)), loco_events=int(data["loco"].sum()))
    mfile.write_text(json.dumps(meta))
    results.append(summarise(rep, prof, meta))
    print(results[-1], flush=True)

out = pd.DataFrame(results)
out.to_csv(ROOT / f"tables/{PFX}_synthetic_identifiability.csv", index=False)
pd.set_option("display.width", 250)
print(out.T.to_string())
