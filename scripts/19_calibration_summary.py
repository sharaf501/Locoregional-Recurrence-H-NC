"""19 - Summarise the parametric-bootstrap calibration (script 18 replicates)
and produce CALIBRATED intervals for the head & neck fit.

  1. Calibrated deviance threshold = 95th percentile of the generating
     point's deviance across replicates (nominal chi-square(3) value 7.81).
  2. Coverage check: in each replicate, does the calibrated set (points with
     deviance <= threshold) span the generating values of the derived
     quantities? Target about 95%.
  3. Calibrated intervals for the REAL fit:
     (a) set-based: range of derived quantities over real-data grid points
         with deviance <= calibrated threshold;
     (b) basic bootstrap: 2*estimate - [97.5th, 2.5th percentiles] of the
         replicates' best-fit derived quantities (plus their bias).
Result (200 replicates): the calibrated threshold is about 99 (nominal
7.81); likelihood-ratio sets on the simulated grid are not usable (they
span most of the grid). The REPORTED uncertainty is therefore the
parametric bootstrap of the estimates (basic and percentile intervals),
for derived quantities and for the residual-disease parameters, including
the margin effect pi_pos - pi_neg. Caveats: these intervals assume the
model and the grid; their own coverage is not checked (that would need a
double bootstrap).
Outputs: tables/19_calibration_summary.csv, tables/19_hnsc_calibrated_intervals.csv,
         tables/19_bootstrap_parameters.csv
"""
import sys, pathlib, importlib.util, json, glob
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
from fieldrec.fit import GridInterpolator, load_grid_curves, derived_quantities, ResidualCRN
np.seterr(divide="ignore", invalid="ignore")

reps = [json.loads(pathlib.Path(f).read_text()) for f in sorted(glob.glob(str(ROOT / "tables/calibration/rep_*.json")))]
B = len(reps)
if B == 0:
    sys.exit("no replicates in tables/calibration/")
spec = importlib.util.spec_from_file_location("g13", ROOT / "scripts" / "13_pilot_field_grid.py")
g13 = importlib.util.module_from_spec(spec); spec.loader.exec_module(g13)
HP = ROOT / "data" / "derived" / "field_grid_hp"
PTS, CUR = load_grid_curves(HP, g13.grid("full"), g13.key, tq=np.arange(0, 121, 1.0))
EM = GridInterpolator(PTS, CUR, n_fields=1000)
CRN = ResidualCRN(40000, 17)
Q = ["field_risk60", "risk60_neg", "risk60_pos", "resid_share_neg", "resid_share_pos"]

dev = np.array([r["truth_deviance"] for r in reps])
thr = float(np.quantile(dev, 0.95)) if B >= 20 else float("nan")
cols = ["dt", "lu3", "R", "dev", "pi_neg", "pi_pos", "log10_nres_mean", "log10_nres_sd"]

cover = {q: [] for q in Q}
if np.isfinite(thr):
    for r in reps:
        gd = pd.DataFrame(r["grid_dev"], columns=cols)
        s = gd[gd.dev <= thr]
        dv = pd.DataFrame([derived_quantities(row, EM, CRN) for _, row in s.iterrows()])
        for q in Q:
            cover[q].append(dv[q].min() - 1e-9 <= r["derived_truth"][q] <= dv[q].max() + 1e-9)
summ = dict(replicates=B, nominal_threshold=7.81, calibrated_threshold=round(thr, 2),
            frac_truth_dev_above_7p81=round(float(np.mean(dev > 7.81)), 3),
            median_loco_events=float(np.median([r["loco_events"] for r in reps])),
            **{f"coverage_{q}": (round(float(np.mean(cover[q])), 3) if cover[q] else np.nan) for q in Q})
pd.Series(summ).to_csv(ROOT / "tables/19_calibration_summary.csv", header=["value"])
print(pd.Series(summ).to_string())

# real-data calibrated intervals
real = pd.read_csv(ROOT / "tables/17_hnsc_profile_grid.csv")
est = derived_quantities(real.iloc[0], EM, CRN)
rows = []
boot = pd.DataFrame([r["derived_best"] for r in reps])
truth_d = reps[0]["derived_truth"]
for q in Q:
    row = dict(quantity=q, estimate=round(est[q], 3))
    if np.isfinite(thr):
        s = real[real.dev <= thr]
        dv = [derived_quantities(r, EM, CRN)[q] for _, r in s.iterrows()]
        row.update(set_low=round(min(dv), 3), set_high=round(max(dv), 3), set_points=len(s))
    lo, hi = np.quantile(boot[q], [0.025, 0.975])
    row.update(bootstrap_bias=round(float(boot[q].mean() - truth_d[q]), 3),
               basic_ci_low=round(float(max(0.0, 2 * est[q] - hi)), 3),
               basic_ci_high=round(float(min(1.0, 2 * est[q] - lo)), 3),
               pct_ci_low=round(float(lo), 3), pct_ci_high=round(float(hi), 3))
    rows.append(row)
# residual-disease parameters and the margin effect
bp = pd.DataFrame([r["best"] for r in reps])
bp["pi_diff"] = bp.pi_pos - bp.pi_neg
r0 = real.iloc[0]
est_p = dict(pi_neg=r0.pi_neg, pi_pos=r0.pi_pos, pi_diff=r0.pi_pos - r0.pi_neg,
             log10_nres_mean=r0.log10_nres_mean, log10_nres_sd=r0.log10_nres_sd)
prow = []
for k, e in est_p.items():
    lo, hi = np.quantile(bp[k], [0.025, 0.975])
    prow.append(dict(parameter=k, estimate=round(e, 3), bootstrap_mean=round(bp[k].mean(), 3),
                     basic_ci_low=round(2 * e - hi, 3), basic_ci_high=round(2 * e - lo, 3),
                     pct_ci_low=round(lo, 3), pct_ci_high=round(hi, 3)))
best_pts = pd.DataFrame([r["best_point"] for r in reps], columns=["dt", "lu3", "R"])
for col in ("dt", "lu3", "R"):
    vc = best_pts[col].value_counts(normalize=True).sort_index()
    prow.append(dict(parameter=f"grid {col}: share of bootstrap refits",
                     estimate=float(real.iloc[0][col]),
                     bootstrap_mean=None, basic_ci_low=None, basic_ci_high=None,
                     pct_ci_low=float(best_pts[col].quantile(0.025)), pct_ci_high=float(best_pts[col].quantile(0.975)),
                     distribution="; ".join(f"{k:g}: {v:.2f}" for k, v in vc.items())))
pp = pd.DataFrame(prow)
pp.to_csv(ROOT / "tables/19_bootstrap_parameters.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 80)
print(pp.to_string(index=False))
iv = pd.DataFrame(rows)
iv.to_csv(ROOT / "tables/19_hnsc_calibrated_intervals.csv", index=False)
print(iv.to_string(index=False))
