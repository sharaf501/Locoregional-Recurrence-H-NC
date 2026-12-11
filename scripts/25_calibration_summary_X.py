"""25 - Summarise the parametric-bootstrap calibration of a covariate model
(script 22 replicates; e.g. head & neck model C) and give calibrated
(percentile bootstrap) intervals for the real fit (script 21).

Reported: logit coefficients; residual-disease probability for clinically
named patient profiles; 5-year field-derived risk; distribution of the
refits' best grid points; bias (bootstrap mean - generating value).
Same caveats as script 19: intervals assume the model and the grid; their
own coverage is not checked.

Usage: python3 scripts/25_calibration_summary_X.py --cancer hnsc --model C
Outputs: tables/25_<cancer>_<model>_coefficients.csv, _profiles.csv, _summary.csv
"""
import sys, pathlib, importlib.util, json, glob, argparse
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
from fieldrec.fit import GridInterpolator, load_grid_curves, TGRID

ap = argparse.ArgumentParser()
ap.add_argument("--cancer", default="hnsc"); ap.add_argument("--model", default="C")
a = ap.parse_args()
reps = [json.loads(pathlib.Path(f).read_text())
        for f in sorted(glob.glob(str(ROOT / f"tables/calibration_{a.cancer}_{a.model}/rep_*.json")))]
fit = pd.read_csv(ROOT / f"tables/21_{a.cancer}_{a.model}_profile.csv").iloc[0]
names = list(reps[0]["beta_truth"].keys())
expit = lambda z: 1 / (1 + np.exp(-z))
spec = importlib.util.spec_from_file_location("g13", ROOT / "scripts" / "13_pilot_field_grid.py")
g13 = importlib.util.module_from_spec(spec); spec.loader.exec_module(g13)
HP = ROOT / "data" / "derived" / "field_grid_hp"
PTS, CUR = load_grid_curves(HP, g13.grid("full"), g13.key, tq=np.arange(0, 121, 1.0))
EM = GridInterpolator(PTS, CUR, n_fields=1000)

def field60(dt, lu3, R, L=3.0):
    SF = EM.predict(dt, lu3, R)
    return 1 - SF[np.searchsorted(TGRID, 60.0)] / np.interp(L, TGRID, SF)

B = pd.DataFrame([r["beta_best"] for r in reps])
tru = reps[0]["beta_truth"]
rows = []
for n in names:
    lo, hi = np.quantile(B[n], [0.025, 0.975])
    rows.append(dict(term=n, estimate=round(fit[f"beta_{n}"], 3), odds_ratio=round(np.exp(fit[f"beta_{n}"]), 2),
                     ci_low=round(lo, 3), ci_high=round(hi, 3), or_ci_low=round(np.exp(lo), 2), or_ci_high=round(np.exp(hi), 2),
                     bootstrap_bias=round(B[n].mean() - tru[n], 3)))
coef = pd.DataFrame(rows)

# named profiles (only terms present in the model are used)
PROFILES = {
    "larynx/oropharynx, stage I-II, R0, no adjuvant RT": dict(),
    "larynx/oropharynx, stage III-IV, R0, adjuvant RT": dict(advanced_stage=1, adj_rt_yes=1),
    "larynx/oropharynx, stage III-IV, R1, adjuvant RT": dict(advanced_stage=1, adj_rt_yes=1, margin_pos=1),
    "oral cavity, stage I-II, R0, no adjuvant RT": dict(oral_cavity=1),
    "oral cavity, stage III-IV, R0, adjuvant RT": dict(oral_cavity=1, advanced_stage=1, adj_rt_yes=1),
    "oral cavity, stage III-IV, R1, adjuvant RT": dict(oral_cavity=1, advanced_stage=1, adj_rt_yes=1, margin_pos=1),
}
def pi_of(beta, prof):
    z = beta["intercept"] + sum(beta.get(k, 0.0) * v for k, v in prof.items() if k in beta)
    return expit(z)
prow = []
for lab, prof in PROFILES.items():
    if any(k not in names for k in prof):
        continue
    est = pi_of({n: fit[f"beta_{n}"] for n in names}, prof)
    bs = np.array([pi_of(r["beta_best"], prof) for r in reps])
    prow.append(dict(profile=lab, p_residual=round(est, 3), ci_low=round(np.quantile(bs, .025), 3),
                     ci_high=round(np.quantile(bs, .975), 3)))
profs = pd.DataFrame(prow)

dev = np.array([r["truth_deviance"] for r in reps])
bp = pd.DataFrame([r["best_point"] for r in reps], columns=["dt", "lu3", "R"])
f60 = np.array([field60(*r["best_point"]) for r in reps])
summ = dict(replicates=len(reps), median_events=float(np.median([r["loco_events"] for r in reps])),
            truth_dev_median=round(float(np.median(dev)), 2), truth_dev_p95=round(float(np.quantile(dev, .95)), 2),
            frac_truth_dev_above_7p81=round(float(np.mean(dev > 7.81)), 3),
            field_risk60_estimate=round(field60(fit["dt"], fit["lu3"], fit["R"]), 3),
            field_risk60_ci=[round(float(np.quantile(f60, .025)), 3), round(float(np.quantile(f60, .975)), 3)],
            dt_refits=bp["dt"].value_counts(normalize=True).sort_index().round(2).to_dict(),
            lu3_refits=bp["lu3"].value_counts(normalize=True).sort_index().round(2).to_dict(),
            R_refits=bp["R"].value_counts(normalize=True).sort_index().round(2).to_dict(),
            log10_nres_estimate=round(fit.log10_nres_mean, 2),
            log10_nres_ci=[round(float(np.quantile([r["nres_best"][0] for r in reps], q)), 2) for q in (.025, .975)])
pfx = ROOT / f"tables/25_{a.cancer}_{a.model}"
coef.to_csv(f"{pfx}_coefficients.csv", index=False); profs.to_csv(f"{pfx}_profiles.csv", index=False)
pd.Series({k: str(v) for k, v in summ.items()}).to_csv(f"{pfx}_summary.csv", header=["value"])
pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 70)
print(coef.to_string(index=False)); print(); print(profs.to_string(index=False)); print()
for k, v in summ.items(): print(f"{k}: {v}")
