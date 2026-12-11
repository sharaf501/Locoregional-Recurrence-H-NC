"""14 - Check the two cheap components of the Phase 3 pilot likelihood
against the full simulator.

  A. Residual regrowth time (branching-limit formula in fit.residual_cdf) vs
     model2 with residual disease always present and the whole tissue
     excised. Field-derived recurrences still occur (u3 must be > 0 for a
     primary to form), so the residual CDF is estimated by Kaplan-Meier with
     field-derived recurrences as censoring (the two are independent).
  B. Factorisation S = S_F * (1 - pi F_R): model2 with BOTH sources vs the
     product of a field-only run and the residual formula.
Output: tables/14_residual_likelihood_checks.csv
"""
import sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
from fieldrec.model2 import run_cohort2
from fieldrec.fit import residual_cdf, field_survival, ResidualCRN, TGRID
from fieldrec.obs import km_left_truncated, step_eval

rows = []
g = np.log(2) / (25 / 30.4375)
base = dict(d=2.0, r1=1.02, r2=1.04, rS=2 * g, dS=g, u1=1e-3, u2=1e-3)
crn = ResidualCRN(M=40000, seed=1)
for mu, sd in ((1.0, 0.5), (3.0, 1.0), (5.0, 1.0)):
    p = dict(base, u3=10 ** -4.0, R_margin=100.0, pi_neg=1.0, log10_nres_mean=mu, log10_nres_sd=sd)
    sim = run_cohort2(p, 2000, seed=int(1400 + 10 * mu), SP=20, detect=5000, horizon=120.0)
    t = np.where(np.isfinite(sim.t_rec), sim.t_rec, 120.0)
    ts, S = km_left_truncated(np.zeros(len(t)), t, sim.source.to_numpy() == 2)
    F_sim = 1 - step_eval(ts, S, TGRID, left=False)
    F_th = residual_cdf(g, mu, sd, crn)
    dmax = np.max(np.abs(F_sim - F_th))
    rows.append(dict(check="A residual formula vs simulator", setting=f"log10 n ~ N({mu},{sd}); field-censored {np.mean(sim.source == 1):.2f}",
                     max_abs_cdf_diff=round(dmax, 4), tolerance=0.035, passed=bool(dmax < 0.035)))
# B. factorisation
p = dict(base, u3=10 ** -4.5, R_margin=10.0, pi_neg=0.3, log10_nres_mean=3.0, log10_nres_sd=1.0)
# Same seed: identical simulated fields in both runs (fields are drawn before any
# residual randomness), so the comparison is not swamped by field-to-field noise.
both = run_cohort2(p, 400, K=10, seed=1450, horizon=120.0)
field = run_cohort2(dict(p, pi_neg=0.0), 400, K=10, seed=1450, horizon=120.0)
S_pred = field_survival(field.t_rec) * (1 - 0.3 * residual_cdf(g, 3.0, 1.0, crn))
dmax = np.max(np.abs(field_survival(both.t_rec) - S_pred))
rows.append(dict(check="B factorisation S_F x (1 - pi F_R)", setting="4,000 patients each, identical fields",
                 max_abs_cdf_diff=round(dmax, 4), tolerance=0.05, passed=bool(dmax < 0.05)))
out = pd.DataFrame(rows)
out.to_csv(ROOT / "tables/14_residual_likelihood_checks.csv", index=False)
print(out.to_string(index=False))
