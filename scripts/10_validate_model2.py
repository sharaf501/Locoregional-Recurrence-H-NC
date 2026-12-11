"""10 - Validate the Phase 1 model (src/fieldrec/model2.py) and the
observation model (src/fieldrec/obs.py).

  A. Regression: with no excision (R_margin < 0), no residual disease and
     synchronous foci discarded, model2 reproduces the validated Phase 0
     engine (corrected mode).
  B. Homogeneous-tissue skip is exact: identical distributions with and
     without it (initiation and recurrence times).
  C. Residual disease, analytic: (i) n_res >= detect gives exactly
     ln(actual/n_res)/(rS-dS); (ii) n_res = 3 < detect gives extinction
     probability (dS/rS)^3 (no field cancers: u3 = 0 after surgery).
     (iii) log-normal residual burden gives the predicted spread of times.
  D. Whole-tissue excision resets the field: recurrence time has the same
     distribution as time to the primary from a normal tissue.
  E. Field reuse (K patients per field) leaves the marginal distribution
     unchanged.
  F. Horizon truncation leaves the distribution below the horizon unchanged.
  G. Observation model: on synthetic data with independent latent
     locoregional and competing times, the model-implied CIF matches the
     Aalen-Johansen estimate from the censored data.

Small lattices (20x20 to 30x30) and fast parameters keep run time short;
the logic tested does not depend on lattice size.
Output: tables/10_model2_validation.csv
"""
import sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
from scipy import stats
from fieldrec import run_cohort
from fieldrec.model2 import run_cohort2
from fieldrec.obs import competing_survival, loco_cif_from_sim

rows = []
def add(test, detail, value, expected, ok):
    rows.append(dict(test=test, detail=detail, value=value, expected=expected, passed=bool(ok)))
    print(f"{'PASS' if ok else 'FAIL'}  {test}: {detail} -> {value} (expected {expected})")

P = dict(d=1.0, r1=1.0, r2=1.1, rS=1.5, dS=1.0, u1=1e-3, u2=1e-3, u3=1e-3,
         R_margin=-1.0, pi_neg=0.0, pi_pos=0.0, n_res=1)
SP = 20; n = 1500

# A. regression vs Phase 0 engine
v1 = run_cohort(n, P, seed=101, spatial=True, SP=SP, legacy=False)["t_rec"]
v2 = run_cohort2(P, n, seed=102, SP=SP, keep_foci=False).t_rec.to_numpy()
ks = stats.ks_2samp(v1, v2)
add("A regression vs Phase 0", f"KS p (n={n} each); medians {np.median(v1):.1f} vs {np.median(v2):.1f}",
    round(ks.pvalue, 3), "> 0.01", ks.pvalue > 0.01)

# B. skip exactness (low u1 so the tissue is often homogeneous)
Pb = dict(P, u1=1e-4)
a = run_cohort2(Pb, n, seed=103, SP=SP, use_skip=True)
b = run_cohort2(Pb, n, seed=104, SP=SP, use_skip=False)
for col in ("t_detect", "t_rec"):
    ks = stats.ks_2samp(a[col], b[col])
    add("B homogeneous skip exact", f"{col} KS p", round(ks.pvalue, 3), "> 0.01", ks.pvalue > 0.01)

# C. residual disease analytic
Pc = dict(P, u3=1e-3, pi_neg=1.0, n_res=20000)
c = run_cohort2(dict(Pc, R_margin=100.0), 200, seed=105, SP=SP)
exact = np.log(1e9 / 20000) / (Pc["rS"] - Pc["dS"])
add("C residual, n_res >= detect", "max |t - ln(actual/n_res)/(rS-dS)|",
    float(np.abs(c.t_rec - exact).max()), "< 1e-9", np.abs(c.t_rec - exact).max() < 1e-9)
# n_res = 3: whole field excised; the horizon leaves time for a surviving residual
# clone to regrow (stochastic to `detect`, then Tg2 deterministic) while few
# field-derived cancers can arise from the reset tissue. A residual clone counts as
# extinct unless it is the first to recur, so P(not residual) lies between
# (dS/rS)^3 and (dS/rS)^3 + P(field recurrence first).
Pc2 = dict(P, pi_neg=1.0, n_res=3, R_margin=100.0)
Tg2 = np.log(1e9 / (2 * SP * SP)) / (P["rS"] - P["dS"])
c2 = run_cohort2(Pc2, 4000, seed=106, SP=SP, horizon=Tg2 + 30.0)
not_res = (c2.source != 2).mean(); expected = (P["dS"] / P["rS"]) ** 3
field_first = (c2.source == 1).mean()
se = np.sqrt(expected * (1 - expected) / len(c2))
add("C residual, n_res = 3", f"P(residual not first to recur) vs (dS/rS)^3; field-first {field_first:.4f}",
    round(not_res, 4), f"[{expected:.4f}, {expected + field_first:.4f}] +/- {1.96*se:.4f}",
    expected - 1.96 * se <= not_res <= expected + field_first + 1.96 * se)

# C3. log-normal residual burden: if every n_res >= detect, t = ln(actual/n_res)/(rS-dS)
# is Normal with sd = ln(10) * log10_nres_sd / (rS - dS)
Pc3 = dict(P, pi_neg=1.0, log10_nres_mean=6.0, log10_nres_sd=0.5, R_margin=100.0)
c3 = run_cohort2(Pc3, 3000, seed=112, SP=SP)
sd_exp = np.log(10) * 0.5 / (P["rS"] - P["dS"])
mean_exp = (np.log(1e9) - np.log(10) * 6.0) / (P["rS"] - P["dS"])
ok3 = abs(c3.t_rec.mean() - mean_exp) < 0.05 * mean_exp and abs(c3.t_rec.std() / sd_exp - 1) < 0.06
add("C residual, log-normal burden", f"mean {c3.t_rec.mean():.3f} (exp. {mean_exp:.3f}); sd ratio",
    round(c3.t_rec.std() / sd_exp, 3), "1 +/- 0.06 (rounding to whole cells, n_res >= 1)", ok3)

# D. whole-tissue excision resets the field
d1 = run_cohort2(dict(P, R_margin=100.0), n, seed=107, SP=SP)
ks = stats.ks_2samp(d1.t_rec, d1.t_detect)
add("D whole-field excision", "KS p, recurrence vs primary time", round(ks.pvalue, 3), "> 0.01", ks.pvalue > 0.01)

# E. field reuse
e1 = run_cohort2(dict(P, R_margin=4.0), 1500, K=1, seed=108, SP=SP)
e2 = run_cohort2(dict(P, R_margin=4.0), 150, K=10, seed=109, SP=SP)
m1, m2 = np.log(e1.t_rec).mean(), np.log(e2.t_rec).mean()
cl = np.log(e2.t_rec).groupby(e2.field_id).mean()
se = np.sqrt(np.log(e1.t_rec).var() / len(e1) + cl.var() / len(cl))   # cluster-robust
z = (m2 - m1) / se
add("E field reuse (K=10)", f"mean log t_rec {m1:.3f} vs {m2:.3f}; cluster-robust z",
    round(z, 2), "|z| < 2.5", abs(z) < 2.5)

# F. horizon truncation
H = float(np.quantile(e1.t_rec, 0.6))
f1 = run_cohort2(dict(P, R_margin=4.0), 1500, seed=110, SP=SP, horizon=H)
fin = f1.t_rec[np.isfinite(f1.t_rec)]
p_trunc, p_full = np.isfinite(f1.t_rec).mean(), (e1.t_rec <= H).mean()
se = np.sqrt(0.24 * 2 / 1500)
add("F horizon truncation", f"P(T <= horizon) {p_trunc:.3f} vs untruncated {p_full:.3f}",
    round((p_trunc - p_full) / se, 2), "|z| < 2.5", abs(p_trunc - p_full) / se < 2.5)
ks = stats.ks_2samp(fin, e1.t_rec[e1.t_rec <= H])
add("F horizon truncation", "KS p below horizon", round(ks.pvalue, 3), "> 0.01", ks.pvalue > 0.01)

# G. observation model on synthetic data
rng = np.random.default_rng(111)
m = 20000
T = 30 * rng.weibull(1.3, m); C = rng.exponential(60, m); A = rng.uniform(12, 96, m)
L = 3.0
time = np.minimum.reduce([T, C, A])
cause = np.where(time == T, "locoregional", np.where(time == C, "death", "censored"))
keep = time > L
time, cause = time[keep], cause[keep]
entry = np.full(len(time), L)
ts, S = competing_survival(entry, time, cause)
grid = np.array([12.0, 36.0, 60.0])
cif_model = loco_cif_from_sim(T, grid, ts, S, landmark=L)
# Aalen-Johansen from the censored data
import importlib.util
spec = importlib.util.spec_from_file_location("s08", ROOT / "scripts" / "08_competing_risks_descriptive.py")
src = (ROOT / "scripts" / "08_competing_risks_descriptive.py").read_text()
aj_src = src[src.index("def aalen_johansen"):src.index("# ---- estimator checks")]
ns = {"np": np}; exec(aj_src, ns)
aj = ns["aalen_johansen"](entry, time, cause, ["locoregional", "death"], grid)["locoregional"]
diff = np.abs(cif_model - aj).max()
add("G observation model", f"max |model CIF - Aalen-Johansen| at 1/3/5 y; AJ = {np.round(aj, 3)}",
    round(float(diff), 4), "< 0.01", diff < 0.01)

out = pd.DataFrame(rows)
out.to_csv(ROOT / "tables" / "10_model2_validation.csv", index=False)
print(f"\n{out.passed.sum()}/{len(out)} checks passed")
