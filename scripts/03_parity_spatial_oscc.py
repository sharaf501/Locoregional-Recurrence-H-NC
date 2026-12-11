"""03 - Parity: Python spatial engine vs the original 2023 C++ fitting code, at
the published Table 1 OSCC parameters; and behaviour of the 2023 objective.

Inputs
  legacy_check/cpp_spatial_OSCC_draws.dat  1000 recurrence times from the
      original Spatial_Structure_Clinical_Fitting.cpp, edited only to (i) fix
      the parameters to the Table 1 OSCC row, (ii) run one trial with
      SRUN = 1000, (iii) use a fixed seed (see legacy_check/README.md).
  data/oscc_quantiles_from_2023_code.csv  clinical recurrence-time quantiles
      hard-coded in the 2023 code (databox[]).

Outputs
  tables/03_parity_spatial_oscc.csv
  tables/03_objective_noise_oscc.csv
  figures/03_oscc_parity_ecdf.png
"""
import sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fieldrec import run_cohort

OSCC = dict(d=3.700, r1=0.901, r2=0.990, rS=8.090, dS=3.700,
            u1=10 ** -2.721, u2=10 ** -2.602, u3=10 ** -3.640)

cpp = np.loadtxt(ROOT / "legacy_check" / "cpp_spatial_OSCC_draws.dat", skiprows=1)[:, 1]
q = pd.read_csv(ROOT / "data" / "oscc_quantiles_from_2023_code.csv")

n_py = 2000
leg = run_cohort(n_py, OSCC, seed=2023, spatial=True, SP=50, detect=5000, legacy=True)["t_rec"]
cor = run_cohort(n_py, OSCC, seed=2024, spatial=True, SP=50, detect=5000, legacy=False)["t_rec"]

rows = []
for name, t in (("python-legacy", leg), ("python-corrected", cor)):
    ks = stats.ks_2samp(t, cpp)
    rows.append(dict(engine=name, n=len(t), n_cpp=len(cpp),
                     median=np.median(t), median_cpp=np.median(cpp),
                     mean=t.mean(), mean_cpp=cpp.mean(),
                     ks_stat=ks.statistic, ks_p=ks.pvalue))
par = pd.DataFrame(rows)
par.to_csv(ROOT / "tables" / "03_parity_spatial_oscc.csv", index=False)
print(par.round(3).to_string(index=False))

# ---- 2023 objective: mean |log2(clinical / simulated)| over filled quantiles
idx = q["index"].to_numpy(); clin = q["months"].to_numpy()
def objective_25(sample):
    s = np.sort(sample)
    return np.mean(np.abs(np.log2(clin / s[idx])))
def objective_large(t):
    sim_q = np.quantile(t, (idx + 1) / 25.0)
    return np.mean(np.abs(np.log2(clin / sim_q)))
rng = np.random.default_rng(7)
noise = []
for name, t in (("cpp", cpp), ("python-legacy", leg), ("python-corrected", cor)):
    reps = np.array([objective_25(rng.choice(t, 25, replace=False)) for _ in range(2000)])
    noise.append(dict(source=name, objective_large_sample=objective_large(t),
                      obj25_median=np.median(reps), obj25_p05=np.quantile(reps, 0.05),
                      obj25_p95=np.quantile(reps, 0.95),
                      frac_25draws_below_2023_threshold_1p5=(reps < 1.5).mean(),
                      table1_reported_SQ=1.033))
noise = pd.DataFrame(noise)
noise.to_csv(ROOT / "tables" / "03_objective_noise_oscc.csv", index=False)
print(noise.round(3).to_string(index=False))

# ---- figure
(ROOT / "figures").mkdir(exist_ok=True)
fig, ax = plt.subplots(figsize=(6.2, 4.2))
for t, lab, c, ls in ((cpp, "Original C++ (n=1000)", "#222222", "-"),
                      (leg, "Python, legacy mode (n=2000)", "#d1495b", "--"),
                      (cor, "Python, corrected (n=2000)", "#00798c", ":")):
    s = np.sort(t)
    ax.step(s, np.arange(1, len(s) + 1) / len(s), where="post", color=c, ls=ls, lw=1.6, label=lab)
ax.scatter(clin, (idx + 1) / 25.0, color="#edae49", zorder=5, s=28,
           label="Clinical quantiles in 2023 code")
ax.set_xscale("log"); ax.set_xlabel("Time to recurrence (months, log scale)")
ax.set_ylabel("Cumulative fraction recurred")
ax.set_title("OSCC, Table 1 parameters: port reproduces the original")
ax.legend(frameon=False, fontsize=8, loc="upper left")
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
fig.tight_layout()
fig.savefig(ROOT / "figures" / "03_oscc_parity_ecdf.png", dpi=200)
