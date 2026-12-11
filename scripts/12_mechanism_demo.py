"""12 - Mechanism demonstration of the Phase 1 model (ILLUSTRATIVE parameters,
not fitted): how margin-dependent residual disease and the excision radius
shape locoregional recurrence.

Field parameters: the 2023 Table 1 OSCC row for the tissue (d, r1, r2,
u1, u2, u3), but tumour growth decoupled from tissue turnover (rS - dS =
ln2 / 20 days; dS = 1/month). Residual disease: log10(n_res) ~ N(5, 1)
cells, pi_neg = 0.05, pi_pos = 0.5. Excision radius R in {0, 5, 10, 20}
cells on a 50x50 lattice. 300 fields x K=5 patients per setting; 120-month
horizon; half of patients margin-positive.

Panel A: cumulative incidence of locoregional recurrence by source
(residual / field) and margin status (R = 10).
Panel B: field-derived recurrence by 60 months vs excision radius.
Outputs: figures/12_mechanism_demo.png, tables/12_mechanism_demo.csv
"""
import sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fieldrec.model2 import run_cohort2

# Tumour growth decoupled from tissue turnover: net growth rS - dS = ln2 / (20 days),
# the median HNSCC volume doubling time reported pre-radiotherapy (see report).
DT_MONTHS = 20 / 30.4375
BASE = dict(d=3.700, r1=0.901, r2=0.990, rS=1.0 + np.log(2) / DT_MONTHS, dS=1.0,
            u1=10 ** -2.721, u2=10 ** -2.602, u3=10 ** -3.640,
            pi_neg=0.05, pi_pos=0.5, log10_nres_mean=5.0, log10_nres_sd=1.0)
NF, K, H = 300, 5, 120.0
margin = np.tile([0, 1], NF * K // 2)
runs = {}
for i, R in enumerate((0.0, 5.0, 10.0, 20.0)):
    runs[R] = run_cohort2(dict(BASE, R_margin=R), NF, K=K, margin_pos=margin, seed=1200 + i,
                          horizon=H)
grid = np.linspace(0, H, 481)
def cif(df, src=None):
    t = df.t_rec.to_numpy()
    ok = np.isfinite(t) if src is None else (np.isfinite(t) & (df.source.to_numpy() == src))
    return np.array([(ok & (t <= g)).mean() for g in grid])

rows = []
for R, df in runs.items():
    for m in (0, 1):
        g = df[df.margin_pos == m]
        t = g.t_rec
        rows.append(dict(R_margin=R, margin="positive" if m else "negative", n=len(g),
                         loco_12mo=(t <= 12).mean().round(3), loco_60mo=(t <= 60).mean().round(3),
                         residual_60mo=((t <= 60) & (g.source == 2)).mean().round(3),
                         field_60mo=((t <= 60) & (g.source == 1)).mean().round(3),
                         field_median_dist_cells=g.dist[(g.source == 1) & (g.dist >= 0)].median()))
tab = pd.DataFrame(rows)
tab.to_csv(ROOT / "tables/12_mechanism_demo.csv", index=False)
print(tab.to_string(index=False))

COL = {"residual": "#257de0", "field": "#f47230"}
fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.1), gridspec_kw=dict(width_ratios=[1.35, 1]))
df = runs[10.0]
ends = []
for m, ls in ((1, "-"), (0, "--")):
    g = df[df.margin_pos == m]
    for src, key in ((2, "residual"), (1, "field")):
        y = cif(g, src)
        a.plot(grid, y, color=COL[key], ls=ls, lw=2)
        ends.append([y[-1], f"{key}, margin {'+' if m else '-'}"])
ends.sort()
for k in range(1, len(ends)):
    ends[k][0] = max(ends[k][0], ends[k - 1][0] + 0.025)
for y, lab in ends:
    a.text(H + 2, y, lab, fontsize=8, va="center", color="#191919")
a.set_xlim(0, H); a.set_xticks(range(0, 121, 24))
a.set_title("A  Locoregional recurrence by source (excision radius 10 cells)", loc="left", fontsize=10)
a.set_xlabel("Months after surgery", fontsize=9, color="#666666")
a.set_ylabel("Cumulative incidence (no competing events)", fontsize=9, color="#666666")
a.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
Rs = sorted(runs)
for m, mk in ((0, "o"), (1, "s")):
    y = [tab[(tab.R_margin == R) & (tab.margin == ("positive" if m else "negative"))].field_60mo.iloc[0] for R in Rs]
    b.plot(Rs, y, marker=mk, ms=8, color=COL["field"], lw=2, ls="--" if m == 0 else "-")
    b.text(Rs[-1] + 0.6, y[-1], f"margin {'+' if m else '-'}", fontsize=8, va="center", color="#191919")
b.set_title("B  Field-derived recurrence by 60 months", loc="left", fontsize=10)
b.set_xlabel("Excision radius (cells; lattice 50 x 50)", fontsize=9, color="#666666")
b.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
b.set_xticks(Rs); b.set_ylim(bottom=0)
for ax in (a, b):
    ax.grid(axis="y", color="#e6e6e6", lw=0.8); ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(colors="#666666", labelsize=8)
fig.text(0.01, -0.03, "Illustrative, not fitted: tissue parameters from the 2023 Table 1 OSCC row; tumour doubling time 20 days; residual "
         "disease log10(cells) ~ N(5, 1), present with probability 5% (margin -) or 50% (margin +). 1,500 simulated patients per setting.",
         fontsize=7.5, color="#666666")
fig.tight_layout()
fig.savefig(ROOT / "figures/12_mechanism_demo.png", dpi=200, bbox_inches="tight")
