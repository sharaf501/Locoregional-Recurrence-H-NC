"""26 - HANCOCK: locoregional recurrence by closest margin distance.

Purpose: the excision radius R is not identified from TCGA (binary margin
only). HANCOCK records the closest resection margin in cm. If wider
clearance removes more of the surrounding field, locoregional risk
should fall with distance among margin-negative patients. Descriptive.

Groups (the usual head & neck convention): involved (0 cm, margin
positive), <1 mm, 1-4 mm ("close"), >=5 mm ("clear"). The recorded value
0.5 cm is heaped (176 patients, 132 oropharynx), so it is read as
">=5 mm" and finer distances above 5 mm are not used.
Three margin-negative patients recorded as 0 cm are put in <1 mm.

Outputs: tables/26_margin_distance_cif.csv, tables/26_margin_distance_cox.csv,
figures/26_margin_distance.png
Analysis: Aalen-Johansen CIF (distant recurrence and death competing; 300
bootstrap resamples); cause-specific Cox for locoregional recurrence
(delayed entry), adjusted for subsite, stage III-IV and adjuvant RT.
"""
import sys, pathlib, warnings
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from lifelines import CoxPHFitter
from fieldrec.fit import aj_loco_cif
warnings.filterwarnings("ignore")

h = pd.read_csv(ROOT / "data/derived/hancock_cohort.csv", index_col=0)
h = h[h.margin.isin(["negative", "positive"])].copy()
cm = pd.to_numeric(h.closest_margin_cm.replace("<0.1", "0.05"), errors="coerce")
grp = pd.Series(pd.NA, index=h.index, dtype="object")
grp[h.margin.eq("positive")] = "involved"
neg = h.margin.eq("negative")
grp[neg & (cm < 0.1)] = "<1 mm"
grp[neg & (cm >= 0.1) & (cm < 0.5)] = "1-4 mm"
grp[neg & (cm >= 0.5)] = ">=5 mm"
h["mgroup"] = grp
ORDER = ["involved", "<1 mm", "1-4 mm", ">=5 mm"]
print("margin-distance groups:", h.mgroup.value_counts(dropna=False).to_dict())

L, grid = 3.0, np.arange(3.0, 120.01, 0.5)
t_all = np.minimum(h.time_months.to_numpy(), 120.0)
h["loco"] = (h.event.eq("recurrence") & h.rec_site.eq("locoregional") & (h.time_months <= 120)).astype(int)
h["comp"] = ((h.event.eq("death") | (h.event.eq("recurrence") & ~h.rec_site.eq("locoregional"))) & (h.time_months <= 120)).astype(int)
h["t"] = t_all
rng = np.random.default_rng(2626)
rows, curves = [], {}
for g in ORDER:
    s = h[h.mgroup.eq(g)]
    t, lo_, co = s.t.to_numpy(), s.loco.to_numpy().astype(bool), s.comp.to_numpy().astype(bool)
    cif = aj_loco_cif(t, lo_, co, grid)
    bo = np.array([aj_loco_cif(t[b], lo_[b], co[b], grid) for b in (rng.choice(len(s), len(s)) for _ in range(300))])
    lo, hi = np.quantile(bo, [.025, .975], axis=0)
    curves[g] = (cif, lo, hi, len(s), int(lo_.sum()))
    for m in (12, 24, 60):
        j = np.searchsorted(grid, m)
        rows.append(dict(group=g, n=len(s), loco_events=int(lo_.sum()), oral_cavity_pct=round(100 * s.subsite.eq("Oral_Cavity").mean(), 1),
                         oropharynx_pct=round(100 * s.subsite.eq("Oropharynx").mean(), 1),
                         month=m, cif=round(cif[j], 3), ci_low=round(lo[j], 3), ci_high=round(hi[j], 3)))
cift = pd.DataFrame(rows)
cift.to_csv(ROOT / "tables/26_margin_distance_cif.csv", index=False)
print(cift.to_string(index=False))

# cause-specific Cox, delayed entry; reference >=5 mm
d = h[h.mgroup.notna()].copy()
X = pd.DataFrame({"involved": d.mgroup.eq("involved"), "lt1mm": d.mgroup.eq("<1 mm"), "mm1to4": d.mgroup.eq("1-4 mm"),
                  "oral_cavity": d.subsite.eq("Oral_Cavity"), "larynx": d.subsite.eq("Larynx"),
                  "hypopharynx": d.subsite.eq("Hypopharynx"), "stage_III_IV": d.stage.isin(["III", "IV"]),
                  "adj_rt": d.adj_rt.eq("yes")}).astype(float)
X["entry"] = d.entry_months.fillna(0).clip(lower=0).to_numpy()
X["T"] = d.t.to_numpy(); X["E"] = d.loco.to_numpy()
X = X[X["T"] > X["entry"]]
out = []
for lab, cols in (("unadjusted", ["involved", "lt1mm", "mm1to4"]),
                  ("adjusted", ["involved", "lt1mm", "mm1to4", "oral_cavity", "larynx", "hypopharynx", "stage_III_IV", "adj_rt"])):
    cph = CoxPHFitter().fit(X[cols + ["T", "E", "entry"]], "T", "E", entry_col="entry")
    s = cph.summary
    for k in cols:
        out.append(dict(model=lab, term=k, HR=round(s.loc[k, "exp(coef)"], 2), ci_low=round(s.loc[k, "exp(coef) lower 95%"], 2),
                        ci_high=round(s.loc[k, "exp(coef) upper 95%"], 2), p=round(s.loc[k, "p"], 3)))
    out.append(dict(model=lab, term="n / events", HR=len(X), ci_low=int(X.E.sum()), ci_high=np.nan, p=np.nan))
cox = pd.DataFrame(out)
cox.to_csv(ROOT / "tables/26_margin_distance_cox.csv", index=False)
print(cox.to_string(index=False))

FD = ROOT / "data/derived/figdata"; FD.mkdir(parents=True, exist_ok=True)
np.savez(FD / "26_margin_curves.npz", grid=grid, **{f"{g}|{k}": np.asarray(v, dtype=float) for g in ORDER
         for k, v in zip(["cif", "lo", "hi", "n", "events"], curves[g])})

COL = {"involved": "#e0457b", "<1 mm": "#f47230", "1-4 mm": "#5c5c5c", ">=5 mm": "#257de0"}
fig, ax = plt.subplots(figsize=(6.4, 4.2))
ends = sorted(ORDER, key=lambda g: curves[g][0][-1])
ypos, last = {}, -1.0
for g in ends:                      # spread end labels so they do not overlap
    ypos[g] = max(curves[g][0][-1], last + 0.008); last = ypos[g]
for g in ORDER:
    cif, lo, hi, n, ev = curves[g]
    ax.step(grid, cif, where="post", color=COL[g], lw=2)
    ax.text(121, ypos[g], f"{g} (n={n}, {ev})", fontsize=8, va="center", color="#191919")
ax.set_xlim(0, 120); ax.set_xticks(range(0, 121, 24))
ax.set_xlabel("Months after diagnosis", fontsize=9, color="#666666")
ax.set_ylabel("Cumulative incidence, locoregional", fontsize=9, color="#666666")
ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
ax.grid(axis="y", color="#e6e6e6", lw=0.8); ax.set_axisbelow(True)
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.tick_params(colors="#666666", labelsize=8)
ax.set_title("HANCOCK: locoregional recurrence by closest margin", loc="left", fontsize=10)
fig.text(0.01, -0.04, "Aalen-Johansen; distant recurrence and death competing. Label: group (n, locoregional events). "
         "Confidence bands in tables/26_margin_distance_cif.csv.", fontsize=7.5, color="#666666", wrap=True)
fig.tight_layout(); fig.savefig(ROOT / "figures/26_margin_distance.png", dpi=200, bbox_inches="tight")
