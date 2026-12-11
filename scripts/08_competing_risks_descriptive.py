"""08 - Descriptive competing-risks analysis of first recurrence after
resection, by cancer: locoregional vs distant vs (NSCLC) intrathoracic vs
death without recurrence.

Estimator: Aalen-Johansen cumulative incidence with left truncation
(delayed entry) -- implemented here and checked against lifelines
(all-cause Kaplan-Meier with entry) and the identity sum(CIF) + S = 1.
CIs: nonparametric bootstrap (patients), 300 replicates.

Also:
  * NLP recurrence check (MSK-CHORD): share of recurrences followed by new
    cancer treatment (systemic therapy, radiotherapy or a surgical
    procedure) within 0-180 days, vs the same window at a random time in
    patients without recurrence (background rate).
  * Timing of locoregional recurrence (share within 12 months of surgery),
    relevant to the residual-disease component of the model.

Inputs : data/derived/chord_cohort.csv, data/derived/tcga_cohorts.csv
Sensitivity: TCGA cohorts including recurrences without an event date
(time = form date; tables/08_cif_sensitivity_undated.csv).
Outputs: tables/08_cif.csv, tables/08_cif_by_stage.csv, tables/08_nlp_check.csv,
         tables/08_timing.csv, tables/08_estimator_check.csv,
         figures/08_cif_by_cancer.png
"""
import pathlib
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter

ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "msk_chord_2024"
rng = np.random.default_rng(2026)
YRS = (1, 3, 5)
CAUSES = ["locoregional", "intrathoracic", "distant", "site unknown", "death"]

chord = pd.read_csv(ROOT / "data/derived/chord_cohort.csv", index_col=0)
tcga = pd.read_csv(ROOT / "data/derived/tcga_cohorts.csv", index_col=0)
chord["cancer"] = chord.cancer.replace({"NSCLC": "NSCLC (MSK-CHORD)"})
cols = ["cancer", "cohort", "stage", "entry_months", "time_months", "event", "rec_site"]
d = pd.concat([chord[cols], tcga[cols]])
d["cause"] = np.where(d.event.eq("recurrence"), d.rec_site,
                      np.where(d.event.eq("death"), "death", "censored"))
prim = d[d.cohort.eq("inception")]


def aalen_johansen(entry, time, cause, causes, grid):
    """Left-truncated Aalen-Johansen CIFs evaluated on grid. Returns dict
    cause -> array, plus 'S' (overall event-free survival)."""
    entry = np.asarray(entry, float); time = np.asarray(time, float); cause = np.asarray(cause)
    ev_times = np.unique(time[cause != "censored"])
    S = 1.0
    cif = {c: 0.0 for c in causes}
    out = {c: np.zeros(len(grid)) for c in causes}; out["S"] = np.ones(len(grid))
    gi = 0
    for t in ev_times:
        while gi < len(grid) and grid[gi] < t:
            for c in causes: out[c][gi] = cif[c]
            out["S"][gi] = S; gi += 1
        at_risk = np.sum((entry < t) & (time >= t))
        if at_risk == 0:
            continue
        dk = {c: np.sum((time == t) & (cause == c)) for c in causes}
        dtot = sum(dk.values())
        for c in causes:
            cif[c] += S * dk[c] / at_risk
        S *= 1 - dtot / at_risk
    while gi < len(grid):
        for c in causes: out[c][gi] = cif[c]
        out["S"][gi] = S; gi += 1
    return out


# ---- estimator checks
chk = []
for cn, g in prim.groupby("cancer"):
    grid = np.array([12.0 * y for y in YRS])
    aj = aalen_johansen(g.entry_months, g.time_months, g.cause, CAUSES, grid)
    km = KaplanMeierFitter().fit(g.time_months, g.cause.ne("censored"), entry=g.entry_months)
    s_ll = km.survival_function_at_times(grid).to_numpy()
    tot = sum(aj[c] for c in CAUSES) + aj["S"]
    chk.append(dict(cancer=cn, max_abs_diff_S_vs_lifelines=np.abs(aj["S"] - s_ll).max(),
                    max_abs_dev_sum_identity=np.abs(tot - 1).max()))
chk = pd.DataFrame(chk)
chk.to_csv(ROOT / "tables/08_estimator_check.csv", index=False)
print(chk.to_string(index=False))
assert (chk.max_abs_diff_S_vs_lifelines < 1e-9).all() and (chk.max_abs_dev_sum_identity < 1e-9).all()


def cif_table(data, by, B=300):
    rows = []
    grid = np.array([12.0 * y for y in YRS])
    for key, g in data.groupby(by):
        key = key if isinstance(key, tuple) else (key,)
        est = aalen_johansen(g.entry_months, g.time_months, g.cause, CAUSES, grid)
        boots = {c: [] for c in CAUSES}
        idx = np.arange(len(g))
        for _ in range(B):
            s = g.iloc[rng.choice(idx, len(g))]
            b = aalen_johansen(s.entry_months, s.time_months, s.cause, CAUSES, grid)
            for c in CAUSES: boots[c].append(b[c])
        for c in CAUSES:
            if (g.cause == c).sum() == 0:
                continue
            arr = np.array(boots[c])
            for j, y in enumerate(YRS):
                rows.append(dict(zip(by, key), cause=c, years=y, n=len(g),
                                 events=int((g.cause == c).sum()),
                                 cif=est[c][j], lo=np.quantile(arr[:, j], .025),
                                 hi=np.quantile(arr[:, j], .975)))
    return pd.DataFrame(rows)

cif = cif_table(prim, ["cancer"])
cif.to_csv(ROOT / "tables/08_cif.csv", index=False)
cst = cif_table(prim, ["cancer", "stage"], B=200)
cst.to_csv(ROOT / "tables/08_cif_by_stage.csv", index=False)
sens = cif_table(d[d.cancer.isin(tcga.cancer.unique()) & d.cohort.isin(["inception", "undated_recurrence"])],
                 ["cancer"], B=200)
sens.to_csv(ROOT / "tables/08_cif_sensitivity_undated.csv", index=False)
show = cif[cif.years.isin([3, 5])].copy()
show["CIF % (95% CI)"] = [f"{100*a:.1f} ({100*b:.1f}-{100*c:.1f})" for a, b, c in zip(show.cif, show.lo, show.hi)]
pd.set_option("display.width", 220)
print(show.pivot_table(index=["cancer", "cause"], columns="years", values="CIF % (95% CI)", aggfunc="first").to_string())

# ---- NLP recurrence check (MSK-CHORD inception cohort)
rd = lambda f: pd.read_csv(RAW / f, sep="\t", comment="#", low_memory=False)
tx = rd("data_timeline_treatment.txt"); rt = rd("data_timeline_radiation.txt"); su = rd("data_timeline_surgery.txt")
tx = tx[tx.SUBTYPE.isin(["Chemo", "Targeted", "Immuno", "Biologic", "Investigational"])]
su = su[su.SUBTYPE.eq("PROCEDURE")]
trt = pd.concat([tx[["PATIENT_ID", "START_DATE"]].assign(kind="systemic"),
                 rt[["PATIENT_ID", "START_DATE"]].assign(kind="radiotherapy"),
                 su[["PATIENT_ID", "START_DATE"]].assign(kind="surgery")])
trt_by = {k: v for k, v in trt.groupby("PATIENT_ID")}
c = chord[chord.cohort.eq("inception")].copy()   # (cancer label NSCLC -> NSCLC (MSK-CHORD))
c["anchor"] = c.surg_day + c.time_months * 30.4375            # recurrence day (day 0 = sequencing)
cen = c[c.event.eq("censored")]
# background: random time between entry and end of follow-up in non-recurrent patients
c.loc[cen.index, "anchor"] = cen.surg_day + 30.4375 * (cen.entry_months +
                              rng.random(len(cen)) * (cen.time_months - cen.entry_months).clip(lower=0))
def treated(pid, day):
    g = trt_by.get(pid)
    return g is not None and bool(((g.START_DATE >= day) & (g.START_DATE <= day + 180)).any())
c["treated_0_180d"] = [treated(p, a) for p, a in zip(c.index, c.anchor)]
c["group"] = np.where(c.event.eq("recurrence"), "recurrence: " + c.rec_site,
                      np.where(c.event.eq("censored"), "no recurrence (random time)", "death"))
nlp = (c[c.group.ne("death")].groupby(["cancer", "group"]).treated_0_180d
       .agg(n="size", treated_pct=lambda x: round(100 * x.mean(), 1)).reset_index())
nlp.to_csv(ROOT / "tables/08_nlp_check.csv", index=False)
print(nlp.to_string(index=False))

# ---- timing of locoregional recurrence
rec = prim[prim.event.eq("recurrence")]
tim = (rec.groupby(["cancer", "rec_site"]).time_months
       .agg(n="size", median_months="median",
            pct_within_12mo=lambda x: round(100 * (x <= 12).mean(), 1),
            pct_within_24mo=lambda x: round(100 * (x <= 24).mean(), 1)).round(1).reset_index())
tim.to_csv(ROOT / "tables/08_timing.csv", index=False)
print(tim.to_string(index=False))

# ---- figure: CIF curves by cancer (small multiples, shared y)
COL = {"locoregional": "#257de0", "distant": "#f47230", "intrathoracic": "#00b894", "death": "#8a8a8a"}
LAB = {"locoregional": "Locoregional", "distant": "Distant", "intrathoracic": "Intrathoracic only",
       "death": "Death, no recurrence"}
order = ["Head & neck", "Thyroid", "NSCLC (TCGA)", "NSCLC (MSK-CHORD)", "Colorectal", "Breast"]
grid = np.linspace(0, 72, 289)
fig, axes = plt.subplots(2, 3, figsize=(13, 7.4), sharey=True)
axes = axes.ravel()
for ax, cn in zip(axes, order):
    g = prim[prim.cancer.eq(cn)]
    aj = aalen_johansen(g.entry_months, g.time_months, g.cause, CAUSES, grid)
    ends = []
    for cz in ("locoregional", "intrathoracic", "distant", "death"):
        if (g.cause == cz).sum() == 0:
            continue
        ax.step(grid, aj[cz], where="post", color=COL[cz], lw=2,
                ls="--" if cz == "death" else "-")
        ends.append([aj[cz][-1], LAB[cz].split(",")[0]])
    ends.sort()
    for k in range(1, len(ends)):            # keep end labels >= 2.2 points apart
        ends[k][0] = max(ends[k][0], ends[k - 1][0] + 0.022)
    for y, lab in ends:
        ax.text(73, y, lab, color="#191919", fontsize=7.5, va="center")
    ax.set_title(f"{cn} (n={len(g):,})", fontsize=10, loc="left", color="#191919")
    ax.set_xlim(0, 72); ax.set_xticks([0, 12, 24, 36, 48, 60, 72])
    ax.set_xlabel("Months after surgery (TCGA: after diagnosis)", fontsize=8.5, color="#666666")
    ax.grid(axis="y", color="#e6e6e6", lw=0.8); ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(colors="#666666", labelsize=8)
for k in (0, 3):
    axes[k].set_ylabel("Cumulative incidence", fontsize=9, color="#666666")
    axes[k].yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
    axes[k].tick_params(labelleft=True)
handles = [plt.Line2D([], [], color=COL[k], lw=2, ls="--" if k == "death" else "-") for k in COL]
fig.legend(handles, [LAB[k] for k in COL], loc="upper center", ncol=4, frameon=False, fontsize=9,
           bbox_to_anchor=(0.5, 1.03))
fig.text(0.01, -0.02, "First event after resection (90-day landmark). TCGA panels: recurrence type recorded by GDC. "
         "MSK-CHORD panels: inception cohort; locoregional = progression without distant organ sites on radiology NLP; "
         "left-truncated Aalen-Johansen.", fontsize=7.5, color="#666666")
fig.tight_layout(rect=(0, 0, 0.98, 0.95))
fig.savefig(ROOT / "figures/08_cif_by_cancer.png", dpi=200, bbox_inches="tight")
