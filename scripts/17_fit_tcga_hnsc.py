"""17 - EXPLORATORY fit of the Phase 3 model to TCGA head & neck, plus
identifiability of derived (clinically meaningful) quantities.

Grid: the full 256-point grid (doubling 8-90 days; log10 u3 -7 to -3.5;
radius 0-20 cells) when the round-2 extension is present, else the
120-point base grid.

Status: the synthetic test (script 15) covered the truth in 5 of 6
replicates at nominal 95% and showed a ridge between tumour growth rate and
residual size, with the excision radius unidentified. Likelihood-ratio sets
here are therefore NOT calibrated; results are exploratory.

Derived quantities (latent, i.e. without competing events), evaluated at
every grid point in the 95% LR set:
  risk60_neg / risk60_pos      locoregional recurrence by 60 months
  resid_share_neg / _pos       share of those recurrences that come from
                               residual disease (vs the field) by 60 months
  field_risk60                 field-derived recurrence by 60 months
                               (same for both margin groups)
They are first checked on the synthetic fits (script 15): is the truth's
value inside the range spanned by the 95% set?

Posterior predictive check: observed locoregional cumulative incidence by
margin (Aalen-Johansen, distant recurrence and death competing; 95%
bootstrap band) vs the model (best fit and the envelope of the 95% set),
using the cohort's own competing-event survival (obs.py logic).

Outputs: tables/17_hnsc_profile_grid.csv, tables/17_hnsc_fit_summary.csv,
tables/17_derived_identifiability_synthetic.csv, figures/17_hnsc_ppc.png
"""
import sys, pathlib, importlib.util, json
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fieldrec.fit import (GridInterpolator, load_grid_curves, profile_grid_emulated, prepare,
                          residual_cdf, ResidualCRN, TGRID)
from fieldrec.obs import km_left_truncated, step_eval

spec = importlib.util.spec_from_file_location("g13", ROOT / "scripts" / "13_pilot_field_grid.py")
g13 = importlib.util.module_from_spec(spec); spec.loader.exec_module(g13)
HP = ROOT / "data" / "derived" / "field_grid_hp"
# Full grid (round 1 + round-2 extension, 256 points) when available.
WHICH = "full" if all((HP / f"{g13.key(*q)}.npz").exists() for q in g13.grid("full")) else "base"
PTS, CUR = load_grid_curves(HP, g13.grid(WHICH), g13.key, tq=np.arange(0, 121, 1.0))
EM = GridInterpolator(PTS, CUR, n_fields=1000)
CRN = ResidualCRN(40000, 17)
L, T60 = 3.0, 60.0
i60 = np.searchsorted(TGRID, T60)


def derived(row):
    """Latent quantities at one grid point with its profiled residual params."""
    SF = EM.predict(row["dt"], row["lu3"], row["R"])
    g = np.log(2) / (row["dt"] / 30.4375)
    FR = residual_cdf(g, row["log10_nres_mean"], row["log10_nres_sd"], CRN)
    out = dict(field_risk60=1 - SF[i60] / np.interp(L, TGRID, SF))
    for m, pi in (("neg", row["pi_neg"]), ("pos", row["pi_pos"])):
        SR = 1 - pi * FR
        S = SF * SR
        # conditional on event-free at the landmark
        k0 = np.searchsorted(TGRID, L)
        S_c, SF_c, SR_c = S[k0:] / S[k0], SF[k0:] / SF[k0], SR[k0:] / SR[k0]
        dR = -np.diff(SR_c); dF = -np.diff(SF_c)
        resid_first = np.cumsum(SF_c[:-1] * dR)            # residual detected while field not yet
        field_first = np.cumsum(SR_c[:-1] * dF)
        j = i60 - k0 - 1
        tot = resid_first[j] + field_first[j]
        out[f"risk60_{m}"] = 1 - S_c[i60 - k0]
        out[f"resid_share_{m}"] = resid_first[j] / tot if tot > 0 else np.nan
    return out


def set_summary(prof, thr=7.81):
    s = prof[prof["dev"] <= thr]
    d = pd.DataFrame([derived(r) for _, r in s.iterrows()])
    best = derived(prof.iloc[0])
    return best, d.min(), d.max(), s


# ---- 1. derived-quantity identifiability on the synthetic fits
syn_rows = []
for pfx, truth in (("15hp", dict(dt=40, lu3=-5.0, R=10.0, pi_neg=0.08, pi_pos=0.30,
                                 log10_nres_mean=4.0, log10_nres_sd=1.0)),
                   ("15hpB", dict(dt=25, lu3=-5.5, R=5.0, pi_neg=0.15, pi_pos=0.45,
                                  log10_nres_mean=5.0, log10_nres_sd=0.7))):
    tv = derived(truth)
    for rep in range(3):
        f = ROOT / f"tables/{pfx}_synthetic_grid_rep{rep}.csv"
        if not f.exists():
            continue
        best, lo, hi, _ = set_summary(pd.read_csv(f))
        for q in tv:
            syn_rows.append(dict(truth=pfx, rep=rep, quantity=q, true=round(tv[q], 3),
                                 best=round(best[q], 3), set_low=round(lo[q], 3), set_high=round(hi[q], 3),
                                 covered=bool(lo[q] - 1e-9 <= tv[q] <= hi[q] + 1e-9)))
syn = pd.DataFrame(syn_rows)
syn.to_csv(ROOT / "tables/17_derived_identifiability_synthetic.csv", index=False)
pd.set_option("display.width", 220)
print(syn.groupby("quantity").agg(covered=("covered", "sum"), of=("covered", "size"),
                                  mean_set_width=("set_high", lambda x: np.nan)).drop(columns="mean_set_width"))
syn["width"] = syn.set_high - syn.set_low
print(syn.groupby("quantity")[["width"]].median().round(3))

# ---- 2. real fit
tc = pd.read_csv(ROOT / "data/derived/tcga_cohorts.csv", index_col=0)
h = tc[(tc.project == "HNSC") & (tc.cohort == "inception")]
data = prepare(h, L=L)
prof = profile_grid_emulated(data, EM, g13.grid(WHICH), seed=17)
prof.to_csv(ROOT / "tables/17_hnsc_profile_grid.csv", index=False)
best, lo, hi, s95 = set_summary(prof)
b = prof.iloc[0]
summ = dict(grid=WHICH, grid_points=len(prof), n=len(data["time"]), loco_events=int(data["loco"].sum()),
            margin_pos=int(data["margin_pos"].sum()),
            best_dt=b["dt"], best_lu3=b["lu3"], best_R=b["R"],
            set_points=len(s95), dt_in_set=sorted(s95["dt"].unique().tolist()),
            lu3_in_set=sorted(s95["lu3"].unique().tolist()), R_in_set=sorted(s95["R"].unique().tolist()),
            pi_neg_best=round(b["pi_neg"], 3), pi_pos_best=round(b["pi_pos"], 3),
            pi_neg_set=[round(s95.pi_neg.min(), 3), round(s95.pi_neg.max(), 3)],
            pi_pos_set=[round(s95.pi_pos.min(), 3), round(s95.pi_pos.max(), 3)],
            log10_nres_best=round(b["log10_nres_mean"], 2), log10_nres_sd_best=round(b["log10_nres_sd"], 2),
            **{f"{k}_best": round(v, 3) for k, v in best.items()},
            **{f"{k}_set": [round(lo[k], 3), round(hi[k], 3)] for k in best})
pd.Series(summ).to_csv(ROOT / "tables/17_hnsc_fit_summary.csv", header=["value"])
print(json.dumps(summ, indent=1, default=str))

# ---- 3. posterior predictive check
t_all = data["time"]; loco = data["loco"]; mpos = data["margin_pos"]
grid = np.arange(L, 120.01, 0.5)

def aj_loco(t, ev_loco, ev_any):
    ts = np.unique(t[ev_any]); S = 1.0; cif = 0.0; out = []
    k = 0
    for g_ in grid:
        while k < len(ts) and ts[k] <= g_:
            n = np.sum(t >= ts[k]); d_l = np.sum((t == ts[k]) & ev_loco); d = np.sum((t == ts[k]) & ev_any)
            cif += S * d_l / n; S *= 1 - d / n; k += 1
        out.append(cif)
    return np.array(out)

d0 = h[h.margin.isin(["negative", "positive"]) & (h.time_months > L)]
comp = (d0.event.eq("death") | (d0.event.eq("recurrence") & ~d0.rec_site.eq("locoregional"))).to_numpy()
t_raw = np.minimum(d0.time_months.to_numpy(), 120.0)
comp = comp & (d0.time_months.to_numpy() <= 120.0)
rng = np.random.default_rng(1717)

def model_cif(row, m_pos, tC, cC):
    SF = EM.predict(row["dt"], row["lu3"], row["R"])
    g = np.log(2) / (row["dt"] / 30.4375)
    FR = residual_cdf(g, row["log10_nres_mean"], row["log10_nres_sd"], CRN)
    S = SF * (1 - (row["pi_pos"] if m_pos else row["pi_neg"]) * FR)
    S = np.interp(grid, TGRID, S) / np.interp(L, TGRID, S)
    ts, Sc = km_left_truncated(np.full(len(tC), L), tC, cC)
    sc = step_eval(ts, Sc, grid, left=True)
    return np.r_[0, np.cumsum(sc[1:] * -np.diff(S))]

fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for ax, mp, lab in ((axes[0], False, "Margin negative"), (axes[1], True, "Margin positive")):
    sel = mpos == mp
    obs = aj_loco(t_all[sel], loco[sel], loco[sel] | comp[sel])
    boots = []
    idx = np.where(sel)[0]
    for _ in range(300):
        bi = rng.choice(idx, len(idx))
        boots.append(aj_loco(t_all[bi], loco[bi], loco[bi] | comp[bi]))
    boots = np.array(boots)
    ax.fill_between(grid, np.quantile(boots, .025, 0), np.quantile(boots, .975, 0), step="post",
                    color="#191919", alpha=0.10, lw=0)
    ax.step(grid, obs, where="post", color="#191919", lw=1.8)
    env = np.array([model_cif(r, mp, t_all[sel], comp[sel]) for _, r in s95.iterrows()])
    ax.fill_between(grid, env.min(0), env.max(0), color="#257de0", alpha=0.25, lw=0)
    mb = model_cif(prof.iloc[0], mp, t_all[sel], comp[sel])
    ax.plot(grid, mb, color="#257de0", lw=2)
    ax.text(121, obs[-1], "Observed", fontsize=8, va="center", color="#191919")
    ax.text(121, mb[-1] + (0.02 if mb[-1] > obs[-1] else -0.02), "Model", fontsize=8, va="center", color="#191919")
    ax.set_title(f"{lab} (n={sel.sum()}, {loco[sel].sum()} events)", loc="left", fontsize=10)
    ax.set_xlim(0, 120); ax.set_xticks(range(0, 121, 24))
    ax.set_xlabel("Months after diagnosis", fontsize=9, color="#666666")
    ax.grid(axis="y", color="#e6e6e6", lw=0.8); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.tick_params(colors="#666666", labelsize=8)
axes[0].set_ylabel("Cumulative incidence, locoregional", fontsize=9, color="#666666")
axes[0].yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
fig.text(0.01, -0.04, "TCGA head & neck, resected stage I-IVB, 3-month landmark. Black: Aalen-Johansen with distant "
         "recurrence and death competing (grey: 95% bootstrap). Blue line: best fit; blue band: envelope of the "
         "uncalibrated 95% likelihood-ratio set. EXPLORATORY.", fontsize=7.5, color="#666666")
fig.tight_layout()
fig.savefig(ROOT / "figures/17_hnsc_ppc.png", dpi=200, bbox_inches="tight")
