"""24 - EXTERNAL validation of the TCGA-fitted head & neck model on HANCOCK.

No refitting: the TCGA model A (residual risk by margin; best fit + its 200
parametric-bootstrap refits from round 3) predicts the cumulative incidence
of locoregional recurrence in HANCOCK patients, using HANCOCK's own
competing-event distribution, by margin group. Compared with the observed
Aalen-Johansen curves (95% bootstrap bands).

Prediction band = 2.5-97.5% of predictions over the 200 TCGA bootstrap
refits (TCGA parameter uncertainty). Calibration summary at 1, 2, 3, 5 years:
observed minus predicted, and whether the observed value lies in the band.

Model B (margin + adjuvant RT + stage): point estimate only (not calibrated).

Model C (B + oral cavity): point estimate and 2.5-97.5% band over its 200
parametric-bootstrap refits (cluster round 4), primary site definition;
by margin, adjuvant RT and subsite. Caveat: the oral-cavity term was added
after HANCOCK was first examined, so model C is not a fully independent
validation.

Also a sensitivity analysis with nodal-only "metastases" counted as
locoregional (rec_site_sens).
Outputs: tables/24_hancock_validation.csv, figures/24_hancock_validation.png
"""
import sys, pathlib, importlib.util, json, glob
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fieldrec.fit import GridInterpolator, load_grid_curves, ResidualCRN, model_loco_cif, aj_loco_cif

spec = importlib.util.spec_from_file_location("g13", ROOT / "scripts" / "13_pilot_field_grid.py")
g13 = importlib.util.module_from_spec(spec); spec.loader.exec_module(g13)
HP = ROOT / "data" / "derived" / "field_grid_hp"
PTS, CUR = load_grid_curves(HP, g13.grid("full"), g13.key, tq=np.arange(0, 121, 1.0))
EM = GridInterpolator(PTS, CUR, n_fields=1000)
CRN = ResidualCRN(40000, 24)
L = 3.0
grid = np.arange(L, 120.01, 0.5)
YRS = [12, 24, 36, 60]
rng = np.random.default_rng(2424)
expit = lambda z: 1 / (1 + np.exp(-z))

hk = pd.read_csv(ROOT / "data/derived/hancock_cohort.csv", index_col=0)
hk = hk[hk.margin.isin(["negative", "positive"])].copy()
A = pd.read_csv(ROOT / "tables/17_hnsc_profile_grid.csv").iloc[0]
boots = [json.loads(pathlib.Path(f).read_text()) for f in sorted(glob.glob(str(ROOT / "tables/calibration/rep_*.json")))]
Bfile = ROOT / "tables/21_hnsc_B_profile.csv"
Bfit = pd.read_csv(Bfile).iloc[0] if Bfile.exists() else None
Cfile = ROOT / "tables/21_hnsc_C_profile.csv"
Cfit = pd.read_csv(Cfile).iloc[0] if Cfile.exists() else None
CCOLS = ["margin_pos", "adj_rt_yes", "adj_rt_unknown", "advanced_stage", "oral_cavity"]
bootsC = [json.loads(pathlib.Path(f).read_text()) for f in sorted(glob.glob(str(ROOT / "tables/calibration_hnsc_C/rep_*.json")))]


def pred_covariate(fit, cols, sub, t, comp):
    """Patient-weighted model prediction for a covariate model (point estimate)."""
    return pred_cov_params(fit["dt"], fit["lu3"], fit["R"], {k: fit[f"beta_{k}"] for k in ["intercept"] + cols},
                           fit.log10_nres_mean, fit.log10_nres_sd, cols, sub, t, comp)


def pred_cov_params(dt, lu3, R, beta, mu, sd, cols, sub, t, comp):
    """Same, from explicit parameters (used for the bootstrap band)."""
    feats = {"margin_pos": sub.margin.eq("positive"), "adj_rt_yes": sub.adj_rt.eq("yes"),
             "adj_rt_unknown": pd.Series(False, index=sub.index),
             "advanced_stage": sub.stage.isin(["III", "IV"]),
             "oral_cavity": sub.subsite.astype(str).str.lower().str.replace("_", " ").eq("oral cavity")}
    X = np.column_stack([np.ones(len(sub))] + [feats[c].to_numpy() for c in cols]).astype(float)
    beta = np.array([beta[k] for k in ["intercept"] + cols])
    pis = expit(X @ beta)
    u, inv = np.unique(np.round(pis, 6), return_inverse=True)
    out = np.zeros(len(grid))
    for k, pi in enumerate(u):
        out += np.mean(inv.ravel() == k) * model_loco_cif(dt, lu3, R, pi, mu, sd, EM, CRN, t, comp, grid, L)
    return out


def observed(sub, site_col):
    t = np.minimum(sub.time_months.to_numpy(), 120.0)
    loco = (sub.event.eq("recurrence") & sub[site_col].eq("locoregional")).to_numpy() & (sub.time_months <= 120).to_numpy()
    comp = (sub.event.eq("death") | (sub.event.eq("recurrence") & ~sub[site_col].eq("locoregional"))).to_numpy() & (sub.time_months <= 120).to_numpy()
    return t, loco, comp


rows, curves = [], {}
for site_col, lab_s in (("rec_site", "primary"), ("rec_site_sens", "nodal-only metastasis as locoregional")):
    groups = [("all", hk), ("margin negative", hk[hk.margin.eq("negative")]), ("margin positive", hk[hk.margin.eq("positive")]),
              ("adjuvant RT no", hk[hk.adj_rt.eq("no")]), ("adjuvant RT yes", hk[hk.adj_rt.eq("yes")]),
              ("oral cavity", hk[hk.subsite.eq("Oral_Cavity")]), ("larynx", hk[hk.subsite.eq("Larynx")]),
              ("oropharynx", hk[hk.subsite.eq("Oropharynx")]), ("hypopharynx", hk[hk.subsite.eq("Hypopharynx")])]
    for gname, sub in groups:
        t, loco, comp = observed(sub, site_col)
        obs = aj_loco_cif(t, loco, comp, grid)
        bo = []
        idx = np.arange(len(sub))
        for _ in range(300):
            b = rng.choice(idx, len(idx)); bo.append(aj_loco_cif(t[b], loco[b], comp[b], grid))
        bo = np.array(bo)
        # model A: patient-weighted mixture of margin-specific predictions
        mpos = sub.margin.eq("positive").to_numpy()
        def predA(dt, lu3, R, pn, pp, mu, sd):
            out = np.zeros(len(grid))
            for m, pi in ((False, pn), (True, pp)):
                w = np.mean(mpos == m)
                if w > 0:
                    out += w * model_loco_cif(dt, lu3, R, pi, mu, sd, EM, CRN, t, comp, grid, L)
            return out
        pa = predA(A["dt"], A["lu3"], A["R"], A.pi_neg, A.pi_pos, A.log10_nres_mean, A.log10_nres_sd)
        band = np.array([predA(*r["best_point"], r["best"]["pi_neg"], r["best"]["pi_pos"],
                               r["best"]["log10_nres_mean"], r["best"]["log10_nres_sd"]) for r in boots])
        lo, hi = np.quantile(band, [0.025, 0.975], axis=0)
        pb = None
        if Bfit is not None:
            X = np.column_stack([np.ones(len(sub)), mpos, sub.adj_rt.eq("yes"), np.zeros(len(sub)),
                                 sub.stage.isin(["III", "IV"])]).astype(float)
            beta = np.array([Bfit[f"beta_{k}"] for k in ["intercept", "margin_pos", "adj_rt_yes", "adj_rt_unknown", "advanced_stage"]])
            pis = expit(X @ beta)
            u, inv = np.unique(np.round(pis, 6), return_inverse=True)
            pb = np.zeros(len(grid))
            for k, pi in enumerate(u):
                pb += np.mean(inv == k) * model_loco_cif(Bfit["dt"], Bfit["lu3"], Bfit["R"], pi, Bfit.log10_nres_mean,
                                                         Bfit.log10_nres_sd, EM, CRN, t, comp, grid, L)
        pc = pred_covariate(Cfit, CCOLS, sub, t, comp) if Cfit is not None else None
        clo = chi = np.full(len(grid), np.nan)
        if pc is not None and bootsC and lab_s == "primary":
            bc = np.array([pred_cov_params(*r["best_point"], r["beta_best"], *r["nres_best"], CCOLS, sub, t, comp) for r in bootsC])
            clo, chi = np.quantile(bc, [0.025, 0.975], axis=0)
        curves[(lab_s, gname)] = (obs, np.quantile(bo, .025, 0), np.quantile(bo, .975, 0), pa, lo, hi, pb, len(sub), int(loco.sum()), pc, clo, chi)
        for y in YRS:
            j = np.searchsorted(grid, y)
            rows.append(dict(definition=lab_s, group=gname, n=len(sub), loco_events=int(loco.sum()), month=y,
                             observed=round(obs[j], 3), obs_lo=round(np.quantile(bo[:, j], .025), 3),
                             obs_hi=round(np.quantile(bo[:, j], .975), 3),
                             predicted_A=round(pa[j], 3), pred_A_lo=round(lo[j], 3), pred_A_hi=round(hi[j], 3),
                             obs_in_pred_band=bool(lo[j] <= obs[j] <= hi[j]),
                             pred_band_overlaps_obs_ci=bool(hi[j] >= np.quantile(bo[:, j], .025) and lo[j] <= np.quantile(bo[:, j], .975)),
                             predicted_B=(round(pb[j], 3) if pb is not None else np.nan),
                             predicted_C=(round(pc[j], 3) if pc is not None else np.nan),
                             pred_C_lo=round(clo[j], 3), pred_C_hi=round(chi[j], 3),
                             obs_in_C_band=bool(clo[j] <= obs[j] <= chi[j]) if np.isfinite(clo[j]) else np.nan))
tab = pd.DataFrame(rows)
tab.to_csv(ROOT / "tables/24_hancock_validation.csv", index=False)
pd.set_option("display.width", 250)
print(tab[tab.definition.eq("primary")][["group", "n", "loco_events", "month", "observed", "obs_lo", "obs_hi",
      "predicted_A", "predicted_C", "pred_C_lo", "pred_C_hi"]].to_string(index=False))
s = tab[tab.definition.ne("primary") & tab.group.eq("all")]
print("\nsensitivity (nodal-only as locoregional), all patients:\n", s[["month", "observed", "predicted_A", "pred_A_lo", "pred_A_hi"]].to_string(index=False))

# curve data for the manuscript figures (script 27)
FD = ROOT / "data/derived/figdata"; FD.mkdir(parents=True, exist_ok=True)
names = ["obs", "obs_lo", "obs_hi", "predA", "predA_lo", "predA_hi", "predB", "n", "events", "predC", "predC_lo", "predC_hi"]
np.savez(FD / "24_hancock_curves.npz", grid=grid, **{f"{d}|{g}|{k}": np.asarray(v if v is not None else np.nan, dtype=float)
         for (d, g), vals in curves.items() for k, v in zip(names, vals)})

fig, axes = plt.subplots(1, 3, figsize=(13, 4.0), sharey=True)
for ax, gname in zip(axes, ["all", "margin negative", "margin positive"]):
    obs, olo, ohi, pa, lo, hi, pb, n, ev, pc, clo, chi = curves[("primary", gname)]
    if pc is not None:
        ax.fill_between(grid, clo, chi, color="#f47230", alpha=0.15, lw=0)
        ax.plot(grid, pc, color="#f47230", lw=2, ls="--")
        ax.text(121, pc[-1], "TCGA model C", fontsize=8, va="center")
    ax.fill_between(grid, olo, ohi, step="post", color="#191919", alpha=0.10, lw=0)
    ax.step(grid, obs, where="post", color="#191919", lw=1.8)
    ax.fill_between(grid, lo, hi, color="#257de0", alpha=0.22, lw=0)
    ax.plot(grid, pa, color="#257de0", lw=2)
    ax.set_title(f"HANCOCK, {gname} (n={n}, {ev} events)", loc="left", fontsize=10)
    ax.set_xlim(0, 120); ax.set_xticks(range(0, 121, 24))
    ax.set_xlabel("Months after diagnosis", fontsize=9, color="#666666")
    ax.grid(axis="y", color="#e6e6e6", lw=0.8); ax.set_axisbelow(True)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.tick_params(colors="#666666", labelsize=8)
    ax.text(121, obs[-1], "Observed", fontsize=8, va="center")
    ax.text(121, pa[-1] + (0.025 if pa[-1] >= obs[-1] else -0.025), "TCGA model", fontsize=8, va="center")
axes[0].set_ylabel("Cumulative incidence, locoregional", fontsize=9, color="#666666")
axes[0].yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
fig.text(0.01, -0.05, "External validation, no refitting. Black: HANCOCK Aalen-Johansen (distant recurrence and death competing; "
         "grey: 95% bootstrap). Blue: prediction from the TCGA-fitted model (margin-only), band = 2.5-97.5% over 200 TCGA "
         "bootstrap refits. Orange dashed: TCGA model C (residual risk by margin, adjuvant RT, stage, oral cavity; band = 2.5-97.5% over 200 model-C bootstrap refits). "
         "HANCOCK's own competing-event distribution.", fontsize=7.5, color="#666666", wrap=True)
fig.tight_layout()
fig.savefig(ROOT / "figures/24_hancock_validation.png", dpi=200, bbox_inches="tight")
