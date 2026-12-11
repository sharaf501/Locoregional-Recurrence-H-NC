"""27 - Manuscript figures (PNG, 300 dpi, and vector PDF).

Main figures
  Figure 1  Model schematic (illustrative; not data).
  Figure 2  TCGA-HNSC: (A, B) observed vs model-predicted locoregional
            cumulative incidence by margin status; (C, D) latent cumulative risk
            from residual disease and from the field (model A; bands over the
            200 parametric-bootstrap refits).
  Figure 3  HANCOCK external evaluation (models A and C; model C band over its
            200 bootstrap refits).  Needs data/derived/figdata/24_hancock_curves.npz
            (script 24).
  Figure 4  HANCOCK: locoregional cumulative incidence by closest margin
            (script 26 curves).
Supplementary figures
  Figure S1 TCGA-HNSC model A profile deviance over doubling time and
            transformation rate (minimum over excision radius).
  Figure S2 NSCLC and thyroid: profile deviance across transformation rates
            (models A and B) - flat at slow rates, so only an upper bound.
  Figure S3 Model C bootstrap refits: distribution of the field grid point.

Palette: categorical slots 1-3 (#257de0, #f47230, #00b894; validated
all-pairs, light) and an ordinal blue ramp for margin distance (validated).
Observed data in near-black. Output: manuscript/figures/.
"""
import sys, pathlib, importlib.util, json, glob
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch, FancyArrowPatch, Rectangle
from matplotlib.ticker import PercentFormatter
from fieldrec.fit import (GridInterpolator, load_grid_curves, residual_cdf, ResidualCRN, TGRID,
                          model_loco_cif, aj_loco_cif, prepare)

OUT = ROOT / "manuscript" / "figures"; OUT.mkdir(parents=True, exist_ok=True)
FD = ROOT / "data" / "derived" / "figdata"
INK, INK2, GRID_C = "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
RAMP = ["#0e3d7e", "#1b64be", "#338ced", "#84b9f3"]          # involved -> >=5 mm (dark -> light)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": "#999999",
                     "axes.linewidth": 0.8, "pdf.fonttype": 42, "ps.fonttype": 42})
L = 3.0
MM = 1 / 25.4


def style(ax, ylab=True):
    ax.grid(axis="y", color=GRID_C, lw=0.6); ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.tick_params(colors=INK2, labelsize=7, length=2.5)
    ax.set_xlim(0, 120); ax.set_xticks(range(0, 121, 24))
    ax.set_xlabel("Months after diagnosis", fontsize=7.5, color=INK2)
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    if ylab:
        ax.set_ylabel("Cumulative incidence,\nlocoregional recurrence", fontsize=7.5, color=INK2)


def panel(ax, letter):
    ax.text(-0.14, 1.06, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", color=INK, va="bottom")


def end_labels(ax, items, x=121.5, gap=0.012):
    """items: list of (y_end, text). Spread so labels do not overlap."""
    items = sorted(items, key=lambda z: z[0]); last = -1
    for y, txt in items:
        y = max(y, last + gap); last = y
        ax.text(x, y, txt, fontsize=7, color=INK, va="center", clip_on=False)


def save(fig, name):
    fig.savefig(OUT / f"{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(OUT / f"{name}.pdf", bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


# ---------------------------------------------------------------- data
spec = importlib.util.spec_from_file_location("g13", ROOT / "scripts" / "13_pilot_field_grid.py")
g13 = importlib.util.module_from_spec(spec); spec.loader.exec_module(g13)
PTS, CUR = load_grid_curves(ROOT / "data/derived/field_grid_hp", g13.grid("full"), g13.key, tq=np.arange(0, 121, 1.0))
EM = GridInterpolator(PTS, CUR, n_fields=1000)
CRN = ResidualCRN(40000, 17)
tc = pd.read_csv(ROOT / "data/derived/tcga_cohorts.csv", index_col=0)
h = tc[(tc.project == "HNSC") & (tc.cohort == "inception")]
d0 = h[h.margin.isin(["negative", "positive"]) & (h.time_months > L)]
data = prepare(d0)
t_all, loco, mpos = data["time"], data["loco"], data["margin_pos"]
comp = ((d0.event.eq("death") | (d0.event.eq("recurrence") & ~d0.rec_site.eq("locoregional")))
        & (d0.time_months <= 120.0)).to_numpy()
FIT_A = dict(dt=15.0, lu3=-6.0, R=5.0, pi_neg=0.138, pi_pos=0.129, mu=5.38, sd=1.63)   # tables/17_hnsc_fit_summary.csv
fa = pd.read_csv(ROOT / "tables/17_hnsc_fit_summary.csv", index_col=0)["value"]
assert abs(float(fa.pi_neg_best) - FIT_A["pi_neg"]) < 1e-9 and float(fa.best_dt) == FIT_A["dt"]
FIT_A["mu"], FIT_A["sd"] = float(fa.log10_nres_best), float(fa.log10_nres_sd_best)
repsA = [json.loads(pathlib.Path(f).read_text()) for f in sorted(glob.glob(str(ROOT / "tables/calibration/rep_*.json")))]
grid = np.arange(L, 120.01, 0.5)
rng = np.random.default_rng(2727)


def latent_parts(dt, lu3, R, pi, mu, sd):
    SF = EM.predict(dt, lu3, R)
    g = np.log(2) / (dt / 30.4375)
    FR = residual_cdf(g, mu, sd, CRN)
    SF = np.interp(grid, TGRID, SF) / np.interp(L, TGRID, SF)
    FR = np.interp(grid, TGRID, FR)
    return 1 - SF, pi * FR, 1 - SF * (1 - pi * FR)      # field, residual, total (latent)


# ---------------------------------------------------------------- Figure 1
def figure1():
    fig = plt.figure(figsize=(180 * MM, 84 * MM))
    axA = fig.add_axes([0.0, 0.02, 0.43, 0.86]); axB = fig.add_axes([0.48, 0.02, 0.52, 0.86])
    # A: illustrative tissue
    r = np.random.default_rng(5)
    n = 40
    tissue = np.zeros((n, n))
    yy, xx = np.mgrid[0:n, 0:n]
    for cx, cy, rad, lev in ((18, 20, 11, 1), (19, 21, 7, 2), (31, 9, 5, 1), (8, 32, 4, 1), (30, 31, 5, 2)):
        blob = (xx - cx) ** 2 + (yy - cy) ** 2 < rad ** 2 * (0.75 + 0.5 * r.random((n, n)))
        tissue[blob] = np.maximum(tissue[blob], lev)
    cmap = matplotlib.colors.ListedColormap(["#f3f3f3", "#bfe9df", "#5fcfb4"])
    axA.imshow(tissue, cmap=cmap, vmin=0, vmax=2, interpolation="nearest", extent=(-0.5, n - 0.5, n - 0.5, -0.5))
    for k in range(n + 1):
        axA.plot([-0.5, n - 0.5], [k - 0.5, k - 0.5], color="white", lw=0.25)
        axA.plot([k - 0.5, k - 0.5], [-0.5, n - 0.5], color="white", lw=0.25)
    axA.add_patch(Circle((19, 21), 3.2, color=ORANGE, zorder=3))
    axA.add_patch(Circle((19, 21), 8.5, fill=False, ls=(0, (3, 2)), lw=1.2, color=INK, zorder=4))
    axA.add_patch(Circle((25.6, 24.2), 0.9, color=ORANGE, zorder=4))
    axA.add_patch(Circle((30, 31), 1.0, color=ORANGE, zorder=4))
    ap = dict(arrowstyle="-", color=INK2, lw=0.6)
    axA.annotate("Primary\ntumour", (16.2, 19.6), (-15, 12), fontsize=7, color=INK, annotation_clip=False, arrowprops=ap, va="center")
    axA.annotate("Excision\nradius R", (11.0, 24.6), (-15, 29), fontsize=7, color=INK, annotation_clip=False, arrowprops=ap, va="center")
    axA.annotate("Residual clone\n(probability \u03c0)", (26.5, 23.9), (41.5, 17), fontsize=7, color=INK, annotation_clip=False, arrowprops=ap, va="center")
    axA.annotate("Malignant clone\nin the field", (31.0, 31.0), (41.5, 33), fontsize=7, color=INK, annotation_clip=False, arrowprops=ap, va="center")
    axA.set_xlim(-16, n + 15); axA.set_ylim(n + 5, -3); axA.axis("off")
    for i, (lab, c) in enumerate((("Normal", "#f3f3f3"), ("Type 1", "#bfe9df"), ("Type S\u22121", "#5fcfb4"),
                                  ("Malignant", ORANGE))):
        axA.add_patch(Rectangle((i * 13 - 0.5, 41.2), 1.6, 1.6, color=c, ec="#cccccc", lw=0.4, clip_on=False))
        axA.text(i * 13 + 1.6, 42.0, lab, fontsize=6.5, color=INK2, va="center")
    fig.text(0.0, 0.95, "A  Tissue at surgery (schematic)", fontsize=8.5, fontweight="bold", color=INK)

    # B: two routes to recurrence
    axB.set_xlim(-1, 103); axB.set_ylim(0, 100); axB.axis("off")
    fig.text(0.48, 0.95, "B  Two routes to locoregional recurrence", fontsize=8.5, fontweight="bold", color=INK)

    def box(x, y, w, hgt, title, body, ec):
        axB.add_patch(FancyBboxPatch((x, y), w, hgt, boxstyle="round,pad=0.3,rounding_size=1.5",
                                     fc="white", ec=ec, lw=1.2))
        axB.text(x + 2, y + hgt - 4, title, fontsize=7.2, fontweight="bold", color=INK, va="top")
        axB.text(x + 2, y + hgt - 12.5, body, fontsize=6.5, color=INK2, va="top", linespacing=1.4)

    def arrow(p, q):
        axB.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=8, color=INK2, lw=0.9))

    box(0, 32, 19, 36, "Surgery", "Excise all\ntissue within\nradius R of\nthe origin", INK2)
    box(26, 64, 46, 33, "Residual disease", "Present with probability \u03c0;\nlogit \u03c0 depends on margin,\nadjuvant RT, stage and subsite.\nRegrows with doubling time T\u2082", ORANGE)
    box(26, 3, 46, 33, "Cancerized field", "Premalignant clones persist\nbeyond the margin; new\nmalignant clones arise at\nrate \u03bc\u2083 per S\u22121 division", AQUA)
    box(79, 64, 22, 33, "Early\nrecurrence", "\nMostly within\nthe first year", ORANGE)
    box(79, 3, 22, 33, "Late\nrecurrence", "\nAccrues over\nyears", AQUA)
    arrow((19.8, 58), (25.5, 72)); arrow((19.8, 42), (25.5, 28))
    arrow((72.6, 80), (78.5, 80)); arrow((72.6, 19), (78.5, 19))
    axB.text(60, 50, "S(t) = S\u1da0(t) \u00d7 [1 \u2212 \u03c0 F\u1d63(t)]", fontsize=7.8, color=INK, ha="center",
             va="center", bbox=dict(boxstyle="round,pad=0.4", fc="#f6f6f6", ec="none"))
    save(fig, "Figure1_model_schematic")


# ---------------------------------------------------------------- Figure 2
def _ppc_panel(ax, mp, lab, letter):
    sel = mpos == mp
    t, lo_, co = t_all[sel], loco[sel], comp[sel]
    obs = aj_loco_cif(t, lo_, co, grid)
    bo = np.array([aj_loco_cif(t[b], lo_[b], co[b], grid) for b in (rng.choice(len(t), len(t)) for _ in range(300))])
    pi = FIT_A["pi_pos"] if mp else FIT_A["pi_neg"]
    pred = model_loco_cif(FIT_A["dt"], FIT_A["lu3"], FIT_A["R"], pi, FIT_A["mu"], FIT_A["sd"], EM, CRN, t, co, grid, L)
    bp = np.array([model_loco_cif(*r["best_point"], r["best"]["pi_pos" if mp else "pi_neg"], r["best"]["log10_nres_mean"],
                                  r["best"]["log10_nres_sd"], EM, CRN, t, co, grid, L) for r in repsA])
    ax.fill_between(grid, *np.quantile(bo, [.025, .975], 0), step="post", color=INK, alpha=0.10, lw=0)
    ax.step(grid, obs, where="post", color=INK, lw=1.4)
    ax.fill_between(grid, *np.quantile(bp, [.025, .975], 0), color=BLUE, alpha=0.18, lw=0)
    ax.plot(grid, pred, color=BLUE, lw=1.8)
    end_labels(ax, [(obs[-1], "Observed"), (pred[-1], "Model")], gap=0.03)
    ax.set_title(f"{lab} (n = {sel.sum()}; {int(lo_.sum())} events)", loc="left", fontsize=8, color=INK)
    style(ax, ylab=(letter == "A")); panel(ax, letter); ax.set_ylim(0, 0.42)


def _src_panel(ax, key, lab, letter):
    f0, r0, tot0 = latent_parts(FIT_A["dt"], FIT_A["lu3"], FIT_A["R"], FIT_A[key], FIT_A["mu"], FIT_A["sd"])
    bs = np.array([latent_parts(*rp["best_point"], rp["best"][key], rp["best"]["log10_nres_mean"],
                                rp["best"]["log10_nres_sd"]) for rp in repsA])
    for k, (c, y0) in enumerate(((AQUA, f0), (ORANGE, r0), (BLUE, tot0))):
        ax.fill_between(grid, *np.quantile(bs[:, k, :], [.025, .975], 0), color=c, alpha=0.13, lw=0)
        ax.plot(grid, y0, color=c, lw=1.8)
    end_labels(ax, [(f0[-1], "Field"), (r0[-1], "Residual"), (tot0[-1], "Total")], gap=0.045)
    ax.set_title(f"{lab}: source of recurrence", loc="left", fontsize=8, color=INK)
    style(ax, ylab=False); panel(ax, letter); ax.set_ylim(0, 0.6)
    if letter == "C":
        ax.set_ylabel("Cumulative risk before\ncompeting events", fontsize=7.5, color=INK2)


def figure2():
    fig, axes = plt.subplots(2, 2, figsize=(180 * MM, 128 * MM))
    _ppc_panel(axes[0, 0], False, "Negative margin", "A")
    _ppc_panel(axes[0, 1], True, "Positive margin", "B")
    _src_panel(axes[1, 0], "pi_neg", "Negative margin", "C")
    _src_panel(axes[1, 1], "pi_pos", "Positive margin", "D")
    fig.tight_layout(w_pad=5, h_pad=2.5)
    save(fig, "Figure2_tcga_fit_and_sources")


# ---------------------------------------------------------------- Figure 4
def figure3():
    z = np.load(FD / "24_hancock_curves.npz")
    gH = z["grid"]
    groups = [("all", "All patients"), ("oral cavity", "Oral cavity"), ("larynx", "Larynx"),
              ("oropharynx", "Oropharynx"), ("hypopharynx", "Hypopharynx"), ("margin positive", "Positive margin")]
    fig, axes = plt.subplots(2, 3, figsize=(180 * MM, 118 * MM), sharey=True, sharex=True)
    for ax, (g, lab), letter in zip(axes.ravel(), groups, "ABCDEF"):
        k = lambda s: z[f"primary|{g}|{s}"]
        ax.fill_between(gH, k("obs_lo"), k("obs_hi"), step="post", color=INK, alpha=0.10, lw=0)
        ax.step(gH, k("obs"), where="post", color=INK, lw=1.4)
        ax.plot(gH, k("predA"), color=BLUE, lw=1.4, ls=(0, (4, 2)))
        ax.fill_between(gH, k("predC_lo"), k("predC_hi"), color=ORANGE, alpha=0.18, lw=0)
        ax.plot(gH, k("predC"), color=ORANGE, lw=1.8)
        ax.set_title(f"{lab} (n = {int(k('n'))}; {int(k('events'))} events)", loc="left", fontsize=8, color=INK)
        style(ax, ylab=False); panel(ax, letter); ax.set_ylim(0, 0.40)
        if letter not in "DEF":
            ax.set_xlabel("")
    for ax in axes[:, 0]:
        ax.set_ylabel("Cumulative incidence,\nlocoregional recurrence", fontsize=7.5, color=INK2)
    handles = [plt.Line2D([], [], color=INK, lw=1.4), plt.Line2D([], [], color=BLUE, lw=1.4, ls=(0, (4, 2))),
               plt.Line2D([], [], color=ORANGE, lw=1.8)]
    fig.legend(handles, ["HANCOCK observed (95% CI)", "Model A (margin only)", "Model C (95% prediction band)"],
               loc="upper center", ncol=3, frameon=False, fontsize=7.5, bbox_to_anchor=(0.5, 1.03))
    fig.tight_layout(rect=(0, 0, 1, 0.96), w_pad=2.5, h_pad=2)
    save(fig, "Figure3_hancock_evaluation")


# ---------------------------------------------------------------- Figure 5
def figure4():
    z = np.load(FD / "26_margin_curves.npz"); gM = z["grid"]
    order = ["involved", "<1 mm", "1-4 mm", ">=5 mm"]
    lab = {"involved": "Involved", "<1 mm": "<1 mm", "1-4 mm": "1–4 mm", ">=5 mm": "≥5 mm"}
    fig, ax = plt.subplots(figsize=(100 * MM, 72 * MM))
    for g, c in zip(order, RAMP):
        ax.step(gM, z[f"{g}|cif"], where="post", color=c, lw=1.8,
                label=f"{lab[g]} (n = {int(z[f'{g}|n'])}; {int(z[f'{g}|events'])} events)")
    style(ax); ax.set_ylim(0, 0.25)
    ax.legend(loc="upper left", frameon=False, fontsize=7, title="Closest margin", title_fontsize=7)
    ax.set_title("HANCOCK (524 patients with a recorded margin distance)", loc="left", fontsize=8, color=INK)
    save(fig, "Figure4_margin_distance")


# ---------------------------------------------------------------- Supplementary
def figureS1():
    p = pd.read_csv(ROOT / "tables/17_hnsc_profile_grid.csv")
    p["dev"] = 2 * (p.loglik.max() - p.loglik)
    m = p.groupby(["lu3", "dt"]).dev.min().unstack()
    fig, ax = plt.subplots(figsize=(120 * MM, 70 * MM))
    im = ax.imshow(np.minimum(m.values, 60), cmap=matplotlib.colors.LinearSegmentedColormap.from_list(
        "b", ["#0e3d7e", "#338ced", "#cce3fd", "#ffffff"]), aspect="auto", origin="lower")
    ax.set_xticks(range(m.shape[1])); ax.set_xticklabels([f"{c:g}" for c in m.columns], fontsize=7)
    ax.set_yticks(range(m.shape[0])); ax.set_yticklabels([f"{c:g}" for c in m.index], fontsize=7)
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            v = m.values[i, j]
            ax.text(j, i, f"{v:.0f}" if v < 100 else ">99", ha="center", va="center", fontsize=6,
                    color="white" if v < 15 else INK)
    ax.set_xlabel("Tumour doubling time (days)", fontsize=7.5, color=INK2)
    ax.set_ylabel("log₁₀ μ₃", fontsize=7.5, color=INK2)
    cb = fig.colorbar(im, ax=ax, shrink=0.8); cb.set_label("Deviance from best fit (capped at 60)", fontsize=7, color=INK2)
    cb.ax.tick_params(labelsize=6.5, colors=INK2)
    ax.set_title("TCGA-HNSC, model A: profile deviance (minimum over excision radius)", loc="left", fontsize=8, color=INK)
    save(fig, "FigureS1_hnsc_profile_deviance")


def figureS2():
    fig, axes = plt.subplots(1, 2, figsize=(180 * MM, 66 * MM), sharey=True)
    for ax, c, lab, letter in ((axes[0], "nsclc", "NSCLC (TCGA; 590 patients, 54 events)", "A"),
                               (axes[1], "thca", "Thyroid (TCGA; 423 patients, 22 events)", "B")):
        for m, col, ls in (("A", BLUE, "-"), ("B", ORANGE, (0, (4, 2)))):
            p = pd.read_csv(ROOT / f"tables/21_{c}_{m}_profile.csv")
            d = (2 * (p.loglik.max() - p.loglik)).groupby(p.lu3).min()
            ax.plot(d.index, d.values, color=col, lw=1.8, ls=ls, marker="o", ms=3.5, label=f"Model {m}")
        ax.axhline(3.84, color=INK2, lw=0.7, ls=":")
        ax.text(-3.55, 4.6, "3.84", fontsize=6.5, color=INK2, ha="right")
        ax.set_title(lab, loc="left", fontsize=8, color=INK); panel(ax, letter)
        ax.set_xlabel("log₁₀ μ₃ (transformation rate)", fontsize=7.5, color=INK2)
        ax.grid(axis="y", color=GRID_C, lw=0.6)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(colors=INK2, labelsize=7); ax.set_ylim(0, 40)
    axes[0].set_ylabel("Profile deviance", fontsize=7.5, color=INK2)
    axes[0].legend(frameon=False, fontsize=7)
    fig.tight_layout(w_pad=3)
    save(fig, "FigureS2_nsclc_thyroid_profiles")


def figureS3():
    reps = [json.loads(pathlib.Path(f).read_text()) for f in sorted(glob.glob(str(ROOT / "tables/calibration_hnsc_C/rep_*.json")))]
    bp = pd.DataFrame([r["best_point"] for r in reps], columns=["dt", "lu3", "R"])
    fig, axes = plt.subplots(1, 3, figsize=(180 * MM, 55 * MM), sharey=True)
    for ax, col, lab, truth, letter in ((axes[0], "dt", "Doubling time (days)", 15, "A"),
                                        (axes[1], "lu3", "log₁₀ μ₃", -6, "B"),
                                        (axes[2], "R", "Excision radius (cells)", 5, "C")):
        vc = bp[col].value_counts(normalize=True).sort_index()
        x = np.arange(len(vc))
        ax.bar(x, vc.values, width=0.7, color=[ORANGE if v == truth else "#84b9f3" for v in vc.index])
        ax.set_xticks(x); ax.set_xticklabels([f"{v:g}" for v in vc.index], fontsize=7)
        ax.set_xlabel(lab, fontsize=7.5, color=INK2); panel(ax, letter)
        ax.grid(axis="y", color=GRID_C, lw=0.6); ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(colors=INK2, labelsize=7)
        ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    axes[0].set_ylabel("Share of 200 refits", fontsize=7.5, color=INK2)
    fig.text(0.01, -0.06, "Orange: value used to simulate the bootstrap cohorts (the fitted value).", fontsize=7, color=INK2)
    fig.tight_layout(w_pad=2)
    save(fig, "FigureS3_bootstrap_refits")


if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3", "4", "S1", "S2", "S3"]
    for w in which:
        globals()[f"figure{w}"]()
