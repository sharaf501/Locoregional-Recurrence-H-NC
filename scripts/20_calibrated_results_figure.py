"""20 - Figure of the calibrated head & neck estimates (percentile bootstrap,
200 parametric-bootstrap refits; script 19).
Output: figures/20_hnsc_calibrated_estimates.png
"""
import pathlib
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = pathlib.Path(__file__).resolve().parents[1]
iv = pd.read_csv(ROOT / "tables/19_hnsc_calibrated_intervals.csv").set_index("quantity")
pp = pd.read_csv(ROOT / "tables/19_bootstrap_parameters.csv").set_index("parameter")
rows = [("5-y locoregional risk, margin -", iv.loc["risk60_neg"]),
        ("5-y locoregional risk, margin +", iv.loc["risk60_pos"]),
        ("5-y field-derived risk", iv.loc["field_risk60"]),
        ("Residual share, margin -", iv.loc["resid_share_neg"]),
        ("Residual share, margin +", iv.loc["resid_share_pos"]),
        ("P(residual disease), margin -", pp.loc["pi_neg"]),
        ("P(residual disease), margin +", pp.loc["pi_pos"]),
        ("Margin effect on P(residual), + minus -", pp.loc["pi_diff"])]
fig, ax = plt.subplots(figsize=(7.6, 4.4))
y = np.arange(len(rows))[::-1]
for yi, (lab, r) in zip(y, rows):
    ax.plot([r.pct_ci_low, r.pct_ci_high], [yi, yi], color="#257de0", lw=2.2, solid_capstyle="round")
    ax.plot(r.estimate, yi, "o", ms=8, color="#257de0", mec="white", mew=1.5)
    ax.text(1.02, yi, f"{100*r.estimate:.0f}% ({100*r.pct_ci_low:.0f} to {100*r.pct_ci_high:.0f})",
            va="center", fontsize=8.5, color="#191919", transform=ax.get_yaxis_transform())
ax.axvline(0, color="#999999", lw=0.8)
ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=9, color="#191919")
ax.set_xlim(-0.2, 1.0)
ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0, decimals=0))
ax.grid(axis="x", color="#e6e6e6", lw=0.8); ax.set_axisbelow(True)
for sp in ("top", "right", "left"):
    ax.spines[sp].set_visible(False)
ax.tick_params(colors="#666666", labelsize=8, length=0)
ax.set_title("TCGA head & neck: calibrated model estimates (n = 362, 62 locoregional events)",
             loc="left", fontsize=10, color="#191919")
fig.text(0.01, -0.04, "Point: estimate; line: 95% percentile interval from 200 parametric-bootstrap refits. "
         "Risks and shares are latent (before competing distant recurrence and death). Residual probabilities are "
         "after adjuvant treatment, which was more frequent with positive margins.", fontsize=7.3, color="#666666", wrap=True)
fig.tight_layout(rect=(0, 0, 0.86, 1))
fig.savefig(ROOT / "figures/20_hnsc_calibrated_estimates.png", dpi=200, bbox_inches="tight")
