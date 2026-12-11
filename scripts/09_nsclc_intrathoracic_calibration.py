"""09 - Calibrate the ambiguous MSK-CHORD NSCLC "intrathoracic only"
recurrence category against TCGA NSCLC, where the recurrence type
(locoregional / distant) is recorded by the clinical sites.

Logic: among first recurrences of known type, let p_T = TCGA locoregional
share. In MSK-CHORD, first recurrences are locoregional (L), intrathoracic
(I) or distant (D). If a fraction f of I is locoregional, the MSK-CHORD
locoregional share is (L + f*I)/(L + I + D). Setting this equal to p_T gives
    f = (p_T*(L + I + D) - L) / I        (clipped to [0, 1]).
Estimated overall and within pathologic stage (I, II, III); a stage-
standardised f re-weights TCGA stage-specific shares to the MSK-CHORD stage
mix. 95% CIs: bootstrap of both cohorts (1,000 replicates).

Caveats: different eras and institutions; TCGA's "Locoregional" form field
does not record laterality or new primaries; first-recurrence counts ignore
timing and censoring. This is a plausibility range for f, not an estimate
to plug into the model without GENIE BPC validation.

Inputs : data/derived/chord_cohort.csv, data/derived/tcga_cohorts.csv
Outputs: tables/09_intrathoracic_calibration.csv
"""
import pathlib
import numpy as np, pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
rng = np.random.default_rng(909)
ch = pd.read_csv(ROOT / "data/derived/chord_cohort.csv", index_col=0)
tc = pd.read_csv(ROOT / "data/derived/tcga_cohorts.csv", index_col=0)
ch = ch[ch.cohort.eq("inception") & ch.cancer.eq("NSCLC") &
        ch.rec_site.isin(["locoregional", "intrathoracic", "distant"])]
tc = tc[tc.cohort.eq("inception") & tc.cancer.eq("NSCLC (TCGA)") &
        tc.rec_site.isin(["locoregional", "distant"])]


def f_hat(chs, tcs):
    L = (chs.rec_site == "locoregional").sum(); I = (chs.rec_site == "intrathoracic").sum()
    D = (chs.rec_site == "distant").sum()
    p = (tcs.rec_site == "locoregional").mean() if len(tcs) else np.nan
    return p, (L, I, D), np.clip((p * (L + I + D) - L) / I, 0, 1) if I else np.nan


def f_std(chs, tcs):
    """TCGA stage-specific loco shares standardised to the MSK-CHORD stage mix."""
    w = chs.stage.value_counts(normalize=True)
    p = sum(w[s] * (tcs.rec_site[tcs.stage == s] == "locoregional").mean() for s in w.index)
    L = (chs.rec_site == "locoregional").sum(); I = (chs.rec_site == "intrathoracic").sum()
    D = (chs.rec_site == "distant").sum()
    return p, np.clip((p * (L + I + D) - L) / I, 0, 1)


rows = []
for lab, cs, ts in [("all stages", ch, tc)] + [(f"stage {s}", ch[ch.stage == s], tc[tc.stage == s])
                                                for s in ("I", "II", "III")]:
    p, (L, I, D), f = f_hat(cs, ts)
    bs = []
    for _ in range(1000):
        a = cs.iloc[rng.integers(0, len(cs), len(cs))]; b = ts.iloc[rng.integers(0, len(ts), len(ts))]
        bs.append(f_hat(a, b)[2])
    rows.append(dict(stratum=lab, tcga_typed_recurrences=len(ts), tcga_loco_share=round(p, 3),
                     chord_L=L, chord_I=I, chord_D=D,
                     chord_loco_share_if_I_none=round(L / (L + I + D), 3),
                     chord_loco_share_if_I_all=round((L + I) / (L + I + D), 3),
                     f_intrathoracic_locoregional=round(f, 2),
                     f_lo=round(np.nanquantile(bs, .025), 2), f_hi=round(np.nanquantile(bs, .975), 2)))
p, f = f_std(ch, tc)
bs = [f_std(ch.iloc[rng.integers(0, len(ch), len(ch))], tc.iloc[rng.integers(0, len(tc), len(tc))])[1]
      for _ in range(1000)]
rows.append(dict(stratum="stage-standardised to MSK-CHORD mix", tcga_typed_recurrences=len(tc),
                 tcga_loco_share=round(p, 3), f_intrathoracic_locoregional=round(f, 2),
                 f_lo=round(np.nanquantile(bs, .025), 2), f_hi=round(np.nanquantile(bs, .975), 2)))
out = pd.DataFrame(rows)
out.to_csv(ROOT / "tables/09_intrathoracic_calibration.csv", index=False)
pd.set_option("display.width", 250)
print(out.to_string(index=False))
print("stage mix of first recurrences  MSK-CHORD:", ch.stage.value_counts(normalize=True).round(2).to_dict(),
      " TCGA:", tc.stage.value_counts(normalize=True).round(2).to_dict())
