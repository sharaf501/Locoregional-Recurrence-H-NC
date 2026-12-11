"""21 - Fit the Phase 3 model with residual probability depending on
covariates, for each TCGA cancer (head & neck, NSCLC, thyroid).

Models (residual probability pi; field component as before):
  A  logit pi = b0 + b_margin*margin_pos                       (= script 17 model)
  B  logit pi = b0 + b_margin*margin_pos + b_rt*adjuvant_RT
                + b_unk*adjuvant_RT_unknown + b_stage*stage_III_IV
  C  model B + b_oral*oral_cavity   (added after external validation on
     HANCOCK showed the pooled TCGA fit, 49% oral cavity, over-predicts in an
     oropharynx-heavy cohort)
Adjuvant RT is resolved against the recurrence date (script 07, `adj_rt`;
I-131 counts for thyroid). The "unknown" category (radiotherapy records
without dates or intent) is enriched for salvage treatment, so b_unk is a
nuisance term and is not interpreted. RT is given to higher-risk patients
(confounding by indication); the stage term adjusts only partly, so b_rt is
NOT a causal treatment effect.

Usage: python3 scripts/21_fit_covariate_models.py --cancer hnsc|nsclc|thca --model A|B
Output: tables/21_<cancer>_<model>_profile.csv
"""
import sys, pathlib, importlib.util, argparse, time
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
from fieldrec.fit import GridInterpolator, load_grid_curves, prepare_X, profile_grid_X

ap = argparse.ArgumentParser()
ap.add_argument("--cancer", required=True, choices=["hnsc", "nsclc", "thca"])
ap.add_argument("--model", required=True, choices=["A", "B", "C"])
a = ap.parse_args()
LABEL = {"hnsc": "Head & neck", "nsclc": "NSCLC (TCGA)", "thca": "Thyroid"}[a.cancer]
COVS = {"A": ["margin_pos"], "B": ["margin_pos", "adj_rt_yes", "adj_rt_unknown", "advanced_stage"],
        "C": ["margin_pos", "adj_rt_yes", "adj_rt_unknown", "advanced_stage", "oral_cavity"]}[a.model]

spec = importlib.util.spec_from_file_location("g13", ROOT / "scripts" / "13_pilot_field_grid.py")
g13 = importlib.util.module_from_spec(spec); spec.loader.exec_module(g13)
HP = ROOT / "data" / "derived" / "field_grid_hp"
# Grid: full2 (396 points, incl. extension 2) for NSCLC and thyroid when present;
# head & neck stays on the 256-point grid its calibration used (optimum interior).
WHICH = "full2" if (a.cancer != "hnsc" and all((HP / f"{g13.key(*q)}.npz").exists() for q in g13.grid("full2"))) else "full"
PTS, CUR = load_grid_curves(HP, g13.grid(WHICH), g13.key, tq=np.arange(0, 121, 1.0))
EM = GridInterpolator(PTS, CUR, n_fields=1000)
tc = pd.read_csv(ROOT / "data/derived/tcga_cohorts.csv", index_col=0)
df = tc[(tc.cancer == LABEL) & (tc.cohort == "inception")]
data = prepare_X(df, COVS)
t0 = time.time()
prof = profile_grid_X(data, EM, g13.grid(WHICH), seed=21)
prof.to_csv(ROOT / f"tables/21_{a.cancer}_{a.model}_profile.csv", index=False)
b = prof.iloc[0]
dts, lus = sorted({q[0] for q in g13.grid(WHICH)}), sorted({q[1] for q in g13.grid(WHICH)})
edge = dict(dt=b["dt"] in (dts[0], dts[-1]), lu3=b["lu3"] in (lus[0], lus[-1]), R=b["R"] in (0.0, 20.0), grid=WHICH)
print(f"{LABEL} model {a.model}: n={len(data['time'])}, loco={int(data['loco'].sum())}, "
      f"patterns={len(data['patterns'])}, {time.time()-t0:.0f}s")
print(b.round(3).to_string())
print("best point on grid edge:", edge)
