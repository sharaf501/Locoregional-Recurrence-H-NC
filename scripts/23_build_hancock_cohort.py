"""23 - Build the HANCOCK external validation cohort (head & neck; Dorrich et
al., Nature Communications 2025;16:7163; https://hancock.research.fau.eu/;
StructuredData.zip full release provided by S.D.A. on 2026-12-10).

All 763 patients had curative-intent primary surgery. Time zero = initial
diagnosis (days_to_* fields), as for TCGA.

Exclusions: distant metastasis at diagnosis (primarily_metastasis == yes);
CUP; non-squamous histology; 90-day landmark (event or end of follow-up
before day 90).

First event (HANCOCK "recurrence" includes distant relapse):
  t_first = earliest of days_to_recurrence and days_to_metastasis_1..4
  distant       a metastasis with an organ site (anything except LymphNodes
                alone) dated within +/-30 d of t_first
  distant_nodal metastasis with LymphNodes as the only site within +/-30 d
                (probably distant nodes, since neck relapses are recorded as
                recurrence): counted as DISTANT in the primary analysis,
                as LOCOREGIONAL in a sensitivity analysis (rec_site_sens)
  locoregional  recurrence with no metastasis within +/-30 d
Competing event: death without recurrence (survival_status, days to last
information). Censoring: last information.

Covariates, same coding as TCGA (script 07): margin (R0 negative; R1/R2
positive; RX indeterminate), adj_rt (yes/no; no "unknown" category in
HANCOCK), stage III-IV approximated as pT3-4 or pN >= 1 (AJCC-7-like; HPV+
oropharynx is not restaged), plus subsite, p16, perinodal invasion and
closest margin in cm.

Output: data/derived/hancock_cohort.csv, tables/23_hancock_flow.csv
"""
import json, pathlib
import numpy as np, pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "hancock"
cl = pd.DataFrame(json.load(open(RAW / "clinical_data.json")))
pa = pd.DataFrame(json.load(open(RAW / "pathological_data.json")))
d = cl.merge(pa, on="patient_id", how="inner").set_index("patient_id")
flow = [dict(step="1 HANCOCK patients (all curative primary surgery)", n=len(d))]
d = d[~d.primarily_metastasis.eq("yes")]
flow.append(dict(step="2 no distant metastasis at diagnosis", n=len(d)))
d = d[~d.primary_tumor_site.eq("CUP") & d.histologic_type.fillna("SCC").str.startswith("SCC")]
flow.append(dict(step="3 known primary site, squamous histology", n=len(d)))

WIN = 30
met_days = d[[f"days_to_metastasis_{k}" for k in range(1, 5)]].to_numpy(float)
met_locs = d[[f"metastasis_{k}_locations" for k in range(1, 5)]].to_numpy(object)
t_rec = d.days_to_recurrence.to_numpy(float)
t_first = np.fmin(t_rec, np.nanmin(np.where(np.isnan(met_days), np.inf, met_days), axis=1))
t_first[np.isinf(t_first)] = np.nan
site, site_sens, organs = [], [], []
for i in range(len(d)):
    if np.isnan(t_first[i]):
        site.append(np.nan); site_sens.append(np.nan); organs.append(""); continue
    near = [str(met_locs[i, k]) for k in range(4)
            if not np.isnan(met_days[i, k]) and abs(met_days[i, k] - t_first[i]) <= WIN]
    toks = set(" ".join(near).split())
    organs.append(" ".join(sorted(toks)))
    if toks - {"LymphNodes"}:
        site.append("distant"); site_sens.append("distant")
    elif toks:
        site.append("distant"); site_sens.append("locoregional")    # nodal-only "metastasis"
    else:
        site.append("locoregional"); site_sens.append("locoregional")
d["rec_day"] = t_first
d["rec_site"] = site; d["rec_site_sens"] = site_sens; d["rec_organs"] = organs
dead = d.survival_status.eq("deceased")
d["time"] = np.where(d.rec_day.notna(), d.rec_day, d.days_to_last_information)
d["event"] = np.where(d.rec_day.notna(), "recurrence", np.where(dead, "death", "censored"))
before = d.time <= 90
flow.append(dict(step="   excluded: event or end of follow-up before day 90", n=int(before.sum())))
d = d[~before].copy()
flow.append(dict(step="4 analysis cohort", n=len(d)))
d["margin"] = d.resection_status.map({"R0": "negative", "R1": "positive", "R2": "positive", "RX": "indeterminate"})
d["adj_rt"] = d.adjuvant_radiotherapy.map({"yes": "yes", "no": "no"})
pt = d.pT_stage.astype(str); pn = d.pN_stage.astype(str)
adv = pt.str.match(r"pT[34]") | (pn.str.match(r"pN[123]"))
d["stage"] = np.where(adv, "III", "I")             # III = 'III-IV' group, I = 'I-II' group
d["cancer"] = "Head & neck (HANCOCK)"; d["cohort"] = "inception"; d["project"] = "HANCOCK"
d["entry_months"] = 90 / 30.4375
d["time_months"] = d.time / 30.4375
d["subsite"] = d.primary_tumor_site
d["p16"] = d.hpv_association_p16
d["closest_margin_cm"] = d.closest_resection_margin_in_cm
keep = ["project", "cancer", "cohort", "subsite", "p16", "age_at_initial_diagnosis", "sex", "pT_stage",
        "pN_stage", "stage", "perinodal_invasion", "margin", "resection_status", "closest_margin_cm",
        "adj_rt", "adjuvant_radiochemotherapy", "entry_months", "time_months", "event", "rec_site",
        "rec_site_sens", "rec_organs", "year_of_initial_diagnosis"]
(ROOT / "data/derived").mkdir(parents=True, exist_ok=True)
d[keep].to_csv(ROOT / "data/derived/hancock_cohort.csv", index_label="PATIENT_ID")
fl = pd.DataFrame(flow); fl.to_csv(ROOT / "tables/23_hancock_flow.csv", index=False)
print(fl.to_string(index=False))
print(d.event.value_counts().to_dict(), d.rec_site.value_counts().to_dict(), "| sens:", d.rec_site_sens.value_counts().to_dict())
fit = d[d.margin.isin(["negative", "positive"])]
fit = fit.assign(loco=fit.event.eq("recurrence") & fit.rec_site.eq("locoregional"))
print(fit.groupby(["margin", "adj_rt"]).agg(n=("loco", "size"), loco=("loco", "sum")).T.to_string())
print("subsite:", d.subsite.value_counts().to_dict(), "| median FU censored (mo):",
      round(d.time_months[d.event.eq("censored")].median(), 1))
