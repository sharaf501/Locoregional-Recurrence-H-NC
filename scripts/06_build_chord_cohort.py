"""06 - Build the MSK-CHORD resected stage I-III cohorts (breast, colorectal,
NSCLC) with a first-recurrence endpoint split into locoregional vs distant.

All MSK-CHORD timeline dates are days relative to the patient's first
MSK-IMPACT sequencing date (day 0); OS_MONTHS is also measured from day 0.

Cohort definition (each step is counted in tables/06_flow.csv)
  1. Cancer type of the patient's first sequenced sample is Breast Cancer,
     Colorectal Cancer or Non-Small Cell Lung Cancer.
  2. Index diagnosis = earliest tumour-registry primary diagnosis whose ICD-O
     topography matches (C50 breast; C18-C20 colorectum; C34 lung).
  3. Pathologic stage group I-III (PATH_GROUP begins with 1, 2 or 3). A
     pathologic stage implies resection; in situ, stage IV and unknown are
     excluded.
  4. A surgical procedure dated -30 to +365 days from diagnosis (first one
     is the index surgery; the window allows neoadjuvant therapy).
  5. Delayed entry: patients enter the risk set at
        entry = max(90 days after surgery, first sequencing date).
     The 90-day grace period avoids counting post-operative imaging changes
     and residual disease seen at first restaging. Patients with a
     recurrence, death or end of follow-up before entry are excluded
     (left truncation), because they could only appear in MSK-CHORD after
     that event. Patients entering after the grace period with an NLP
     HAS_CANCER == "Y" report between surgery + 90 d and entry + 30 d are
     also excluded: they were almost always sequenced at recurrence.
  6. PRIMARY analysis = inception cohort: first sequencing no later than
     6 months after surgery. Later-sequenced patients who pass step 5 are
     kept (cohort == "late_entrant") for a sensitivity analysis only,
     because sequencing years after surgery is itself driven by suspected
     recurrence.

Endpoint (time from surgery, days)
  First recurrence = first radiology report with NLP PROGRESSION == "Y"
  after surgery + 90 d, CONFIRMED by an NLP HAS_CANCER == "Y" report within
  +/-30 days (primary definition). Unconfirmed version kept as sensitivity.
  Site of first recurrence = NLP organ sites on reports dated -30..+60 days
  around the recurrence date:
     distant   any of Bone, Liver, CNS/Brain, Adrenal Glands, Intra-Abdominal,
               Reproductive Organs; plus Lung and Pleura for breast/CRC
     locoregional (proxy)  only Lymph Nodes and/or Other
     intrathoracic (NSCLC only) only Lung/Pleura +/- Lymph Nodes/Other:
               ambiguous between local recurrence, new primary and
               intrapulmonary metastasis
     site unknown  no site report in the window
  MSK-CHORD has no "primary organ / local" site label, so locoregional is
  defined by exclusion and must be validated (GENIE BPC, Phase 2b).
  Competing event: death without recurrence. Censoring: last radiology report.

Covariates: approx. age at surgery, sex, pathologic stage (I/II/III),
histology, receptor status (breast), MSI (CRC), smoking (NSCLC), neoadjuvant
and adjuvant systemic therapy and radiotherapy (from the timelines).

Outputs: data/derived/chord_cohort.csv, tables/06_flow.csv,
         tables/06_cohort_summary.csv
"""
import pathlib, re
import numpy as np, pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "msk_chord_2024"
OUT = ROOT / "data" / "derived"; OUT.mkdir(parents=True, exist_ok=True)
(ROOT / "tables").mkdir(exist_ok=True)
GRACE, SURG_WIN, SITE_WIN, CONFIRM_WIN = 90, (-30, 365), (-30, 60), 30
TYPES = {"Breast Cancer": ("C50",), "Colorectal Cancer": ("C18", "C19", "C20"),
         "Non-Small Cell Lung Cancer": ("C34",)}
SHORT = {"Breast Cancer": "Breast", "Colorectal Cancer": "Colorectal",
         "Non-Small Cell Lung Cancer": "NSCLC"}
ALWAYS_DISTANT = {"Bone", "Liver", "CNS/Brain", "Adrenal Glands", "Intra-Abdominal",
                  "Reproductive Organs"}

rd = lambda f: pd.read_csv(RAW / f, sep="\t", comment="#", low_memory=False)
pt = rd("data_clinical_patient.txt").set_index("PATIENT_ID")
sa = rd("data_clinical_sample.txt")
dx = rd("data_timeline_diagnosis.txt")
su = rd("data_timeline_surgery.txt")
pr = rd("data_timeline_progression.txt")
cp = rd("data_timeline_cancer_presence.txt")
ts = rd("data_timeline_tumor_sites.txt")
rt = rd("data_timeline_radiation.txt")
tx = rd("data_timeline_treatment.txt")
spec = rd("data_timeline_specimen_surgery.txt")

flow = []
def step(label, ids):
    s = pd.Series(list(ids))
    flow.append(dict(step=label, n=len(ids)))
    return ids

# 1. cancer type of first sequenced sample
spec = spec.sort_values(["PATIENT_ID", "SEQ_DATE"])
first_sample = spec.groupby("PATIENT_ID").SAMPLE_ID.first()
s_info = sa.set_index("SAMPLE_ID")
ctype = first_sample.map(s_info["CANCER_TYPE"])
base = pd.DataFrame({"cancer_type": ctype})
base = base[base.cancer_type.isin(TYPES)]
base["first_sample"] = first_sample
base["first_sample_type"] = base.first_sample.map(s_info["SAMPLE_TYPE"])
base["histology"] = base.first_sample.map(s_info["CANCER_TYPE_DETAILED"])
step("1 first sequenced sample is breast / colorectal / NSCLC", base.index)

# 2. index diagnosis matching topography
dx["topo"] = dx.DX_DESCRIPTION.str.extract(r"\|\s*(C\d{2})\d?\)\s*$")[0]
dx = dx.join(base[["cancer_type"]], on="PATIENT_ID", how="inner")
dx = dx[[t in TYPES[c] for t, c in zip(dx.topo.fillna(""), dx.cancer_type)]]
idx = dx.sort_values("START_DATE").groupby("PATIENT_ID").first()
base = base.join(idx[["START_DATE", "PATH_GROUP", "CLINICAL_GROUP", "AJCC", "SUMMARY"]]
                 .rename(columns={"START_DATE": "dx_day"}), how="inner")
step("2 has matching tumour-registry primary diagnosis", base.index)

# 3. pathologic stage I-III
pg = base.PATH_GROUP.astype(str).str.strip()
base["stage"] = pg.str[0].map({"1": "I", "2": "II", "3": "III"})
base = base[base.stage.notna()]
step("3 pathologic stage I-III", base.index)

# 4. index surgery
proc = su[su.SUBTYPE.eq("PROCEDURE")].join(base[["dx_day"]], on="PATIENT_ID", how="inner")
proc = proc[(proc.START_DATE >= proc.dx_day + SURG_WIN[0]) &
            (proc.START_DATE <= proc.dx_day + SURG_WIN[1])]
base["surg_day"] = proc.groupby("PATIENT_ID").START_DATE.min()
base = base[base.surg_day.notna()]
step("4 surgical procedure within -30..+365 d of diagnosis", base.index)

# ---- follow-up, death
rep = pd.concat([pr[["PATIENT_ID", "START_DATE"]], cp[["PATIENT_ID", "START_DATE"]],
                 ts[["PATIENT_ID", "START_DATE"]]])
base["last_imaging_day"] = rep.groupby("PATIENT_ID").START_DATE.max()
os_days = pt.OS_MONTHS * 30.4375
base["dead"] = pt.OS_STATUS.reindex(base.index).str.startswith("1").fillna(False)
base["os_day"] = os_days.reindex(base.index)

# ---- recurrence
s = base.surg_day
prY = pr[pr.PROGRESSION.eq("Y")].join(s.rename("surg"), on="PATIENT_ID", how="inner")
prY = prY[prY.START_DATE > prY.surg + GRACE]
cpY = cp[cp.HAS_CANCER.eq("Y")][["PATIENT_ID", "START_DATE"]]
m = prY[["PATIENT_ID", "START_DATE"]].merge(cpY, on="PATIENT_ID", suffixes=("", "_cp"))
m = m[(m.START_DATE_cp - m.START_DATE).abs() <= CONFIRM_WIN]
base["rec_day_unconfirmed"] = prY.groupby("PATIENT_ID").START_DATE.min()
base["rec_day"] = m.groupby("PATIENT_ID").START_DATE.min()

def site_class(pid, day, ctype):
    if pd.isna(day):
        return np.nan, ""
    g = ts_by.get(pid)
    if g is None:
        return "site unknown", ""
    g = g[(g.START_DATE >= day + SITE_WIN[0]) & (g.START_DATE <= day + SITE_WIN[1])]
    sites = set(g.TUMOR_SITE)
    if not sites:
        return "site unknown", ""
    distant = set(ALWAYS_DISTANT)
    if ctype != "Non-Small Cell Lung Cancer":
        distant |= {"Lung", "Pleura"}
    lab = ";".join(sorted(sites))
    if sites & distant:
        return "distant", lab
    if sites <= {"Lymph Nodes", "Other"}:
        return "locoregional", lab
    return "intrathoracic", lab          # NSCLC: Lung/Pleura without distant organs

ts_by = {k: v for k, v in ts.groupby("PATIENT_ID")}
for col, out in (("rec_day", "rec_site"), ("rec_day_unconfirmed", "rec_site_unconfirmed")):
    res = [site_class(p, d, c) for p, d, c in zip(base.index, base[col], base.cancer_type)]
    base[out] = [r[0] for r in res]
    base[out + "_organs"] = [r[1] for r in res]

# ---- delayed entry and outcome on the surgery time scale
base["entry"] = np.maximum(GRACE, -base.surg_day)              # day 0 = sequencing
def outcome(rec_col):
    t_rec = base[rec_col] - base.surg_day
    t_death = np.where(base.dead, base.os_day - base.surg_day, np.nan)
    t_cens = base.last_imaging_day - base.surg_day
    time = np.where(t_rec.notna(), t_rec, np.where(base.dead, t_death, t_cens))
    ev = np.where(t_rec.notna(), "recurrence", np.where(base.dead, "death", "censored"))
    return time, ev
base["time"], base["event"] = outcome("rec_day")
base["time_unconfirmed"], base["event_unconfirmed"] = outcome("rec_day_unconfirmed")

# ---- inception vs late entrants; prevalent disease at entry
INCEPTION_MAX = 182.6   # sequenced no later than 6 months after surgery
base["inception"] = base.entry <= INCEPTION_MAX
cpY_e = cp[cp.HAS_CANCER.eq("Y")].join(base[["surg_day", "entry"]], on="PATIENT_ID", how="inner")
cpY_e = cpY_e[(cpY_e.START_DATE >= cpY_e.surg_day + GRACE) &
              (cpY_e.START_DATE <= cpY_e.surg_day + cpY_e.entry + CONFIRM_WIN)]
base["prevalent_at_entry"] = base.index.isin(cpY_e.PATIENT_ID.unique()) & (base.entry > GRACE)

before = base[~(base.time > base.entry)]
base["excluded_reason"] = ""
base.loc[before.index, "excluded_reason"] = np.where(
    before.event.eq("recurrence"), "recurrence before entry",
    np.where(before.event.eq("death"), "death before entry", "follow-up ended before entry"))
for r in ("recurrence before entry", "death before entry", "follow-up ended before entry"):
    flow.append(dict(step=f"   excluded: {r}", n=int((base.excluded_reason == r).sum())))
base.loc[base.excluded_reason.eq("") & base.prevalent_at_entry, "excluded_reason"] = \
    "cancer on imaging at entry (sequenced at recurrence)"
flow.append(dict(step="   excluded: cancer on imaging at entry (sequenced at recurrence)",
                 n=int((base.excluded_reason == "cancer on imaging at entry (sequenced at recurrence)").sum())))
at_risk = base[base.excluded_reason.eq("")]
step("5 at risk after delayed entry", at_risk.index)
flow.append(dict(step="   of which late entrants (sequenced >6 mo after surgery; sensitivity only)",
                 n=int((~at_risk.inception).sum())))
coh = at_risk.copy()
coh["cohort"] = np.where(coh.inception, "inception", "late_entrant")
step("6 PRIMARY ANALYSIS: inception cohort", coh.index[coh.inception])

# ---- treatment covariates
def window_flag(df, lo_col, hi_col, lo_off, hi_off, mask=None):
    d = df if mask is None else df[mask]
    d = d.join(coh[["surg_day", "dx_day"]], on="PATIENT_ID", how="inner")
    lo = d[lo_col] + lo_off; hi = d[hi_col] + hi_off
    hit = d[(d.START_DATE >= lo) & (d.START_DATE < hi)].PATIENT_ID.unique()
    return coh.index.isin(hit)
sys_mask = tx.SUBTYPE.isin(["Chemo", "Targeted", "Immuno", "Biologic"])
coh["neoadj_systemic"] = window_flag(tx, "dx_day", "surg_day", -30, 0, sys_mask)
coh["adj_systemic"] = window_flag(tx, "surg_day", "surg_day", 0, 180, sys_mask)
coh["endocrine"] = window_flag(tx, "surg_day", "surg_day", -180, 365, tx.SUBTYPE.eq("Hormone"))
coh["neoadj_rt"] = window_flag(rt, "dx_day", "surg_day", -30, 0)
coh["adj_rt"] = window_flag(rt, "surg_day", "surg_day", 0, 270)

# ---- other covariates
P = pt.reindex(coh.index)
coh["sex"] = P.GENDER
coh["age_at_surgery_approx"] = (P.CURRENT_AGE_DEID - (coh.os_day - coh.surg_day) / 365.25).round(1)
coh["HR"] = P.HR; coh["HER2"] = P.HER2
coh["smoking"] = P.SMOKING_PREDICTIONS_3_CLASSES
coh["MSI"] = coh.first_sample.map(s_info["MSI_TYPE"])
coh["cancer"] = coh.cancer_type.map(SHORT)
for c in ("time", "entry", "time_unconfirmed"):
    coh[c + "_months"] = coh[c] / 30.4375

keep = ["cohort", "cancer", "histology", "stage", "sex", "age_at_surgery_approx", "HR", "HER2", "MSI",
        "smoking", "first_sample_type", "neoadj_systemic", "adj_systemic", "endocrine",
        "neoadj_rt", "adj_rt", "entry_months", "time_months", "event", "rec_site",
        "rec_site_organs", "time_unconfirmed_months", "event_unconfirmed",
        "rec_site_unconfirmed", "dx_day", "surg_day"]
coh[keep].to_csv(OUT / "chord_cohort.csv", index_label="PATIENT_ID")

# per-cancer flow
fl = pd.DataFrame(flow)
per = []
for lab, ids in (("after stage I-III resected (step 4)", base.index), ("at risk after delayed entry", coh.index),
                 ("PRIMARY: inception cohort", coh.index[coh.inception])):
    vc = base.loc[ids, "cancer_type"].map(SHORT).value_counts()
    per.append(dict(step=lab, **vc.to_dict()))
fl.to_csv(ROOT / "tables" / "06_flow.csv", index=False)
pd.DataFrame(per).to_csv(ROOT / "tables" / "06_flow_by_cancer.csv", index=False)

# summary
rows = []
for (cn, ch), g in coh.groupby(["cancer", "cohort"]):
    ev = g.event; site = g.rec_site
    rows.append(dict(cancer=cn, cohort=ch, n=len(g),
                     stage_I=(g.stage == "I").sum(), stage_II=(g.stage == "II").sum(),
                     stage_III=(g.stage == "III").sum(),
                     median_entry_months=g.entry_months.median().round(1),
                     median_followup_months=g.time_months[ev.eq("censored")].median().round(1),
                     recurrences=(ev == "recurrence").sum(),
                     locoregional=(site == "locoregional").sum(),
                     intrathoracic=(site == "intrathoracic").sum(),
                     distant=(site == "distant").sum(), site_unknown=(site == "site unknown").sum(),
                     deaths_without_recurrence=(ev == "death").sum(),
                     adj_rt=g.adj_rt.sum(), adj_systemic=g.adj_systemic.sum()))
summ = pd.DataFrame(rows)
summ.to_csv(ROOT / "tables" / "06_cohort_summary.csv", index=False)
pd.set_option("display.width", 250)
print(fl.to_string(index=False)); print(pd.DataFrame(per).to_string(index=False))
print(summ.to_string(index=False))
