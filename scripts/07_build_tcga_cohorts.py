"""07 - Build TCGA resected cohorts with first recurrence typed as
locoregional vs distant by GDC: head & neck (HNSC), lung adenocarcinoma
(LUAD), lung squamous (LUSC) and thyroid (THCA).

Inputs (data/raw/gdc_tcga_<project>/, GDC portal "Clinical" TSV downloads
made by the user on 2026-12-08): clinical.tsv, follow_up.tsv,
pathology_detail.tsv; plus data/raw/hnsc_tcga/data_clinical_patient.txt
(cBioPortal; HPV status for HNSC).

Cohort (per project)
  1. All cases.
  2. Resected: HNSC - pathology margin status recorded; LUAD/LUSC/THCA -
     residual tumour (R) classification recorded (R0/R1/R2/RX). Unified
     variable `margin`: negative (Uninvolved / R0), positive (Involved /
     R1 / R2), indeterminate (Indeterminate / RX).
  3. Pathologic stage: HNSC I-IVB; LUAD/LUSC I-IIIB; THCA I-IVA. Stage IV
     NOS, IVC (distant metastasis at diagnosis), stage 0 and unknown are
     excluded.
  4. Recurrences with no event date (LUAD/LUSC: all typed "Unknown", from
     the post-initial-treatment form) are kept with the form's follow-up
     date as an upper-bound event time and cohort == "undated_recurrence";
     they are excluded from the primary analysis and included in a
     sensitivity analysis. Recurrences with no date at all are excluded.
  5. Landmark at 90 days after diagnosis (GDC index date = diagnosis),
     matching the MSK-CHORD grace period: patients with an event or end of
     follow-up before day 90 are excluded. (No left truncation: TCGA
     enrolled at diagnosis.)

Endpoint (days from diagnosis): first follow-up record with
progression_or_recurrence == "Yes" (days_to_recurrence, else
days_to_progression), typed Locoregional / Distant / Unknown by GDC
(THCA "Biochemical" -> site unknown).
If locoregional and distant recurrence are recorded on the same first day,
the event is classed as distant (flag synchronous_loco_and_distant), the
same convention as the MSK-CHORD site rule.
Competing event: death without recurrence. Censoring: last follow-up.

Adjuvant radiotherapy (`adj_rt`: yes / no / unknown; includes I-131 for
thyroid) is resolved against the recurrence date, because some radiotherapy
records are salvage treatment given after recurrence; the older
`radiotherapy` flag (any record) is kept for description only.

Outputs: data/derived/tcga_cohorts.csv, tables/07_tcga_flow.csv
"""
import pathlib
import numpy as np, pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
NA = ["'--", "--"]
LANDMARK = 90
ID = "cases.submitter_id"
TYPE = "follow_ups.progression_or_recurrence_type"
PROJECTS = {  # project: (label, allowed pathologic stages)
    "hnsc": ("Head & neck", ["Stage I", "Stage II", "Stage III", "Stage IVA", "Stage IVB"]),
    "luad": ("NSCLC (TCGA)", ["Stage I", "Stage IA", "Stage IB", "Stage II", "Stage IIA", "Stage IIB",
                              "Stage III", "Stage IIIA", "Stage IIIB"]),
    "lusc": ("NSCLC (TCGA)", ["Stage I", "Stage IA", "Stage IB", "Stage II", "Stage IIA", "Stage IIB",
                              "Stage III", "Stage IIIA", "Stage IIIB"]),
    "thca": ("Thyroid", ["Stage I", "Stage II", "Stage III", "Stage IVA"]),
}
MARGIN_MAP = {"Uninvolved": "negative", "Involved": "positive", "Indeterminate": "indeterminate",
              "R0": "negative", "R1": "positive", "R2": "positive", "RX": "indeterminate"}


def build(proj):
    label, stages = PROJECTS[proj]
    G = ROOT / "data" / "raw" / f"gdc_tcga_{proj}"
    cl = pd.read_csv(G / "clinical.tsv", sep="\t", na_values=NA, low_memory=False)
    fu = pd.read_csv(G / "follow_up.tsv", sep="\t", na_values=NA, low_memory=False)
    pdt = pd.read_csv(G / "pathology_detail.tsv", sep="\t", na_values=NA, low_memory=False)
    flow = []
    first = lambda df, col: df.groupby(ID)[col].first() if col in df else pd.Series(dtype=object)
    c = pd.DataFrame(index=sorted(cl[ID].unique()))
    flow.append(dict(project=proj, step=f"1 TCGA-{proj.upper()} cases", n=len(c)))
    c["age"] = first(cl, "demographic.age_at_index")
    c["sex"] = first(cl, "demographic.sex_at_birth")
    c["stage_path"] = first(cl, "diagnoses.ajcc_pathologic_stage")
    c["pT"] = first(cl, "diagnoses.ajcc_pathologic_t"); c["pN"] = first(cl, "diagnoses.ajcc_pathologic_n")
    c["icd10"] = first(cl, "diagnoses.icd_10_code")
    c["histology"] = first(cl, "diagnoses.primary_diagnosis")
    c["days_to_death"] = cl.groupby(ID)["demographic.days_to_death"].max()
    c["days_to_last_fu"] = pd.concat([cl.groupby(ID)["diagnoses.days_to_last_follow_up"].max(),
                                     fu.groupby(ID)["follow_ups.days_to_follow_up"].max()], axis=1).max(axis=1)
    if proj == "hnsc":
        raw = pdt.dropna(subset=["pathology_details.margin_status"]).groupby(ID)["pathology_details.margin_status"].first()
    else:
        raw = cl.dropna(subset=["diagnoses.residual_disease"]).groupby(ID)["diagnoses.residual_disease"].first()
    c["margin_raw"] = raw
    c["margin"] = c.margin_raw.map(MARGIN_MAP)
    if "pathology_details.extranodal_extension" in pdt:
        c["ENE"] = pdt.dropna(subset=["pathology_details.extranodal_extension"]).groupby(ID)["pathology_details.extranodal_extension"].first()
    c["nodes_positive"] = pdt.groupby(ID)["pathology_details.lymph_nodes_positive"].max()
    if proj == "hnsc":
        cb = pd.read_csv(ROOT / "data" / "raw" / "hnsc_tcga" / "data_clinical_patient.txt",
                         sep="\t", comment="#", low_memory=False).set_index("PATIENT_ID")
        c["HPV_p16"] = cb.HPV_STATUS_P16.reindex(c.index)
        c["HPV_ISH"] = cb.HPV_STATUS_ISH.reindex(c.index)
        code = c.icd10.astype(str).str[:3]
        c["subsite"] = np.select([code.isin(["C00", "C02", "C03", "C04", "C05", "C06"]),
                                  code.isin(["C01", "C09", "C10"]), code.eq("C32"),
                                  code.isin(["C12", "C13"])],
                                 ["oral cavity", "oropharynx", "larynx", "hypopharynx"], "other")
    rt = cl[cl["treatments.treatment_type"].astype(str).str.contains("Radiation") &
            cl["treatments.treatment_or_therapy"].eq("yes")]
    c["radiotherapy"] = c.index.isin(rt[ID].unique())      # any record (incl. salvage); descriptive only
    rt_all = cl[cl["treatments.treatment_type"].astype(str).str.contains("Radiation|I-131") &
                cl["treatments.treatment_or_therapy"].eq("yes")]
    ch = cl[cl["treatments.treatment_type"].isin(["Chemotherapy", "Pharmaceutical Therapy, NOS"]) &
            cl["treatments.treatment_or_therapy"].eq("yes")]
    c["chemotherapy"] = c.index.isin(ch[ID].unique())

    # events: all records at the first event time
    ev = fu[fu["follow_ups.progression_or_recurrence"].eq("Yes")].copy()
    ev["t"] = ev["follow_ups.days_to_recurrence"].fillna(ev["follow_ups.days_to_progression"])
    ev = ev.dropna(subset=["t"])
    ev = ev[ev.t.eq(ev.groupby(ID).t.transform("min"))]
    agg = ev.groupby(ID).agg(t=("t", "first"),
                             any_distant=(TYPE, lambda x: (x == "Distant").any()),
                             any_loco=(TYPE, lambda x: (x == "Locoregional").any()),
                             site=("follow_ups.progression_or_recurrence_anatomic_site",
                                   lambda x: ";".join(sorted(set(x.dropna().astype(str))))))
    c["rec_day"] = agg.t
    # Same-day locoregional + distant -> distant (as in the MSK-CHORD site rule); flagged.
    c["rec_type"] = pd.Series(np.select([agg.any_distant, agg.any_loco], ["distant", "locoregional"],
                                        "site unknown"), index=agg.index)
    c["synchronous_loco_and_distant"] = ((agg.any_distant & agg.any_loco).reindex(c.index)
                                         .astype("boolean").fillna(False).astype(bool))
    c["rec_anatomic_site"] = agg.site
    # ADJUVANT radiotherapy (incl. radioiodine for thyroid), resolved against recurrence:
    #   yes     a record starting 0-180 d after diagnosis and before any recurrence,
    #           or intent "Adjuvant" with no start day
    #   no      no radiotherapy record, or all records start > 180 d or after recurrence
    #   unknown records without a start day and without an adjuvant intent
    r = rt_all.merge(c[["rec_day"]], left_on=ID, right_index=True, how="inner")
    st = r["treatments.days_to_treatment_start"]
    before_rec = r.rec_day.isna() | (st < r.rec_day)
    yes_rec = (st.between(0, 180) & before_rec) | (st.isna() & r["treatments.treatment_intent_type"].eq("Adjuvant"))
    unk_rec = st.isna() & ~r["treatments.treatment_intent_type"].eq("Adjuvant")
    yes_ids = set(r.loc[yes_rec, ID]); unk_ids = set(r.loc[unk_rec, ID]) - yes_ids
    c["adj_rt"] = np.where(c.index.isin(list(yes_ids)), "yes",
                           np.where(c.index.isin(list(unk_ids)), "unknown", "no"))
    c["rec_without_date"] = c.index.isin(fu[fu["follow_ups.progression_or_recurrence"].eq("Yes")][ID]) & c.rec_day.isna()
    # Undated recurrences (all typed "Unknown", post-initial-treatment form): use that
    # record's days_to_follow_up as an upper-bound event time; flagged, sensitivity only.
    und = fu[fu["follow_ups.progression_or_recurrence"].eq("Yes") & fu[ID].isin(c.index[c.rec_without_date])]
    imp = und.groupby(ID)["follow_ups.days_to_follow_up"].min()
    c["rec_date_imputed"] = c.rec_without_date & c.index.isin(imp.dropna().index)
    c.loc[c.rec_date_imputed, "rec_day"] = imp
    c.loc[c.rec_date_imputed, "rec_type"] = "site unknown"

    c = c[c.margin.notna()]
    flow.append(dict(project=proj, step="2 resected (margin / R status recorded)", n=len(c)))
    c = c[c.stage_path.isin(stages)]
    flow.append(dict(project=proj, step="3 eligible pathologic stage", n=len(c)))
    n_nodate = int((c.rec_without_date & ~c.rec_date_imputed).sum())
    c = c[~(c.rec_without_date & ~c.rec_date_imputed)]
    flow.append(dict(project=proj, step="   excluded: recurrence without any date", n=n_nodate))
    dead = c.days_to_death.notna()
    c["time"] = np.where(c.rec_day.notna(), c.rec_day, np.where(dead, c.days_to_death, c.days_to_last_fu))
    c["event"] = np.where(c.rec_day.notna(), "recurrence", np.where(dead, "death", "censored"))
    c["rec_site"] = np.where(c.event.eq("recurrence"), c.rec_type, np.nan)
    c = c[c.time.notna()]
    before = c.time <= LANDMARK
    flow.append(dict(project=proj, step="   excluded: event or end of follow-up before day 90", n=int(before.sum())))
    c = c[~before].copy()
    flow.append(dict(project=proj, step="4 analysis cohort incl. undated recurrences (sensitivity)", n=len(c)))
    flow.append(dict(project=proj, step="   of which undated recurrence, time = form date (sensitivity only)",
                     n=int(c.rec_date_imputed.sum())))
    flow.append(dict(project=proj, step="5 PRIMARY ANALYSIS cohort (undated recurrences excluded)",
                     n=int((~c.rec_date_imputed).sum())))
    c["project"] = proj.upper(); c["entry"] = LANDMARK
    c["cancer"] = label
    c["cohort"] = np.where(c.rec_date_imputed, "undated_recurrence", "inception")
    c["stage"] = c.stage_path.str.replace("Stage ", "").str.rstrip("ABC")
    for col in ("time", "entry"):
        c[col + "_months"] = c[col] / 30.4375
    return c, flow


out, flows = [], []
for proj in PROJECTS:
    c, f = build(proj)
    out.append(c); flows += f
    pc = c[c.cohort.eq("inception")]
    print(f"== {proj}: primary n={len(pc)}", pc.event.value_counts().to_dict(), pc.rec_site.value_counts().to_dict(),
          "| undated (sensitivity):", int(c.rec_date_imputed.sum()),
          "| median FU censored (mo):", round(pc.time_months[pc.event.eq("censored")].median(), 1))
allc = pd.concat(out)
(ROOT / "data" / "derived").mkdir(parents=True, exist_ok=True)
allc.to_csv(ROOT / "data" / "derived" / "tcga_cohorts.csv", index_label="PATIENT_ID")
fl = pd.DataFrame(flows); fl.to_csv(ROOT / "tables" / "07_tcga_flow.csv", index=False)
print(fl.to_string(index=False))
pa = allc[allc.cohort.eq("inception")]
print(pd.crosstab([pa.project, pa.margin], pa.rec_site.fillna("none")))
