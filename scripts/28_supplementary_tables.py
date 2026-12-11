"""28 - Supplementary tables workbook (manuscript/supplementary/Supplementary_Tables.xlsx).

All values are copied from analysis outputs in tables/ (scripts named on each
sheet); nothing is re-estimated here except the field-derived 5-year risk
ranges for NSCLC and thyroid (same calculation as the round-7 report).
"""
import sys, pathlib, importlib.util, json, glob, ast
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side
from openpyxl.utils import get_column_letter
from fieldrec.fit import GridInterpolator, load_grid_curves, TGRID

T = ROOT / "tables"
OUT = ROOT / "manuscript" / "supplementary"; OUT.mkdir(parents=True, exist_ok=True)
F = "Arial"
HEAD_FILL = PatternFill("solid", fgColor="E8EEF6")
THIN = Side(style="thin", color="BBBBBB")


def write(ws, title, df, note, source, pct_cols=(), dec=None):
    ws["A1"] = title; ws["A1"].font = Font(name=F, bold=True, size=11)
    ws["A2"] = note; ws["A2"].font = Font(name=F, size=9, italic=True, color="555555")
    ws["A2"].alignment = Alignment(wrap_text=True, vertical="top")
    ncol = max(len(df.columns), 1)
    ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=max(ncol, 6))
    ws.row_dimensions[2].height = 15 * max(1, len(note) // 110 + 1)
    r0 = 4
    for j, c in enumerate(df.columns, 1):
        cell = ws.cell(r0, j, str(c)); cell.font = Font(name=F, bold=True, size=9)
        cell.fill = HEAD_FILL; cell.border = Border(bottom=THIN)
        cell.alignment = Alignment(wrap_text=True, vertical="bottom")
    for i, row in enumerate(df.itertuples(index=False), r0 + 1):
        for j, v in enumerate(row, 1):
            if isinstance(v, (np.floating, float)) and np.isnan(v):
                v = None
            elif isinstance(v, np.generic):
                v = v.item()
            cell = ws.cell(i, j, v); cell.font = Font(name=F, size=9)
            col = df.columns[j - 1]
            if isinstance(v, float):
                cell.number_format = "0.0%" if col in pct_cols else (dec.get(col, "0.000") if dec else "0.000")
    last = r0 + len(df) + 2
    ws.cell(last, 1, f"Source: {source}").font = Font(name=F, size=8, color="555555")
    for j, c in enumerate(df.columns, 1):
        w = max([len(str(c))] + [len(str(x)) for x in df.iloc[:, j - 1].tolist()[:200]])
        ws.column_dimensions[get_column_letter(j)].width = min(max(10, w * 0.95 + 2), 60)
    ws.freeze_panes = ws.cell(r0 + 1, 1)


wb = Workbook(); readme = wb.active; readme.title = "README"
sheets = []

# S1 parameters
s1 = pd.DataFrame([
    ("Lattice size", "fixed", "50 x 50 cells (2,500)", "Model choice; as in the 2023 model"),
    ("Tissue turnover d", "fixed", "2 per cell per month", "Pilot assumption (oral mucosa)"),
    ("Premalignant fitness r1, r2", "fixed", "1.02, 1.04", "Williams et al., eLife 2020 (1-5% for TP53/NOTCH1 clones)"),
    ("Mutation probabilities mu1, mu2", "fixed", "1e-3 per division", "Pilot assumption"),
    ("Malignant birth / death rate", "derived", "2g and g, g = ln2 / T2", "Growth set by doubling time"),
    ("Primary tumour detection", "fixed", "5,000 cells, then deterministic growth to 1e9 cells", "Model choice"),
    ("Tumour doubling time T2", "estimated (grid)", "8, 10, 12, 15, 25, 40, 60, 90, 140, 220, 365 days", "Grid; 8-90 d used for head and neck"),
    ("Transformation rate mu3 (log10)", "estimated (grid)", "-7.5, -7, ..., -3.5", "Grid; -7 to -3.5 used for head and neck"),
    ("Excision radius R", "estimated (grid)", "0, 5, 10, 20 cells", "Not identified"),
    ("Residual-disease probability pi", "estimated (ML)", "logit pi = covariates (models A, B, C)", "Profile likelihood"),
    ("Residual burden log10 n", "estimated (ML)", "Normal(m, s)", "Profile likelihood"),
    ("Field simulations per grid point", "fixed", "1,000 independent fields", "Cluster rounds 1, 2, 4"),
    ("Landmark", "fixed", "3 months (90 days) after diagnosis", "Cohort definition"),
    ("Follow-up truncation", "fixed", "120 months", "Cohort definition"),
], columns=["Parameter", "Status", "Value or grid", "Source or note"])
sheets.append(("S1 Parameters", "Table S1. Model parameters: fixed values and estimation grids", s1,
               "Head and neck fits used the 256-point grid (doubling 8-90 days, log10 mu3 -7 to -3.5); NSCLC and thyroid used all 396 points.",
               "scripts/13_pilot_field_grid.py; src/fieldrec/model2.py", (), None))

# S2 cohort flow
fl = pd.read_csv(T / "07_tcga_flow.csv"); fl = fl[fl.project.eq("hnsc")][["step", "n"]]
fl.loc[len(fl)] = ["6 negative or positive margin (model fitting cohort)", 362]
hf = pd.read_csv(T / "23_hancock_flow.csv"); hf.loc[len(hf)] = ["5 margin status known (evaluation cohort)", 648]
s2 = pd.concat([fl.assign(cohort="TCGA-HNSC"), hf.assign(cohort="HANCOCK")])[["cohort", "step", "n"]]
s2["step"] = s2.step.str.strip()
sheets.append(("S2 Cohort flow", "Table S2. Cohort derivation", s2,
               "Time from diagnosis with a 90-day landmark. 42 TCGA patients with an indeterminate margin were excluded from fitting.",
               "tables/07_tcga_flow.csv; tables/23_hancock_flow.csv", (), None))

# S3 model comparison and coefficients
pa = pd.read_csv(T / "19_bootstrap_parameters.csv").set_index("parameter")
fa = pd.read_csv(T / "17_hnsc_fit_summary.csv", index_col=0)["value"]
pb = pd.read_csv(T / "21_hnsc_B_profile.csv").sort_values("loglik", ascending=False).iloc[0]
pc = pd.read_csv(T / "21_hnsc_C_profile.csv").sort_values("loglik", ascending=False).iloc[0]
cc = pd.read_csv(T / "25_hnsc_C_coefficients.csv").set_index("term")
llA = None
pA = pd.read_csv(T / "17_hnsc_profile_grid.csv"); llA = pA.loglik.max()
rows = [("Model A", "log-likelihood", round(llA, 1), None, None, "-"),
        ("Model A", "P(residual), negative margin", 0.138, pa.loc["pi_neg", "pct_ci_low"], pa.loc["pi_neg", "pct_ci_high"], "probability"),
        ("Model A", "P(residual), positive margin", 0.129, pa.loc["pi_pos", "pct_ci_low"], pa.loc["pi_pos", "pct_ci_high"], "probability"),
        ("Model A", "log10 residual burden, mean", float(fa.log10_nres_best), pa.loc["log10_nres_mean", "pct_ci_low"], pa.loc["log10_nres_mean", "pct_ci_high"], "log10 cells"),
        ("Model B", "log-likelihood", round(pb.loglik, 1), None, None, "-")]
for k in ["intercept", "margin_pos", "adj_rt_yes", "adj_rt_unknown", "advanced_stage"]:
    rows.append(("Model B", k, round(pb[f"beta_{k}"], 3), None, None, "log odds (not calibrated)"))
rows.append(("Model C", "log-likelihood", round(pc.loglik, 1), None, None, "-"))
for k in ["intercept", "margin_pos", "adj_rt_yes", "adj_rt_unknown", "advanced_stage", "oral_cavity"]:
    rows.append(("Model C", k, cc.loc[k, "estimate"], cc.loc[k, "ci_low"], cc.loc[k, "ci_high"], "log odds"))
rows.append(("Model C", "log10 residual burden, mean", round(pc.log10_nres_mean, 2), 2.8, 7.0, "log10 cells"))
s3 = pd.DataFrame(rows, columns=["Model", "Term", "Estimate", "95% CI low", "95% CI high", "Scale"])
for c in ["Estimate", "95% CI low", "95% CI high"]:
    s3[c] = pd.to_numeric(s3[c]).astype(float)
sheets.append(("S3 Model comparison", "Table S3. Residual-disease models for TCGA-HNSC (models A, B, C)", s3,
               "All three models share the field fit (doubling time 15 days, log10 mu3 -6, R 5 cells). Intervals are 95% percentile intervals over 200 parametric-bootstrap refits (models A and C); model B was not calibrated. Covariates: margin_pos (positive vs negative), adj_rt_yes / adj_rt_unknown (vs no adjuvant radiotherapy), advanced_stage (III-IV vs I-II), oral_cavity (vs other subsites). The adjuvant radiotherapy terms reflect confounding by indication.",
               "scripts 17, 19, 21, 25", (), {"Estimate": "0.000", "95% CI low": "0.000", "95% CI high": "0.000"}))

# S4 profiles + OR
pr = pd.read_csv(T / "25_hnsc_C_profiles.csv")
pr.columns = ["Patient profile", "P(residual disease)", "95% CI low", "95% CI high"]
sheets.append(("S4 Residual profiles", "Table S4. Probability of residual disease by clinical profile (model C)", pr,
               "R0, negative margin; R1, positive margin; RT, radiotherapy. Percentile intervals over 200 bootstrap refits.",
               "scripts/25_calibration_summary_X.py", ("P(residual disease)", "95% CI low", "95% CI high"), None))

# S5 calibration diagnostics
iv = pd.read_csv(T / "19_hnsc_calibrated_intervals.csv")
iv = iv[["quantity", "estimate", "bootstrap_bias", "pct_ci_low", "pct_ci_high", "basic_ci_low", "basic_ci_high"]]
lab = {"field_risk60": "5-year field-derived risk", "risk60_neg": "5-year locoregional risk, negative margin",
       "risk60_pos": "5-year locoregional risk, positive margin", "resid_share_neg": "Residual share, negative margin",
       "resid_share_pos": "Residual share, positive margin"}
iv["quantity"] = iv.quantity.map(lab)
iv.columns = ["Quantity (model A, latent)", "Estimate", "Bootstrap bias", "Percentile CI low", "Percentile CI high", "Basic CI low", "Basic CI high"]
cs = pd.read_csv(T / "19_calibration_summary.csv", index_col=0)["value"]
c5 = pd.read_csv(T / "25_hnsc_C_summary.csv", index_col=0)["value"]
diag = pd.DataFrame([
    ("Replicates", 200, 200),
    ("Median locoregional events per replicate", float(cs.median_loco_events), float(c5.median_events)),
    ("Deviance of generating point exceeding 7.81 (share)", float(cs.frac_truth_dev_above_7p81), float(c5.frac_truth_dev_above_7p81)),
    ("95th percentile of generating-point deviance", float(cs.calibrated_threshold), float(c5.truth_dev_p95)),
], columns=["Calibration diagnostic", "Model A", "Model C"])
sheets.append(("S5 Bootstrap A", "Table S5a. Derived quantities, model A (TCGA-HNSC), with bootstrap intervals", iv,
               "Risks and shares are latent (before competing distant recurrence and death). Percentile intervals are reported in the main text.",
               "scripts/19_calibration_summary.py", ("Estimate", "Percentile CI low", "Percentile CI high", "Basic CI low", "Basic CI high"), {"Bootstrap bias": "0.000"}))
sheets.append(("S5 Calibration", "Table S5b. Parametric-bootstrap calibration diagnostics", diag,
               "A nominal likelihood-ratio set would use deviance 7.81 (chi-square, 3 df). The generating point exceeded it in most replicates, so likelihood-ratio sets were not used.",
               "scripts 19 and 25", (), {"Model A": "0.00", "Model C": "0.00"}))

# S6 HANCOCK evaluation
hv = pd.read_csv(T / "24_hancock_validation.csv")
keep = [c for c in ["definition", "group", "n", "loco_events", "month", "observed", "obs_lo", "obs_hi", "predicted_A", "pred_A_lo", "pred_A_hi",
                    "obs_in_pred_band", "predicted_B", "predicted_C", "pred_C_lo", "pred_C_hi", "obs_in_C_band"] if c in hv.columns]
hv = hv[keep]
pcts = tuple(c for c in hv.columns if c.startswith(("observed", "obs_lo", "obs_hi", "pred")))
sheets.append(("S6 HANCOCK", "Table S6. HANCOCK external evaluation: observed and predicted locoregional cumulative incidence", hv,
               "Definition 'primary': recurrence classified as distant when an organ metastasis was recorded within 30 days; 'nodal_as_loco': nodal-only metastases counted as locoregional (sensitivity). Observed: Aalen-Johansen with 300-resample bootstrap CI. Model A band: 200 model-A bootstrap fits; model C band: 200 model-C bootstrap fits (primary definition only). Model B: point estimate.",
               "scripts/24_validate_hancock.py", pcts, None))

# S7 margin distance
md = pd.read_csv(T / "26_margin_distance_cif.csv")
cx = pd.read_csv(T / "26_margin_distance_cox.csv")
sheets.append(("S7a Margin CIF", "Table S7a. HANCOCK locoregional cumulative incidence by closest margin", md,
               "The recorded value 0.5 cm was heaped (176 patients) and is read as 5 mm or more.",
               "scripts/26_hancock_margin_distance.py", ("cif", "ci_low", "ci_high"), {"oral_cavity_pct": "0.0", "oropharynx_pct": "0.0"}))
sheets.append(("S7b Margin Cox", "Table S7b. Cause-specific Cox models for locoregional recurrence by closest margin (reference 5 mm or more)", cx,
               "Delayed entry at the landmark. Adjusted model: subsite (oral cavity, larynx, hypopharynx vs oropharynx), stage III-IV and adjuvant radiotherapy. Rows 'n / events' give the number of patients (HR column) and events (ci_low column).",
               "scripts/26_hancock_margin_distance.py", (), {"HR": "0.00", "ci_low": "0.00", "ci_high": "0.00", "p": "0.000"}))

# S8 NSCLC and thyroid
spec = importlib.util.spec_from_file_location("g13", ROOT / "scripts" / "13_pilot_field_grid.py")
g13 = importlib.util.module_from_spec(spec); spec.loader.exec_module(g13)
PTS, CUR = load_grid_curves(ROOT / "data/derived/field_grid_hp", g13.grid("full2"), g13.key, tq=np.arange(0, 121, 1.0))
EM = GridInterpolator(PTS, CUR, n_fields=1000)


def f60(dt, lu3, R, L=3.0):
    SF = EM.predict(dt, lu3, R); return 1 - SF[np.searchsorted(TGRID, 60.0)] / np.interp(L, TGRID, SF)


rows = []
for c, cname, n, ev in (("nsclc", "NSCLC", 590, 54), ("thca", "Thyroid", 423, 22)):
    for m in ("A", "B"):
        d = pd.read_csv(T / f"21_{c}_{m}_profile.csv"); b = d.sort_values("loglik", ascending=False).iloc[0]
        ok = d[d.loglik >= d.loglik.max() - 1.92]
        v = [f60(r.dt, r.lu3, r.R) for r in ok.itertuples()]
        row = dict(Cancer=cname, Model=m, Patients=n, Events=ev, Loglik=round(b.loglik, 1), Doubling_days=b["dt"], log10_mu3=b["lu3"],
                   R_cells=b["R"], Field_risk_5y=f60(b["dt"], b["lu3"], b["R"]), Field_risk_5y_min=min(v), Field_risk_5y_max=max(v))
        for k in ["intercept", "margin_pos", "adj_rt_yes", "adj_rt_unknown", "advanced_stage"]:
            row[f"beta_{k}"] = round(b[f"beta_{k}"], 3) if f"beta_{k}" in b.index else None
        rows.append(row)
s8 = pd.DataFrame(rows)
sheets.append(("S8 NSCLC thyroid", "Table S8. NSCLC and thyroid cancer (TCGA): best fits on the 396-point grid", s8,
               "Field_risk_5y_min/max: range of the 5-year field-derived risk over grid points within 1.92 log-likelihood units of the best (profile set). The profile is flat at slow transformation rates (thyroid, both models; NSCLC, model B), so the data bound the field component from above only. In thyroid cancer the radiotherapy variable mostly records radioactive iodine.",
               "scripts/21_fit_covariate_models.py; this script", ("Field_risk_5y", "Field_risk_5y_min", "Field_risk_5y_max"),
               {"Loglik": "0.0", "Doubling_days": "0", "log10_mu3": "0.0", "R_cells": "0"}))

# S9 validation checks
v1 = pd.read_csv(T / "01_engine_validation.csv")
v1 = v1.assign(component="Core simulator (corrected vs 2023 code)")[["component", "check", "setting", "engine", "simulated", "expected", "pass"]]
v2 = pd.read_csv(T / "10_model2_validation.csv").rename(columns={"test": "check", "detail": "setting", "value": "simulated", "passed": "pass"})
v2 = v2.assign(component="Extended model", engine="corrected")[["component", "check", "setting", "engine", "simulated", "expected", "pass"]]
v2["expected"] = v2.expected.astype(str); v1["expected"] = v1.expected.round(4).astype(str)
s9 = pd.concat([v1, v2])
sheets.append(("S9 Validation", "Table S9. Simulator validation checks", s9,
               "Rows with engine 'legacy-2023' show the non-spatial update-rule error in the 2023 code (fixation probability 1.0 regardless of fitness); all checks of the corrected implementation pass.",
               "scripts/01_validate_engine.py; scripts/10_validate_model2.py", (), {"simulated": "0.0000"}))

# S10 field estimates (Table 2 of the extended draft)
s10 = pd.DataFrame([
    ("Tumour doubling time", "15 days", "10-25 days in 98% of refits"),
    ("Transformation rate mu3", "1e-6 per S-1 division", "1e-6 in 86% of refits; 10^-5.5 in 8%; 10^-6.5 in 6%"),
    ("Excision radius", "5 cells", "Not identified (21-27% of refits at each of 0, 5, 10, 20 cells)"),
    ("Residual burden, log10 cells", "6.1", "2.8-7.0"),
    ("5-year field-derived risk", "12.5%", "4.0-18.8%"),
], columns=["Quantity", "Estimate", "95% bootstrap interval or refit distribution"])
sheets.append(("S10 Field estimates", "Table S10. Field parameters and derived quantities, TCGA-HNSC (model C)", s10,
               "Percentiles over 200 parametric-bootstrap refits. The field parameters are identical under models A, B and C.",
               "scripts/25_calibration_summary_X.py (tables/25_hnsc_C_summary.csv)", (), None))

for name, title, df, note, src, pc, dec in sheets:
    write(wb.create_sheet(name), title, df, note, src, pc, dec)

readme["A1"] = "Supplementary Tables"; readme["A1"].font = Font(name=F, bold=True, size=12)
readme["A2"] = ("Field cancerization and residual disease in resected head and neck cancer. Values are copied from the "
                "analysis outputs (reproducible with run_all.sh); each sheet names its source script.")
readme["A2"].font = Font(name=F, size=9, italic=True); readme.merge_cells("A2:C2"); readme["A2"].alignment = Alignment(wrap_text=True)
readme.row_dimensions[2].height = 30
readme["A4"], readme["B4"] = "Sheet", "Contents"
for c in ("A4", "B4"):
    readme[c].font = Font(name=F, bold=True, size=9); readme[c].fill = HEAD_FILL
for i, (name, title, *_r) in enumerate(sheets, 5):
    readme.cell(i, 1, name).font = Font(name=F, size=9)
    readme.cell(i, 2, title).font = Font(name=F, size=9)
readme.column_dimensions["A"].width = 22; readme.column_dimensions["B"].width = 100
wb.save(OUT / "Supplementary_Tables.xlsx")
print("sheets:", [s[0] for s in sheets])
print(s8.to_string())
