#!/usr/bin/env bash
# Phase 0: port, validation and parity of the 2023 recurrence model.
# Total runtime ~26 min on 2 cores. SKIP_PHASE0=1 runs only Phase 2a (~1 min). Set SKIP_CPP=1 to reuse the C++
# reference outputs already in legacy_check/ (they are seeded and
# reproduce byte-for-byte).
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p tables figures
bash scripts/00_unpack_bundled_outputs.sh
if [[ "${SKIP_PHASE0:-0}" != "1" ]]; then
if [[ "${SKIP_CPP:-0}" != "1" ]]; then
  bash legacy_check/build_and_run_cpp.sh
fi
python3 scripts/01_validate_engine.py
python3 scripts/02_parity_nonspatial_cpp.py
python3 scripts/03_parity_spatial_oscc.py
python3 scripts/04_benchmark.py
fi
# Phase 2a: clinical cohorts (GDC TCGA clinical files must be in data/raw/gdc_tcga_{hnsc,luad,lusc,thca}/, see README)
bash scripts/05_download_public_data.sh
python3 scripts/06_build_chord_cohort.py
python3 scripts/07_build_tcga_cohorts.py
python3 scripts/08_competing_risks_descriptive.py
python3 scripts/09_nsclc_intrathoracic_calibration.py
# Phase 1: model upgrades (~15 min on 2 cores); SKIP_PHASE1=1 to skip
if [[ "${SKIP_PHASE1:-0}" != "1" ]]; then
python3 scripts/10_validate_model2.py
python3 scripts/11_benchmark_model2.py
python3 scripts/12_mechanism_demo.py
fi
# Phase 3 pilot (~45 min on 2 cores; the field grid is cached in data/derived/field_grid)
if [[ "${SKIP_PHASE3:-0}" != "1" ]]; then
while python3 scripts/13_pilot_field_grid.py 500 | grep -q "simulated [1-9]"; do :; done
python3 scripts/14_validate_residual_and_likelihood.py
rm -f tables/15_synthetic_*; python3 scripts/15_synthetic_identifiability.py 0,1 --pilot   # pilot grid (documents the failure)
python3 scripts/16_field_precision_check.py
# Round 2: needs the cluster grid in data/derived/field_grid_hp (see cluster/README.md)
if python3 cluster/check_grid.py data/derived/field_grid_hp | grep -q "present 120/120; problems 0"; then
  python3 scripts/15_synthetic_identifiability.py 0,1,2
  python3 scripts/15_synthetic_identifiability.py 0,1,2 --truthB
  python3 scripts/17_fit_tcga_hnsc.py
  # Round 3: calibration replicates come from the cluster (tables/calibration/rep_*.json);
  # to regenerate: for i in $(seq 0 199); do python3 scripts/18_calibration_bootstrap.py --rep $i; done
  python3 scripts/19_calibration_summary.py
  python3 scripts/20_calibrated_results_figure.py
fi
# Rounds 5-7: covariate models (each fit 8-15 min on 2 cores). Need the 396-point grid
# for NSCLC/thyroid (cluster round 4) and data/derived/hancock_cohort.csv (HANCOCK, user-provided).
if [[ "${SKIP_ROUND5:-0}" != "1" ]]; then
  for m in B C; do python3 scripts/21_fit_covariate_models.py --cancer hnsc --model $m; done
  for c in nsclc thca; do for m in A B; do python3 scripts/21_fit_covariate_models.py --cancer $c --model $m; done; done
  # model C calibration replicates come from the cluster (tables/calibration_hnsc_C/rep_*.json; script 22)
  python3 scripts/25_calibration_summary_X.py --cancer hnsc --model C
  [[ -f data/raw/hancock/clinical_data.json && ! -f data/derived/hancock_cohort.csv ]] && python3 scripts/23_build_hancock_cohort.py
  if [[ -f data/derived/hancock_cohort.csv ]]; then
    python3 scripts/24_validate_hancock.py
    python3 scripts/26_hancock_margin_distance.py
  fi
fi
fi

# Manuscript figures and supplementary tables (need the outputs above)
python3 scripts/27_manuscript_figures.py
python3 scripts/28_supplementary_tables.py
echo "Done. Outputs: tables/, figures/ and manuscript/ (figures and supplementary tables)"
