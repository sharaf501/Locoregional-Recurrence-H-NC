# Data

No patient-level data are distributed with this repository. Place the files below before running the
cohort-building scripts. `.gitignore` keeps them out of version control.

| Dataset | Used by | How to obtain | Destination |
|---|---|---|---|
| TCGA clinical TSVs (HNSC, LUAD, LUSC, THCA) | `scripts/07_build_tcga_cohorts.py` | [GDC portal](https://portal.gdc.cancer.gov/): project page, Clinical download, TSV (`clinical.tsv`, `follow_up.tsv`, `pathology_detail.tsv`) | `data/raw/gdc_tcga_<hnsc\|luad\|lusc\|thca>/` |
| HANCOCK structured data | `scripts/23_build_hancock_cohort.py` | [hancock.research.fau.eu](https://hancock.research.fau.eu/): full release `StructuredData.zip` (the challenge version lacks outcomes) | `data/raw/hancock/clinical_data.json`, `pathological_data.json` |
| MSK-CHORD and cBioPortal TCGA-HNSC | `scripts/06_build_chord_cohort.py` | `bash scripts/05_download_public_data.sh` (cBioPortal datahub; MSK-CHORD is CC BY-NC-ND 4.0) | `data/raw/msk_chord_2024/`, `data/raw/hnsc_tcga/` |

Check each dataset's terms before sharing any derived patient-level file.

Included simulation outputs (no patient data), zipped in `bundled/` and unpacked here by `scripts/00_unpack_bundled_outputs.sh`:

- `derived/field_grid_hp/`: field-survival curves for 396 grid points (doubling time x log10 mu3 x excision radius), 1,000 fields each.
- `derived/field_grid/`: 60-field pilot grid.
- `oscc_quantiles_from_2023_code.csv`: clinical quantiles hard-coded in the 2023 code (parity checks).
