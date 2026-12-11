#!/usr/bin/env bash
# 05 - Download public clinical data from the cBioPortal datahub (GitHub LFS).
#   MSK-CHORD (Jee et al., Nature 2024; CC BY-NC-ND 4.0)  -> data/raw/msk_chord_2024/
#   TCGA HNSC legacy clinical (cBioPortal hnsc_tcga)        -> data/raw/hnsc_tcga/
# Raw files are not redistributed in the deliverable zip; rerun this script.
set -euo pipefail
cd "$(dirname "$0")/.."
B=https://media.githubusercontent.com/media/cBioPortal/datahub/master/public
get () { mkdir -p "data/raw/$1"; for f in "${@:2}"; do
  [[ -s "data/raw/$1/$f" ]] || curl -sfL --retry 3 -o "data/raw/$1/$f" "$B/$1/$f"; echo "$1/$f $(wc -c < data/raw/$1/$f)"; done; }
get msk_chord_2024 data_clinical_patient.txt data_clinical_sample.txt \
  data_timeline_diagnosis.txt data_timeline_surgery.txt data_timeline_progression.txt \
  data_timeline_tumor_sites.txt data_timeline_cancer_presence.txt data_timeline_radiation.txt \
  data_timeline_treatment.txt data_timeline_specimen.txt data_timeline_specimen_surgery.txt
get hnsc_tcga data_clinical_patient.txt data_clinical_sample.txt
