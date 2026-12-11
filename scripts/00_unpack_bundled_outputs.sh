#!/usr/bin/env bash
# 00 - Unpack the simulation outputs shipped with the repository (no patient data):
#   bundled/field_grids.zip          -> data/derived/field_grid_hp/ (396 points x 1,000 fields), data/derived/field_grid/ (pilot)
#   bundled/bootstrap_replicates.zip -> tables/calibration/ (model A) and tables/calibration_hnsc_C/ (model C), 200 replicates each
# They are zipped so the repository stays small in file count (the cluster runs took tens of CPU-hours).
set -euo pipefail
cd "$(dirname "$0")/.."
[[ -d data/derived/field_grid_hp ]] || python3 -c "import zipfile; zipfile.ZipFile('bundled/field_grids.zip').extractall('data/derived')"
[[ -d tables/calibration ]] || python3 -c "import zipfile; zipfile.ZipFile('bundled/bootstrap_replicates.zip').extractall('tables')"
echo "field grid points: $(ls data/derived/field_grid_hp | wc -l); bootstrap replicates: $(ls tables/calibration | wc -l) + $(ls tables/calibration_hnsc_C | wc -l)"
