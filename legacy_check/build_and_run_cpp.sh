#!/usr/bin/env bash
# Rebuilds and runs the ORIGINAL 2023 C++ code (legacy_check/original_cpp/)
# with minimal, documented edits, to produce the reference outputs used by
# scripts 02 and 03. Requires g++. Runtime ~5 min on one core.
set -euo pipefail
cd "$(dirname "$0")"
ORIG=original_cpp

# 1) Fixation harness: the Moran block of the non-spatial initiation loop is
#    copied VERBATIM (lines 117-204) and run from a single Type 1 cell.
sed -n "117,204p" $ORIG/Non_Spatial_Structure_Recurrence.cpp > moran_block_verbatim.inc
g++ -O2 -o fix fixation_harness.cpp
: > cpp_fixation_output.txt
for r in 1.0 0.9 0.75; do ./fix 20 $r 20000 | tee -a cpp_fixation_output.txt; done

# 2) Non-spatial recurrence (Figure 3 code). Edits: tCYCLE 1000 -> 300;
#    log10(u1) sweep -5..-2 step 0.3 -> -4..-2 step 1; fixed seed.
sed -e 's/#define tCYCLE 1000/#define tCYCLE 300/' \
    -e 's/for(po=-5;po<-1.9;po+=0.3){/for(po=-4;po<-1.9;po+=1.0){/' \
    -e 's/std::random_device rnd;/std::random_device rnd_unused; unsigned long long rnd_seed = 20232ULL;/' \
    -e 's/std::mt19937_64 mt(rnd());/std::mt19937_64 mt(rnd_seed);/' \
    $ORIG/Non_Spatial_Structure_Recurrence.cpp > nonspatial_recurrence_cpp.cpp
g++ -O2 -o nsrec nonspatial_recurrence_cpp.cpp
./nsrec        # writes u1_4pmodel1k.dat, pars_u1_4pmodel1k.dat

# 3) Spatial clinical fitting (Figure 6 / Table 1 code). Edits: parameters
#    fixed to the Table 1 OSCC row; one trial; SRUN 25 -> 1000 (databox
#    enlarged accordingly); fixed seed; output file names.
sed -e "s/#define SRUN 25/#define SRUN 1000/" \
    -e 's/double databox\[100\];/double databox[2000];/' \
    -e 's/for(a=0;a<100;a++){/for(a=0;a<2000;a++){/' \
    -e 's/for(trial=0;trial<200;trial++){/for(trial=0;trial<1;trial++){/' \
    -e 's/"4pmodel_sp_fit_OSCC.dat"/"cpp_spatial_accept.dat"/' \
    -e 's/"pars_4pmodel_sp_fit_OSCC.dat"/"cpp_spatial_OSCC_draws.dat"/' \
    -e 's|u3=pow(10.0,po3); // mutation rate from Type S-1 to Type S|u3=pow(10.0,po3);\n        /* PARITY OVERRIDE: Table 1 OSCC row */ r1=0.901; r2=0.990; d=3.700; d3=d; r3=8.090; u1=pow(10.0,-2.721); u2=pow(10.0,-2.602); u3=pow(10.0,-3.640);|' \
    -e 's/std::random_device rnd;/std::random_device rnd_unused; unsigned long long rnd_seed = 20231ULL;/' \
    -e 's/std::mt19937_64 mt(rnd());/std::mt19937_64 mt(rnd_seed);/' \
    $ORIG/Spatial_Structure_Clinical_Fitting.cpp > spatial_fit_cpp_parity.cpp
g++ -O2 -o spp spatial_fit_cpp_parity.cpp
time ./spp     # writes cpp_spatial_OSCC_draws.dat (header + 1000 rows)
rm -f fix nsrec spp
