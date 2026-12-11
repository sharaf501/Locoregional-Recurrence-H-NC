"""04 - Benchmark: CPU seconds per simulated patient (initiation -> recurrence)
and a projection of the compute needed for Phase 3 inference.

Reference: the original C++ took 240 s wall time for 1,000 OSCC patients
(single thread) in this environment (legacy_check/README.md).

Output: tables/04_benchmark.csv
"""
import sys, pathlib, time, os
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
import numba
from fieldrec import run_cohort

numba.set_num_threads(1)  # per-core figures
OSCC = dict(d=3.700, r1=0.901, r2=0.990, rS=8.090, dS=3.700,
            u1=10 ** -2.721, u2=10 ** -2.602, u3=10 ** -3.640)
run_cohort(4, OSCC, seed=1, SP=10)  # JIT warm-up

rows = []
for SP, n in ((50, 300), (100, 60)):
    t0 = time.perf_counter()
    r = run_cohort(n, OSCC, seed=5, SP=SP)
    dt = time.perf_counter() - t0
    rows.append(dict(model="spatial", lattice=f"{SP}x{SP}", N=SP * SP, n_patients=n,
                     sec_per_patient=dt / n,
                     median_recurrence_months=float(np.median(r["t_rec"]))))
cpp_sec = 240.0 / 1000
rows.append(dict(model="spatial (original C++)", lattice="50x50", N=2500,
                 n_patients=1000, sec_per_patient=cpp_sec,
                 median_recurrence_months=np.nan))
df = pd.DataFrame(rows)
s50 = df.loc[df.lattice.eq("50x50") & df.model.eq("spatial"), "sec_per_patient"].iloc[0]
df["speedup_vs_cpp"] = cpp_sec / df["sec_per_patient"]

# Projection: Phase 3 budget per cancer type
draws, pts = 20_000, 300
proj = pd.DataFrame([dict(scenario=f"{draws:,} parameter draws x {pts} patients, 50x50",
                          cpu_hours_per_cancer=draws * pts * s50 / 3600),
                     dict(scenario=f"{draws:,} draws x {pts} patients, 100x100",
                          cpu_hours_per_cancer=draws * pts *
                          df.loc[df.lattice.eq("100x100"), "sec_per_patient"].iloc[0] / 3600)])
proj["wall_hours_on_this_2core_env"] = proj.cpu_hours_per_cancer / 2
proj["wall_hours_on_64_cores"] = proj.cpu_hours_per_cancer / 64
df.to_csv(ROOT / "tables" / "04_benchmark.csv", index=False)
proj.to_csv(ROOT / "tables" / "04_compute_projection.csv", index=False)
pd.set_option("display.width", 200)
print(df.round(4).to_string(index=False)); print(); print(proj.round(1).to_string(index=False))
