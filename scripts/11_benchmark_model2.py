"""11 - Benchmark the Phase 1 model against the Phase 0 engine at realistic
parameters (Table 1 OSCC values; 50x50 lattice; single thread), and update
the Phase 3 compute projection.

Speed-ups compared: homogeneous-tissue skip (always on in model2), horizon
truncation at 120 months (beyond any clinical follow-up we fit), and field
reuse (K patients per simulated field).
Output: tables/11_benchmark_model2.csv, tables/11_compute_projection.csv
"""
import sys, pathlib, time
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
import numba
from fieldrec import run_cohort
from fieldrec.model2 import run_cohort2

numba.set_num_threads(1)
OSCC = dict(d=3.700, r1=0.901, r2=0.990, rS=8.090, dS=3.700,
            u1=10 ** -2.721, u2=10 ** -2.602, u3=10 ** -3.640,
            R_margin=10.0, pi_neg=0.0, pi_pos=0.0, n_res=1)
run_cohort(2, OSCC, seed=1, SP=10); run_cohort2(OSCC, 2, seed=1, SP=10, horizon=120.0)  # JIT

rows = []
def bench(label, fn, n):
    t0 = time.perf_counter(); fn(); dt = time.perf_counter() - t0
    rows.append(dict(configuration=label, patients=n, sec_per_patient=dt / n))
    print(f"{label:55s} {dt / n:.4f} s/patient")

bench("Phase 0 engine (corrected)", lambda: run_cohort(150, OSCC, seed=2, SP=50), 150)
bench("Phase 1 model, K=1, no horizon", lambda: run_cohort2(OSCC, 150, K=1, seed=3), 150)
bench("Phase 1 model, K=1, horizon 120 mo", lambda: run_cohort2(OSCC, 150, K=1, seed=4, horizon=120.0), 150)
bench("Phase 1 model, K=5, horizon 120 mo", lambda: run_cohort2(OSCC, 60, K=5, seed=5, horizon=120.0), 300)
bench("Phase 1 model, K=10, horizon 120 mo", lambda: run_cohort2(OSCC, 40, K=10, seed=6, horizon=120.0), 400)
df = pd.DataFrame(rows)
base = df.sec_per_patient.iloc[0]
df["speedup_vs_phase0"] = (base / df.sec_per_patient).round(1)
df.to_csv(ROOT / "tables/11_benchmark_model2.csv", index=False)

draws, pts = 20_000, 300
proj = []
for _, r in df.iterrows():
    cpu = draws * pts * r.sec_per_patient / 3600
    proj.append(dict(configuration=r.configuration, cpu_hours_per_cancer=round(cpu, 1),
                     wall_hours_2_cores=round(cpu / 2, 1), wall_hours_64_cores=round(cpu / 64, 2)))
proj = pd.DataFrame(proj)
proj.to_csv(ROOT / "tables/11_compute_projection.csv", index=False)
pd.set_option("display.width", 200)
print(df.round(4).to_string(index=False)); print(proj.to_string(index=False))
