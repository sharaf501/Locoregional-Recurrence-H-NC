"""02 - Parity: Python legacy engine vs the original 2023 C++ (non-spatial).

The original Non_Spatial_Structure_Recurrence.cpp is compiled with only two
edits (tCYCLE 1000 -> 300; u1 sweep reduced to log10 u1 = -4, -3, -2) by
legacy_check/build_and_run_cpp.sh, producing legacy_check/u1_4pmodel1k.dat
(columns: u1, mean recurrence, SD, frac small/intermediate/large Type S-1).

Here we simulate the same settings with the Python engine (legacy=True) and
compare mean recurrence time (Welch z) and Type S-1 category fractions
(two-proportion z). Also reports the corrected engine for contrast.
Note: the C++ accumulates recurrence times in an int (sumtr), truncating each
term; we add 0.5 to the C++ mean before comparison and report this.

Output: tables/02_parity_nonspatial.csv
"""
import sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
from fieldrec import run_cohort

cpp = np.loadtxt(ROOT / "legacy_check" / "u1_4pmodel1k.dat")
N, n_cpp, n_py = 1000, 300, 2000
rows = []
for u1, m_cpp, sd_cpp, f0, f1, f2 in cpp:
    p = dict(d=1.0, r1=1.0, r2=1.0, rS=1.25, dS=1.0, u1=u1, u2=1e-3, u3=1e-3)
    for legacy in (True, False):
        r = run_cohort(n_py, p, seed=int(-np.log10(u1)) + 100 * legacy,
                       spatial=False, N=N, detect=2000, legacy=legacy)
        t = r["t_rec"]
        m, sd = t.mean(), t.std()
        m_cpp_adj = m_cpp + 0.5
        z = (m - m_cpp_adj) / np.sqrt(sd ** 2 / n_py + sd_cpp ** 2 / n_cpp)
        fr = np.array([(r["x2"] <= 0.1 * N).mean(),
                       ((r["x2"] > 0.1 * N) & (r["x2"] <= 0.9 * N)).mean(),
                       (r["x2"] > 0.9 * N).mean()])
        pooled = (fr * n_py + np.array([f0, f1, f2]) * n_cpp) / (n_py + n_cpp)
        se = np.sqrt(np.maximum(pooled * (1 - pooled), 1e-12) * (1 / n_py + 1 / n_cpp))
        zf = np.abs(fr - np.array([f0, f1, f2])) / se
        rows.append(dict(u1=u1, engine="python-legacy" if legacy else "python-corrected",
                         mean_py=m, sd_py=sd, mean_cpp=m_cpp_adj, sd_cpp=sd_cpp,
                         z_mean=z, frac_small_py=fr[0], frac_small_cpp=f0,
                         frac_mid_py=fr[1], frac_mid_cpp=f1, max_z_frac=zf.max(),
                         consistent=bool(abs(z) < 2.5 and zf.max() < 2.5)))
df = pd.DataFrame(rows)
df.to_csv(ROOT / "tables" / "02_parity_nonspatial.csv", index=False)
pd.set_option("display.width", 250)
print(df.round(3).to_string(index=False))
