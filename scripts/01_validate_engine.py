"""01 - Validate the simulator against analytic results.

Checks (corrected engine, legacy=False):
  A. Non-spatial Moran fixation probability of one mutant with fitness r:
     (1 - 1/r) / (1 - 1/r^N); neutral case 1/N.
  B. Spatial (lattice, death-Birth) neutral fixation from a uniformly random
     start = 1/N (holds for any graph, wall or periodic boundaries).
  C. Branching-process extinction of one S cell = dS/rS.
Also runs check A with legacy=True to expose the 2023 non-spatial error.

Output: tables/01_engine_validation.csv
"""
import sys, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
from fieldrec import engine as E

rows = []

def binom_ci(p, n):
    se = np.sqrt(max(p * (1 - p), 1e-12) / n)
    return p - 1.96 * se, p + 1.96 * se

# A. non-spatial fixation
N = 20
for r in (1.0, 1.1, 0.9):
    exact = 1 / N if r == 1.0 else (1 - 1 / r) / (1 - r ** (-N))
    for legacy in (False, True):
        n = 200_000
        p = E.fixation_nonspatial(11, n, N, r, legacy)
        lo, hi = binom_ci(p, n)
        rows.append(dict(check="A nonspatial fixation", setting=f"N={N}, r1={r}",
                         engine="legacy-2023" if legacy else "corrected",
                         simulated=p, ci_low=lo, ci_high=hi, expected=exact,
                         pass_=bool(lo <= exact <= hi)))

# B. spatial neutral fixation
for periodic in (False, True):
    SP = 5
    n = 100_000
    p = E.fixation_spatial(12, n, SP, 1.0, periodic)
    lo, hi = binom_ci(p, n)
    rows.append(dict(check="B spatial neutral fixation",
                     setting=f"{SP}x{SP}, {'periodic' if periodic else 'wall'}",
                     engine="corrected", simulated=p, ci_low=lo, ci_high=hi,
                     expected=1 / SP ** 2, pass_=bool(lo <= 1 / SP ** 2 <= hi)))

# C. branching extinction
for rS, dS in ((1.25, 1.0), (5.578, 3.436)):
    n = 200_000
    p = E.s_extinction(13, n, rS, dS, 10_000)
    lo, hi = binom_ci(p, n)
    rows.append(dict(check="C S-clone extinction", setting=f"rS={rS}, dS={dS}",
                     engine="both", simulated=p, ci_low=lo, ci_high=hi,
                     expected=dS / rS, pass_=bool(lo <= dS / rS <= hi)))

df = pd.DataFrame(rows).rename(columns={"pass_": "pass"})
(ROOT / "tables").mkdir(exist_ok=True)
df.to_csv(ROOT / "tables" / "01_engine_validation.csv", index=False)
pd.set_option("display.width", 200)
print(df.to_string(index=False))
