"""16 - How precise must the simulated field curve be? Compare, at the
synthetic truth (doubling 40 d, log10 u3 = -5, R = 10), the field survival
curve from (a) a fresh 1,000-field simulation (one patient per field),
(b) the cached 60-field grid sample, (c) the cubic polynomial emulator.
Output: tables/16_field_precision_check.csv
"""
import sys, pathlib, importlib.util
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np, pandas as pd
from fieldrec.fit import FieldEmulator, load_grid_curves, field_survival, TGRID
from fieldrec.model2 import run_cohort2

spec = importlib.util.spec_from_file_location("g13", ROOT / "scripts" / "13_pilot_field_grid.py")
g13 = importlib.util.module_from_spec(spec); spec.loader.exec_module(g13)
pts, cur = load_grid_curves(g13.OUT, g13.grid(), g13.key)
em = FieldEmulator(pts, cur, 120.0)
tq = np.arange(0, 121, 3.0)
fresh = run_cohort2(g13.params(40, -5.0, 10.0), 1000, K=1, seed=77, horizon=120.0).t_rec
Sf = field_survival(fresh, tq)
Sc = cur[[i for i, p in enumerate(pts) if tuple(p) == (40, -5.0, 10.0)][0]]
Se = np.interp(tq, TGRID, em.predict(40, -5.0, 10.0))
out = pd.DataFrame(dict(month=tq, fresh_1000_fields=Sf.round(3), cached_60_fields=Sc.round(3),
                        emulator=Se.round(3), mc_se_fresh=np.sqrt(Sf * (1 - Sf) / 1000).round(3)))
out = out[out.month % 12 == 0]
out.to_csv(ROOT / "tables/16_field_precision_check.csv", index=False)
print(out.to_string(index=False))
print("max |cached - fresh| =", np.abs(Sc - Sf).max().round(3), "; max |emulator - fresh| =", np.abs(Se - Sf).max().round(3))
