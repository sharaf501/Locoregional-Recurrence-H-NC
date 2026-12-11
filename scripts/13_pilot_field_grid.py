"""13 - Phase 3 pilot: simulate the FIELD component of locoregional
recurrence on a parameter grid (resumable cache).

Why a field-only grid: in model2 the residual clone and field-derived clones
evolve independently, so locoregional recurrence-free survival factorises
    S(t | margin) = S_F(t) * S_R(t | margin)
and the field part S_F does not depend on margin status or residual-disease
parameters. S_F is simulated here once per grid point (pi = 0); S_R is
computed cheaply in script 14.

Fixed tissue parameters (pilot; see docs/phase3_pilot_report.md for ranges
and sources): 50x50 lattice; d = 2 turnovers/month; r1 = 1.02, r2 = 1.04
(premalignant proliferative advantage 2-4%); u1 = u2 = 1e-3; tumour death
rate dS = net growth g (so rS = 2g, clone extinction probability 1/2).
Grid (5 x 6 x 4 = 120 points):
  tumour doubling time (days)   15, 25, 40, 60, 90     -> g = ln2 / DT
  log10 u3 (S-1 -> S)           -6, -5.5, -5, -4.5, -4, -3.5
  excision radius (cells)       0, 5, 10, 20
600 simulated patients per point (60 fields x K=10); 120-month horizon.
Time zero = surgery (taken as diagnosis for TCGA).

Usage
  Pilot cache (local):  python3 scripts/13_pilot_field_grid.py [time_budget_seconds]
  High-precision grid, one point per call (cluster array task):
      python3 scripts/13_pilot_field_grid.py --point 0..119 --fields 1000 --K 1 \
          --out data/derived/field_grid_hp
Output: <out>/<key>.npz (t_rec, frac_typeS1, n_out, field_id, meta)
"""
import sys, pathlib, time, itertools
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np
from fieldrec.model2 import run_cohort2

DTS = [15, 25, 40, 60, 90]
LU3 = [-6.0, -5.5, -5.0, -4.5, -4.0, -3.5]
RS = [0.0, 5.0, 10.0, 20.0]
FIXED = dict(d=2.0, r1=1.02, r2=1.04, u1=1e-3, u2=1e-3, pi_neg=0.0, pi_pos=0.0)
NF, K, H = 60, 10, 120.0
OUT = ROOT / "data" / "derived" / "field_grid"; OUT.mkdir(parents=True, exist_ok=True)


def key(dt, lu3, R):
    return f"dt{dt}_lu3{lu3:+.1f}_R{int(R)}"


# Extension (round 2): the exploratory HNSC fit (script 17) landed on the grid
# edges (doubling 15 d, log10 u3 = -6), so the grid is extended to faster
# growth and rarer transformation. grid("full") = original + extension.
DTS_EXT = [8, 10, 12] + DTS
LU3_EXT = [-7.0, -6.5] + LU3


# Extension round 3 (ext2): NSCLC and thyroid fits reached the slow-growth
# (90 d) and rare-transformation (-7) edges -> doubling 140, 220, 365 d and
# log10 u3 = -7.5. grid("full2") = full + ext2.
DTS_EXT2 = DTS_EXT + [140, 220, 365]
LU3_EXT2 = [-7.5] + LU3_EXT


def grid(which="base"):
    base = list(itertools.product(DTS, LU3, RS))
    if which == "base":
        return base
    full = list(itertools.product(DTS_EXT, LU3_EXT, RS))
    if which == "full":
        return full
    if which == "ext":                       # new points only, stable order
        b = set(base)
        return [p for p in full if p not in b]
    full2 = list(itertools.product(DTS_EXT2, LU3_EXT2, RS))
    if which == "full2":
        return full2
    if which == "ext2":
        f = set(full)
        return [p for p in full2 if p not in f]
    raise ValueError(which)


def params(dt, lu3, R):
    g = np.log(2) / (dt / 30.4375)
    return dict(FIXED, rS=2 * g, dS=g, u3=10 ** lu3, R_margin=R)


def run_point(i, fields, K, out, seed_base, which="base"):
    import json, platform, numba
    dt, lu3, R = grid(which)[i]
    out.mkdir(parents=True, exist_ok=True)
    f = out / f"{key(dt, lu3, R)}.npz"
    if f.exists():
        print(f"point {i} ({key(dt, lu3, R)}) already done"); return
    t0 = time.time()
    df = run_cohort2(params(dt, lu3, R), fields, K=K, seed=seed_base + i, horizon=H)
    meta = dict(point=i, grid=which, dt=dt, lu3=lu3, R=R, fields=fields, K=K, seed=seed_base + i,
                horizon=H, fixed=FIXED, seconds=round(time.time() - t0, 1),
                numpy=np.__version__, numba=numba.__version__, python=platform.python_version(),
                host=platform.node(), no_cancer=int(df.t_rec.isna().sum()))
    tmp = f.with_suffix(".tmp.npz")
    np.savez(tmp, t_rec=df.t_rec.to_numpy(), frac_typeS1=df.frac_typeS1.to_numpy(),
             n_out=df.n_out.to_numpy(), field_id=df.field_id.to_numpy(), meta=json.dumps(meta))
    tmp.rename(f)                                   # atomic: no half-written files
    print(json.dumps(meta))


if __name__ == "__main__" and "--point" in sys.argv:
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--point", type=int, required=True)
    ap.add_argument("--fields", type=int, default=1000)
    ap.add_argument("--K", type=int, default=1)
    ap.add_argument("--out", default=str(ROOT / "data" / "derived" / "field_grid_hp"))
    ap.add_argument("--seed-base", type=int, default=None,
                    help="default 130000 for the base grid, 140000 for the extension")
    ap.add_argument("--grid", choices=["base", "ext", "ext2"], default="base")
    a = ap.parse_args()
    sb = a.seed_base if a.seed_base is not None else {"base": 130000, "ext": 140000, "ext2": 150000}[a.grid]
    run_point(a.point, a.fields, a.K, pathlib.Path(a.out), sb, a.grid)
    sys.exit(0)

if __name__ == "__main__":
    # Guard: without arguments this script used to rebuild the 60-field PILOT
    # grid, which is not what the cluster jobs need (it happened once in round 2).
    if len(sys.argv) < 2 or not sys.argv[1].replace(".", "", 1).isdigit():
        sys.exit("Usage:\n  cluster grid point : python3 scripts/13_pilot_field_grid.py --point I --fields 1000 --K 1 "
                 "[--grid ext] --out data/derived/field_grid_hp\n"
                 "  local pilot grid   : python3 scripts/13_pilot_field_grid.py TIME_BUDGET_SECONDS")
    budget = float(sys.argv[1])
    t0 = time.time(); done = 0
    for i, (dt, lu3, R) in enumerate(grid()):
        f = OUT / f"{key(dt, lu3, R)}.npz"
        if f.exists():
            continue
        if time.time() - t0 > budget:
            break
        df = run_cohort2(params(dt, lu3, R), NF, K=K, seed=13000 + i, horizon=H)
        np.savez(f, t_rec=df.t_rec.to_numpy(), frac_typeS1=df.frac_typeS1.to_numpy(),
                 n_out=df.n_out.to_numpy(), field_id=df.field_id.to_numpy())
        done += 1
    have = len(list(OUT.glob("*.npz")))
    print(f"simulated {done} points this run; {have}/{len(grid())} cached; {time.time()-t0:.0f}s")
