"""Check the high-precision grid: all 120 points present, 1,000 fields each,
no missing primaries; prints a timing summary. Run from the project root:
    python3 cluster/check_grid.py data/derived/field_grid_hp          (base grid, 120 points)
    python3 cluster/check_grid.py data/derived/field_grid_hp --ext    (extension, 136 points)
"""
import sys, json, pathlib, importlib.util
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("g13", ROOT / "scripts" / "13_pilot_field_grid.py")
g13 = importlib.util.module_from_spec(spec); spec.loader.exec_module(g13)
args = [a for a in sys.argv[1:] if not a.startswith("--")]
which = "ext2" if "--ext2" in sys.argv else ("ext" if "--ext" in sys.argv else "base")
out = pathlib.Path(args[0] if args else ROOT / "data/derived/field_grid_hp")
G = g13.grid(which)
missing, bad, secs = [], [], []
for i, (dt, lu3, R) in enumerate(G):
    f = out / f"{g13.key(dt, lu3, R)}.npz"
    if not f.exists():
        missing.append(i); continue
    z = np.load(f); meta = json.loads(str(z["meta"]))
    secs.append(meta["seconds"])
    if len(z["t_rec"]) != meta["fields"] * meta["K"] or meta["no_cancer"] > 0 or meta["fields"] < 1000:
        bad.append((i, meta["fields"], meta["no_cancer"]))
print(f"[{which} grid] present {len(G) - len(missing)}/{len(G)}; problems {len(bad)}")
if missing: print("missing array indices (resubmit with --array=...):", ",".join(map(str, missing)))
if bad: print("points with fewer fields or primaries that never formed:", bad)
if secs: print(f"seconds per point: median {np.median(secs):.0f}, max {np.max(secs):.0f}")
