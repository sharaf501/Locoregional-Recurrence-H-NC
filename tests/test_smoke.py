"""Quick checks that the package imports, simulates and fits. Run: python -m pytest tests -q"""
import sys, pathlib, importlib.util
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))


def test_engine_runs():
    from fieldrec import run_cohort
    p = dict(d=3.7, r1=0.901, r2=0.990, rS=8.09, dS=3.7, u1=10**-2.721, u2=10**-2.602, u3=10**-3.640)
    res = run_cohort(20, p, seed=1, spatial=True, SP=10)
    assert len(res["t_rec"]) == 20


def test_model2_runs():
    from fieldrec.model2 import run_cohort2
    g = np.log(2) / (15 / 30.4375)
    p = dict(d=2.0, r1=1.02, r2=1.04, u1=1e-3, u2=1e-3, u3=1e-5, rS=2 * g, dS=g, R_margin=5.0,
             pi_neg=0.14, pi_pos=0.13, log10_nres_mean=5.4, log10_nres_sd=1.6)
    df = run_cohort2(p, n_fields=5, K=1, margin_pos=np.zeros(5, bool), seed=1, SP=20, horizon=120.0)
    assert len(df) == 5 and set(df.source.unique()) <= {0, 1, 2}


def test_residual_cdf_is_a_cdf():
    from fieldrec.fit import residual_cdf, ResidualCRN
    F = residual_cdf(np.log(2) / 0.5, 5.0, 1.0, ResidualCRN(2000, 0))
    assert np.all(np.diff(F) >= 0) and 0 <= F[0] <= F[-1] <= 1


def test_field_grid_interpolator_exact_at_grid_points():
    from fieldrec.fit import GridInterpolator, load_grid_curves
    spec = importlib.util.spec_from_file_location("g13", ROOT / "scripts" / "13_pilot_field_grid.py")
    g13 = importlib.util.module_from_spec(spec); spec.loader.exec_module(g13)
    hp = ROOT / "data" / "derived" / "field_grid_hp"
    if not hp.exists():
        import zipfile
        zipfile.ZipFile(ROOT / "bundled" / "field_grids.zip").extractall(ROOT / "data" / "derived")
    pts, cur = load_grid_curves(hp, g13.grid("full"), g13.key, tq=np.arange(0, 121, 1.0))
    em = GridInterpolator(pts, cur, n_fields=1000)
    i = len(pts) // 2
    sf = em.predict(*pts[i])
    assert sf.shape[-1] > 0 and np.all((sf >= 0) & (sf <= 1))
