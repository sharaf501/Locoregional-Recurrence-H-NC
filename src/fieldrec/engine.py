"""
fieldrec.engine -- stochastic simulator for field cancerization, initiation and
locoregional recurrence (Python/Numba port of Abubakar, Takaki & Haeno,
Front Oncol 2023; original C++ at github.com/sharaf501/Heano-Lab-Codes).

Cell types in the tissue: 0 = normal, 1 = first premalignant (Type 1),
2 = last premalignant (Type S-1). Type S (malignant) cells are tracked as a
count x3 outside the tissue (branching process).

Two semantics are provided:

  legacy=True   reproduces the 2023 C++ exactly, including
                (a) the non-spatial death-interval error (a Type 0 division can
                    replace a dying Type 1 cell only with probability x2/N
                    instead of x1/N), and
                (b) mean (1/total-rate) rather than exponential waiting times.
                Use only for parity checks against the published code.

  legacy=False  the model as written in the paper's equations (2)-(7), with
                exponential (Gillespie) waiting times.

Time unit: 1/d, where d is the per-cell tissue turnover rate. In the clinical
fits d is interpreted as turnovers per month, so times are in months.

Ported from the 2023 C++ code.
"""
import math
import numpy as np
from numba import njit, prange

NO_CANCER = -1.0  # returned when no malignant clone reaches detection


# ----------------------------------------------------------------------------
# Non-spatial Moran step
# ----------------------------------------------------------------------------
@njit(cache=True)
def _moran_nonspatial(x, N, r1, r2, u1, u2, u3, legacy):
    """One tissue turnover event. x = int64[4] (x0, x1, x2, x3). Modifies x.
    Returns 1 if a Type S cell was born, else 0."""
    x0 = x[0]; x1 = x[1]; x2 = x[2]
    g1 = 1.0 * x0 + r1 * x1 + r2 * x2
    fit = np.random.random() * g1
    mu = np.random.random()
    dd = np.random.random()
    if legacy:
        # literal translation of the C++ interval logic
        fN = 1.0 * N
        a0 = x0 / fN
        a02 = (x0 + x2) / fN
        a01 = (x0 + x1) / fN
        if fit <= 1.0 * x0:                      # Type 0 divides
            if mu < u1 and dd <= a0:
                x[1] += 1; x[0] -= 1
            elif mu < u1 and dd >= a0 and dd < a02:
                x[1] += 1; x[2] -= 1
            elif mu >= u1 and dd > a0 and dd < a02:
                x[0] += 1; x[2] -= 1
            elif mu > u1 and dd > a01:           # <- C++ uses x1 here (should be x2)
                x[0] += 1; x[1] -= 1
        elif fit <= 1.0 * x0 + r1 * x1:          # Type 1 divides
            if mu < u2 and dd <= a0:
                x[2] += 1; x[0] -= 1
            elif mu < u2 and dd >= a02:
                x[2] += 1; x[1] -= 1
            elif mu > u2 and dd > 0.0 and dd <= a0:
                x[1] += 1; x[0] -= 1
            elif mu > u2 and dd >= a0 and dd < a02:
                x[1] += 1; x[2] -= 1
        else:                                    # Type S-1 divides
            if mu > u3 and dd > 0.0 and dd <= a0:
                x[2] += 1; x[0] -= 1
            elif mu > u3 and dd >= a02:
                x[2] += 1; x[1] -= 1
            elif mu < u3:
                x[3] += 1
                return 1
        return 0
    # ---- corrected (paper equations) ----
    if fit < 1.0 * x0:
        k = 0
    elif fit < 1.0 * x0 + r1 * x1:
        k = 1
    else:
        k = 2
    if k == 0:
        daughter = 1 if mu < u1 else 0
    elif k == 1:
        daughter = 2 if mu < u2 else 1
    else:
        if mu < u3:
            x[3] += 1          # S cell born; tissue unchanged
            return 1
        daughter = 2
    # dying cell chosen uniformly among N tissue cells
    v = dd * N
    if v < x0:
        j = 0
    elif v < x0 + x1:
        j = 1
    else:
        j = 2
    x[j] -= 1
    x[daughter] += 1
    return 0


# ----------------------------------------------------------------------------
# Spatial (2-D lattice) Moran step: death at a random site, replacement by a
# neighbour chosen proportionally to fitness (death-Birth updating).
# ----------------------------------------------------------------------------
@njit(cache=True)
def neighbour_table(SP, periodic):
    """Flat-index von Neumann neighbours; -1 marks a missing neighbour (wall)."""
    nb = -np.ones((SP * SP, 4), np.int64)
    for i in range(SP):
        for j in range(SP):
            m = 0
            for q in range(4):
                if q == 0:
                    a = i; b = j + 1
                elif q == 1:
                    a = i + 1; b = j
                elif q == 2:
                    a = i; b = j - 1
                else:
                    a = i - 1; b = j
                if periodic:
                    a %= SP; b %= SP
                elif a < 0 or a >= SP or b < 0 or b >= SP:
                    continue
                nb[i * SP + j, m] = a * SP + b
                m += 1
    return nb


@njit(cache=True)
def _moran_spatial(lat, nb, x, N, r1, r2, u1, u2, u3):
    """lat: flat int8[N] lattice; nb: neighbour_table."""
    site = np.random.randint(0, N)
    w0 = 0.0; w1 = 0.0; w2 = 0.0; w3 = 0.0
    k = nb[site, 0]
    if k >= 0:
        t = lat[k]; w0 = 1.0 if t == 0 else (r1 if t == 1 else r2)
    k = nb[site, 1]
    if k >= 0:
        t = lat[k]; w1 = 1.0 if t == 0 else (r1 if t == 1 else r2)
    k = nb[site, 2]
    if k >= 0:
        t = lat[k]; w2 = 1.0 if t == 0 else (r1 if t == 1 else r2)
    k = nb[site, 3]
    if k >= 0:
        t = lat[k]; w3 = 1.0 if t == 0 else (r1 if t == 1 else r2)
    u = np.random.random() * (w0 + w1 + w2 + w3)
    if u < w0:
        sel = nb[site, 0]
    elif u < w0 + w1:
        sel = nb[site, 1]
    elif u < w0 + w1 + w2:
        sel = nb[site, 2]
    else:
        sel = nb[site, 3]
        if sel < 0:  # floating-point edge case at a wall site
            sel = nb[site, 2] if nb[site, 2] >= 0 else nb[site, 1]
    parent = lat[sel]
    mu = np.random.random()
    if parent == 0:
        daughter = 1 if mu < u1 else 0
    elif parent == 1:
        daughter = 2 if mu < u2 else 1
    else:
        if mu < u3:
            x[3] += 1           # S cell born; dying site keeps its old type (as in C++)
            return 1
        daughter = 2
    old = lat[site]
    if old != daughter:
        x[old] -= 1
        x[daughter] += 1
        lat[site] = daughter
    return 0


# ----------------------------------------------------------------------------
# One patient: initiation -> detection -> surgery -> recurrence
# ----------------------------------------------------------------------------
@njit(cache=True)
def _run_until_detect(x, lat, nb, spatial, N, d, r1, r2, rS, dS, u1, u2, u3,
                      detect, legacy, max_events, track_time):
    """Run tissue + S dynamics until x3 >= detect. Returns elapsed time
    (or -1 if max_events reached)."""
    t = 0.0
    dN = d * N
    for _ in range(max_events):
        g2 = dN + (rS + dS) * x[3]
        if track_time:
            if legacy:
                t += 1.0 / g2
            else:
                t += -math.log(1.0 - np.random.random()) / g2
        op = np.random.random() * g2
        if op < dN:
            if spatial:
                _moran_spatial(lat, nb, x, N, r1, r2, u1, u2, u3)
            else:
                _moran_nonspatial(x, N, r1, r2, u1, u2, u3, legacy)
        elif op < dN + rS * x[3]:
            x[3] += 1
        else:
            x[3] -= 1
        if x[3] >= detect:
            return t
    return -1.0


@njit(cache=True)
def simulate_patient(seed, spatial, SP, N, d, r1, r2, rS, dS, u1, u2, u3,
                     detect, actual, legacy, periodic, max_events):
    """Returns (recurrence_time, x0, x1, x2 at surgery, initiation_time).
    recurrence_time = NO_CANCER if no cancer/recurrence within max_events."""
    np.random.seed(seed)
    x = np.zeros(4, np.int64)
    x[0] = N
    lat = np.zeros(N, np.int8)
    nb = neighbour_table(SP, periodic)
    # 1) initiation (time not tracked in the 2023 code)
    t_init = _run_until_detect(x, lat, nb, spatial, N, d, r1, r2, rS, dS,
                               u1, u2, u3, detect, legacy,
                               max_events, not legacy)
    if t_init < 0.0:   # no cancer within max_events
        return NO_CANCER, x[0], x[1], x[2], NO_CANCER
    x[3] = 0
    # 2) deterministic growth detect -> actual; tissue keeps turning over
    Tg = math.log(actual / detect) / (rS - dS)
    if legacy and not spatial:
        n_steps = int(Tg) * N * int(d)          # C++ integer truncation
    else:
        n_steps = int(d * N * Tg)
    for _ in range(n_steps):
        if spatial:
            _moran_spatial(lat, nb, x, N, r1, r2, u1, u2, u3)
        else:
            _moran_nonspatial(x, N, r1, r2, u1, u2, u3, legacy)
    if not legacy:
        t_init += Tg
    x0s = x[0]; x1s = x[1]; x2s = x[2]
    # 3) surgery: remove all S cells, keep the field
    x[3] = 0
    # 4) recurrence
    t_rec = _run_until_detect(x, lat, nb, spatial, N, d, r1, r2, rS, dS,
                              u1, u2, u3, detect, legacy,
                              max_events, True)
    if t_rec < 0.0:
        return NO_CANCER, x0s, x1s, x2s, t_init
    return t_rec + Tg, x0s, x1s, x2s, t_init


@njit(parallel=True, cache=True)
def simulate_cohort(n, base_seed, spatial, SP, N, d, r1, r2, rS, dS, u1, u2,
                    u3, detect, actual, legacy, periodic, max_events):
    out = np.empty((n, 5))
    for k in prange(n):
        res = simulate_patient(base_seed * 1000003 + k, spatial, SP, N, d, r1,
                               r2, rS, dS, u1, u2, u3, detect, actual, legacy,
                               periodic, max_events)
        out[k, 0] = res[0]
        out[k, 1] = res[1]
        out[k, 2] = res[2]
        out[k, 3] = res[3]
        out[k, 4] = res[4]
    return out


def run_cohort(n, params, seed=1, spatial=True, legacy=False, periodic=False,
               SP=50, N=None, detect=None, actual=1e9, max_events=10**9):
    """Convenience wrapper. params: dict with d, r1, r2 (= r_{S-1}), rS, dS,
    u1, u2 (= mu_{S-1}), u3 (= mu_S). Returns a dict of arrays."""
    if spatial:
        N = SP * SP
    if N is None:
        raise ValueError("N required for non-spatial runs")
    if detect is None:
        detect = 2 * N
    p = params
    out = simulate_cohort(n, seed, spatial, SP, N, p["d"], p["r1"], p["r2"],
                          p["rS"], p["dS"], p["u1"], p["u2"], p["u3"],
                          int(detect), float(actual), legacy, periodic,
                          int(max_events))
    return {"t_rec": out[:, 0], "x0": out[:, 1], "x1": out[:, 2],
            "x2": out[:, 3], "t_init": out[:, 4]}


# ----------------------------------------------------------------------------
# Small kernels used only by the validation tests (they call the same step
# functions as the main simulator).
# ----------------------------------------------------------------------------
@njit(cache=True)
def fixation_nonspatial(seed, n_rep, N, r1, legacy):
    """Fraction of runs in which a single Type 1 cell takes over a Type 0
    tissue (no further mutation)."""
    np.random.seed(seed)
    fixed = 0
    x = np.zeros(4, np.int64)
    for _ in range(n_rep):
        x[0] = N - 1; x[1] = 1; x[2] = 0; x[3] = 0
        while x[1] > 0 and x[1] < N:
            _moran_nonspatial(x, N, r1, 1.0, 0.0, 0.0, 0.0, legacy)
        if x[1] == N:
            fixed += 1
    return fixed / n_rep


@njit(cache=True)
def fixation_spatial(seed, n_rep, SP, r1, periodic):
    np.random.seed(seed)
    N = SP * SP
    fixed = 0
    x = np.zeros(4, np.int64)
    lat = np.zeros(N, np.int8)
    nb = neighbour_table(SP, periodic)
    for _ in range(n_rep):
        lat[:] = 0
        lat[np.random.randint(0, N)] = 1
        x[0] = N - 1; x[1] = 1; x[2] = 0; x[3] = 0
        while x[1] > 0 and x[1] < N:
            _moran_spatial(lat, nb, x, N, r1, 1.0, 0.0, 0.0, 0.0)
        if x[1] == N:
            fixed += 1
    return fixed / n_rep


@njit(cache=True)
def s_extinction(seed, n_rep, rS, dS, cap):
    """Fraction of single S cells whose lineage dies out before reaching cap."""
    np.random.seed(seed)
    ext = 0
    for _ in range(n_rep):
        n = 1
        while n > 0 and n < cap:
            if np.random.random() * (rS + dS) < rS:
                n += 1
            else:
                n -= 1
        if n == 0:
            ext += 1
    return ext / n_rep


@njit(cache=True)
def trajectory_nonspatial(seed, N, r1, r2, u1, u2, n_events, every, legacy):
    """Tissue composition every `every` turnover events (no S cells)."""
    np.random.seed(seed)
    x = np.zeros(4, np.int64)
    x[0] = N
    out = np.empty((n_events // every, 3))
    k = 0
    for e in range(n_events):
        _moran_nonspatial(x, N, r1, r2, u1, u2, 0.0, legacy)
        if (e + 1) % every == 0:
            out[k, 0] = x[0]; out[k, 1] = x[1]; out[k, 2] = x[2]
            k += 1
    return out
