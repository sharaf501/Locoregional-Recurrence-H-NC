"""
fieldrec.model2 -- Phase 1 model: field cancerization + margin + residual
disease, on a 2-D lattice (death-Birth Moran tissue, branching malignant
clones). Builds on the corrected Phase 0 engine (engine.py, legacy=False).

Life course of one simulated patient
  1. Initiation. Tissue of N = SP x SP cells (types 0 normal, 1 first
     premalignant, 2 = S-1) turns over at rate d per cell. A Type S-1
     division mutates to a malignant (Type S) cell with probability u3; the
     PRIMARY TUMOUR is the first malignant lineage to reach `detect` cells.
     Its origin = lattice site of the S-1 parent that founded it.
     Speed-up: while the tissue is entirely normal and no S cells exist,
     non-mutating turnover events change nothing, so we jump straight to
     the next mutation (geometric number of events, gamma waiting time).
     This is exact.
  2. Growth to clinical size. From `detect` to `actual` cells the primary
     grows deterministically for Tg = ln(actual/detect)/(rS - dS), while the
     tissue keeps turning over. New malignant clones born in this window
     are tracked stochastically and labelled inside / outside the margin.
  3. Surgery with an explicit margin. All lattice sites within Euclidean
     distance R_margin (cells) of the primary origin are excised and
     replaced by normal cells (type 0). Malignant cells inside the margin
     are removed; clones outside it persist (synchronous microscopic foci).
     RESIDUAL DISEASE (margin-dependent): with probability pi_pos (margin
     positive) or pi_neg (margin negative) the primary leaves n_res
     malignant cells behind (residual clone). The residual burden varies
     between patients: log10(n_res) ~ Normal(log10_nres_mean, log10_nres_sd).
  4. Recurrence. Two sources race: the residual clone (if any) and
     field-derived clones (synchronous foci + new S-1 -> S mutations).
     Locoregional recurrence = first clone to reach `detect` cells, plus
     the deterministic time to `actual`. Simulation stops at `horizon`
     (censored), which avoids simulating far beyond any follow-up.
  Exact batching: whenever no malignant cells exist, only turnover events
  occur at the constant rate d*N, so their waiting times are drawn in bulk
  (gamma sum during initiation; Poisson count + Beta order statistic inside
  the bounded growth and follow-up windows) instead of one per event.
  Field reuse: each simulated field (steps 1-2) is used for K patients
  (steps 3-4 repeated with independent randomness). Unbiased for the
  marginal distribution; it induces within-field correlation, so K should
  be modest relative to the number of fields.

Distant recurrence and death are not mechanistic here; they are handled as
independent competing events in the observation model (obs.py).

Time unit: 1/d (months when d is turnovers per month).
"""
import math
import numpy as np
from numba import njit, prange
from .engine import neighbour_table

SRC_CENSORED, SRC_FIELD, SRC_RESIDUAL = 0, 1, 2


@njit(cache=True)
def _step(lat, nb, x, N, r1, r2, u1, u2, u3):
    """One death-Birth turnover event. x = int64[3] tissue counts.
    Returns the S-1 parent site if a malignant cell was born, else -1."""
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
        if sel < 0:
            sel = nb[site, 2] if nb[site, 2] >= 0 else nb[site, 1]
    parent = lat[sel]
    mu = np.random.random()
    if parent == 0:
        daughter = 1 if mu < u1 else 0
    elif parent == 1:
        daughter = 2 if mu < u2 else 1
    else:
        if mu < u3:
            return sel
        daughter = 2
    old = lat[site]
    if old != daughter:
        x[old] -= 1
        x[daughter] += 1
        lat[site] = daughter
    return -1


@njit(cache=True)
def _dist(a, b, SP):
    ai = a // SP; aj = a % SP; bi = b // SP; bj = b % SP
    return math.sqrt((ai - bi) ** 2 + (aj - bj) ** 2)


@njit(cache=True)
def simulate_field(lat, nb, x, SP, d, r1, r2, rS, dS, u1, u2, u3, detect, actual,
                   R_margin, max_events, use_skip):
    """Steps 1-2. Modifies lat, x in place. Returns
    (t_detect, origin, n_in, n_out) where n_in / n_out are malignant cells of
    NEW clones inside / outside the margin at surgery; t_detect < 0 if no
    cancer within max_events."""
    N = SP * SP
    dN = d * N
    t = 0.0
    xs = 0
    origin = -1
    ev = 0
    pending = 0          # turnover events whose waiting times are not yet drawn
    while ev < max_events:
        if use_skip and xs == 0 and x[1] == 0 and x[2] == 0:
            if u1 <= 0.0:
                return -1.0, -1, 0, 0
            k = np.random.geometric(u1)
            ev += k
            if ev >= max_events:
                return -1.0, -1, 0, 0
            pending += k
            s = np.random.randint(0, N)
            lat[s] = 1; x[0] -= 1; x[1] += 1
            continue
        if xs == 0:
            # Only turnover events occur (constant rate dN): the elapsed time of
            # `pending` events is Gamma(pending, 1/dN), drawn when it is needed.
            pending += 1
            ev += 1
            s = _step(lat, nb, x, N, r1, r2, u1, u2, u3)
            if s >= 0:
                t += np.random.gamma(pending, 1.0 / dN)
                pending = 0
                origin = s
                xs = 1
            continue
        if pending > 0:
            t += np.random.gamma(pending, 1.0 / dN)
            pending = 0
        g = dN + (rS + dS) * xs
        t += -math.log(1.0 - np.random.random()) / g
        op = np.random.random() * g
        if op < dN:
            s = _step(lat, nb, x, N, r1, r2, u1, u2, u3)
            if s >= 0:
                if xs == 0:
                    origin = s
                xs += 1
        elif op < dN + rS * xs:
            xs += 1
        else:
            xs -= 1
        ev += 1
        if xs >= detect:
            break
    if xs < detect:
        return -1.0, -1, 0, 0
    # growth phase: primary deterministic; tissue + new clones stochastic
    Tg = math.log(actual / detect) / (rS - dS)
    tg = 0.0
    n_in = 0; n_out = 0
    while True:
        tot = n_in + n_out
        if tot == 0:
            # Turnover only, constant rate: number of events left in the window
            # is Poisson; the time of the j-th of K is tg + rem*Beta(j, K-j+1).
            rem = Tg - tg
            K = np.random.poisson(dN * rem)
            born = 0
            for j in range(1, K + 1):
                s = _step(lat, nb, x, N, r1, r2, u1, u2, u3)
                if s >= 0:
                    born = j
                    break
            if born == 0:
                break
            tg += rem * np.random.beta(born, K - born + 1)
            if _dist(s, origin, SP) <= R_margin:
                n_in = 1
            else:
                n_out = 1
            continue
        g = dN + (rS + dS) * tot
        tg += -math.log(1.0 - np.random.random()) / g
        if tg >= Tg:
            break
        op = np.random.random() * g
        if op < dN:
            s = _step(lat, nb, x, N, r1, r2, u1, u2, u3)
            if s >= 0:
                if _dist(s, origin, SP) <= R_margin:
                    n_in += 1
                else:
                    n_out += 1
        elif op < dN + rS * n_in:
            n_in += 1
        elif op < dN + rS * tot:
            n_out += 1
        elif op < dN + rS * tot + dS * n_in:
            n_in -= 1
        else:
            n_out -= 1
    return t + Tg, origin, n_in, n_out


@njit(cache=True)
def recurrence(lat, nb, x, SP, origin, n_out, d, r1, r2, rS, dS, u1, u2, u3,
               detect, actual, R_margin, residual, n_res, horizon, max_events):
    """Steps 3-4 on a COPY of the field. Returns (t_rec, source, dist) with
    t_rec = inf if no recurrence before horizon; dist = distance of a
    field-derived recurrence's origin from the primary origin (-1 if n/a;
    -2 if it came from a synchronous focus present at surgery)."""
    N = SP * SP
    dN = d * N
    # surgery: excise the margin
    for s in range(N):
        if _dist(s, origin, SP) <= R_margin and lat[s] != 0:
            x[lat[s]] -= 1
            x[0] += 1
            lat[s] = 0
    Tg2 = math.log(actual / detect) / (rS - dS)
    xr = n_res if residual else 0
    if xr >= detect:
        return math.log(actual / xr) / (rS - dS), SRC_RESIDUAL, -1.0
    xf = n_out
    f_origin = -2 if n_out > 0 else -1
    t = 0.0
    stop = horizon - Tg2
    ev = 0
    while ev < max_events:
        tot = xf + xr
        if tot == 0 and not np.isfinite(stop):
            # unbounded follow-up: lazy Gamma time until the next malignant birth
            pending = 0
            s = -1
            while ev < max_events:
                pending += 1
                ev += 1
                s = _step(lat, nb, x, N, r1, r2, u1, u2, u3)
                if s >= 0:
                    break
            if s < 0:
                return np.inf, SRC_CENSORED, -1.0
            t += np.random.gamma(pending, 1.0 / dN)
            f_origin = s
            xf = 1
            continue
        if tot == 0:
            rem = stop - t
            if rem <= 0.0:
                return np.inf, SRC_CENSORED, -1.0
            K = np.random.poisson(dN * rem)
            born = 0
            for j in range(1, K + 1):
                s = _step(lat, nb, x, N, r1, r2, u1, u2, u3)
                if s >= 0:
                    born = j
                    break
            ev += K if born == 0 else born
            if born == 0:
                return np.inf, SRC_CENSORED, -1.0
            t += rem * np.random.beta(born, K - born + 1)
            f_origin = s
            xf = 1
            continue
        ev += 1
        g = dN + (rS + dS) * tot
        t += -math.log(1.0 - np.random.random()) / g
        if t > stop:
            return np.inf, SRC_CENSORED, -1.0
        op = np.random.random() * g
        if op < dN:
            s = _step(lat, nb, x, N, r1, r2, u1, u2, u3)
            if s >= 0:
                if xf == 0:
                    f_origin = s
                xf += 1
        elif op < dN + rS * xf:
            xf += 1
        elif op < dN + rS * tot:
            xr += 1
        elif op < dN + rS * tot + dS * xf:
            xf -= 1
            if xf == 0:
                f_origin = -1
        else:
            xr -= 1
        if xf >= detect:
            dist = -2.0 if f_origin == -2 else (_dist(f_origin, origin, SP) if f_origin >= 0 else -1.0)
            return t + Tg2, SRC_FIELD, dist
        if xr >= detect:
            return t + Tg2, SRC_RESIDUAL, -1.0
    return np.inf, SRC_CENSORED, -1.0         # event budget exhausted: censored


@njit(parallel=True, cache=True)
def simulate_cohort(n_fields, K, base_seed, SP, d, r1, r2, rS, dS, u1, u2, u3,
                    detect, actual, R_margin, pi_neg, pi_pos, log10_nres_mean,
                    log10_nres_sd, margin_pos, horizon, max_events, use_skip, keep_foci):
    """n_fields fields x K patients. keep_foci=False discards malignant clones
    born during the growth phase (Phase 0 behaviour; regression tests only). margin_pos: int8[n_fields*K] (1 positive).
    Output columns: t_rec, source, dist, frac_type1, frac_typeS1 (field at
    surgery, before excision), n_out, t_detect, field_id, residual.
    Residual burden per patient: n_res = 10^(log10_nres_mean + log10_nres_sd*Z),
    Z ~ N(0,1), at least 1 cell (log10_nres_sd = 0 gives a fixed size)."""
    N = SP * SP
    out = np.full((n_fields * K, 9), np.nan)
    nb = neighbour_table(SP, False)
    for f in prange(n_fields):
        np.random.seed(base_seed * 1000003 + f)
        lat = np.zeros(N, np.int8)
        x = np.zeros(3, np.int64); x[0] = N
        td, origin, n_in, n_out = simulate_field(lat, nb, x, SP, d, r1, r2, rS, dS,
                                                 u1, u2, u3, detect, actual,
                                                 R_margin, max_events, use_skip)
        if not keep_foci:
            n_out = 0
        for k in range(K):
            i = f * K + k
            out[i, 7] = f
            if td < 0:
                continue                              # no cancer: row stays NaN
            pi = pi_pos if margin_pos[i] == 1 else pi_neg
            res = np.random.random() < pi
            n_res = max(1, int(round(10.0 ** (log10_nres_mean + log10_nres_sd * np.random.standard_normal()))))
            lat2 = lat.copy(); x2 = x.copy()
            tr, src, dist = recurrence(lat2, nb, x2, SP, origin, n_out, d, r1, r2, rS,
                                       dS, u1, u2, u3, detect, actual, R_margin,
                                       res, n_res, horizon, max_events)
            out[i, 0] = tr; out[i, 1] = src; out[i, 2] = dist
            out[i, 3] = x[1] / N; out[i, 4] = x[2] / N
            out[i, 5] = n_out; out[i, 6] = td; out[i, 8] = 1.0 if res else 0.0
    return out


COLS = ["t_rec", "source", "dist", "frac_type1", "frac_typeS1", "n_out", "t_detect",
        "field_id", "residual"]


def run_cohort2(params, n_fields, K=1, margin_pos=None, seed=1, SP=50, detect=None,
                actual=1e9, horizon=np.inf, max_events=10 ** 9, use_skip=True, keep_foci=True):
    """params: d, r1, r2, rS, dS, u1, u2, u3, R_margin, pi_neg, pi_pos and either
    n_res (fixed residual size) or log10_nres_mean + log10_nres_sd.
    margin_pos: array of 0/1 of length n_fields*K (default all negative).
    Returns a pandas DataFrame (one row per simulated patient)."""
    import pandas as pd
    N = SP * SP
    detect = 2 * N if detect is None else detect
    n = n_fields * K
    m = np.zeros(n, np.int8) if margin_pos is None else np.asarray(margin_pos, np.int8)
    p = params
    out = simulate_cohort(n_fields, K, seed, SP, p["d"], p["r1"], p["r2"], p["rS"], p["dS"],
                          p["u1"], p["u2"], p["u3"], int(detect), float(actual),
                          float(p.get("R_margin", 0.0)), float(p.get("pi_neg", 0.0)),
                          float(p.get("pi_pos", 0.0)),
                          float(p.get("log10_nres_mean", np.log10(p.get("n_res", 1)))),
                          float(p.get("log10_nres_sd", 0.0)), m,
                          float(horizon), int(max_events), use_skip, keep_foci)
    df = pd.DataFrame(out, columns=COLS)
    df["margin_pos"] = m
    return df
