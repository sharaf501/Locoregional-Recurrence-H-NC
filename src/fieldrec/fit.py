"""
fieldrec.fit -- Phase 3 pilot likelihood for locoregional recurrence.

Model: S(t | margin m) = S_F(t) * [1 - pi_m * F_R(t)]
  S_F  field-derived recurrence-free survival (simulated; script 13 grid)
  F_R  CDF of residual-disease regrowth time given residual present
  pi_m probability of residual disease for margin status m

Residual regrowth (branching-process limit). A residual clone of n cells
with birth rS = 2g and death dS = g (extinction q = 1/2 per cell) satisfies
Z(t) e^{-g t} -> W, where W = sum of k ~ Bin(n, 1-q) independent
Exponential(mean 1/(1-q)) terms, i.e. W | k ~ Gamma(k, 1/(1-q)); k = 0 means
extinction (never recurs). Time to clinical size X = 1e9 cells:
T_R = ln(X / W) / g. If n >= detect the simulator is deterministic:
T_R = ln(X / n) / g exactly. log10 n ~ Normal(mu, sd).
Checked against the full simulator in script 14.

Likelihood: patients enter at the landmark L (event-free at L) and are
followed to locoregional recurrence (event) or censoring; distant recurrence
and death are independent censoring (cause-specific likelihood). Event
contributions use the probability of recurring within +/- 0.5 month of the
recorded time.
"""
import numpy as np
from scipy import stats, optimize

X_CLIN, DETECT = 1e9, 5000
TGRID = np.arange(0.0, 121.0, 0.25)          # months


class ResidualCRN:
    """Common random numbers for residual-time Monte Carlo (smooth objective)."""
    def __init__(self, M=4000, seed=0):
        r = np.random.default_rng(seed)
        self.z = r.standard_normal(M)
        self.u = r.random(M)
        self.v = r.random(M)


def residual_cdf(g, mu, sd, crn, tgrid=TGRID, q=0.5):
    n = np.maximum(1.0, np.round(10.0 ** (mu + sd * crn.z)))
    T = np.full(len(n), np.inf)
    big = n >= DETECT
    T[big] = np.log(X_CLIN / n[big]) / g
    sm = ~big
    if sm.any():
        k = stats.binom.ppf(crn.u[sm], n[sm].astype(int), 1 - q)
        W = np.where(k > 0, stats.gamma.ppf(crn.v[sm], np.maximum(k, 1), scale=1 / (1 - q)), 0.0)
        with np.errstate(divide="ignore", over="ignore"):
            Ts = np.where(W > 0, np.log(X_CLIN / np.maximum(W, 1e-300)) / g, np.inf)
        T[sm] = Ts
    T = np.maximum(T, 0.0)
    Ts = np.sort(T)
    return np.searchsorted(Ts, tgrid, side="right") / len(T)


def field_survival(t_rec, tgrid=TGRID):
    t = np.sort(np.asarray(t_rec, float))
    return 1.0 - np.searchsorted(t, tgrid, side="right") / len(t)


def loglik(SF, FR, data, pi_neg, pi_pos, L=3.0, tgrid=TGRID):
    """data: dict with arrays time (months), loco (bool), margin_pos (bool)."""
    ll = 0.0
    for m, pi in ((False, pi_neg), (True, pi_pos)):
        S = SF * (1.0 - pi * FR)
        S = np.maximum(S, 1e-300)
        sel = data["margin_pos"] == m
        t = data["time"][sel]; ev = data["loco"][sel]
        SL = np.interp(L, tgrid, S)
        Sc = np.interp(t, tgrid, S)
        lo = np.interp(np.maximum(t - 0.5, L), tgrid, S)
        hi = np.interp(t + 0.5, tgrid, S)
        p_ev = np.maximum(lo - hi, 1e-12)
        ll += np.sum(np.where(ev, np.log(p_ev), np.log(np.maximum(Sc, 1e-300)))) - len(t) * np.log(SL)
    return ll


def _unpack(x):
    x = np.clip(x, -30, 30)
    pin = 1 / (1 + np.exp(-x[0])); pip = 1 / (1 + np.exp(-x[1]))
    mu = 7 / (1 + np.exp(-x[2])); sd = 0.05 + 2.45 / (1 + np.exp(-x[3]))
    return pin, pip, mu, sd


def profile_residual(SF, g, data, crn, L=3.0, starts=((-2, -1, 0, 0), (-3, 0, 1, -1), (-1, 1, -1, 1))):
    """Maximise over (pi_neg, pi_pos, mu, sd) for fixed field survival SF and
    growth rate g. Returns (max loglik, dict of residual params)."""
    def nll(x):
        pin, pip, mu, sd = _unpack(x)
        FR = residual_cdf(g, mu, sd, crn)
        return -loglik(SF, FR, data, pin, pip, L)
    best = None
    for s in starts:
        x0 = np.array(s, float)
        # explicit wide initial simplex: scipy's default step for a zero
        # coordinate is 0.00025, which left pi_pos stuck at 0.5 (logit 0)
        simplex = np.vstack([x0] + [x0 + 1.0 * np.eye(4)[k] for k in range(4)])
        r = optimize.minimize(nll, x0, method="Nelder-Mead",
                              options=dict(xatol=1e-3, fatol=1e-4, maxiter=1500,
                                           initial_simplex=simplex))
        if best is None or r.fun < best.fun:
            best = r
    pin, pip, mu, sd = _unpack(best.x)
    return -best.fun, dict(pi_neg=pin, pi_pos=pip, log10_nres_mean=mu, log10_nres_sd=sd)


def prepare(df, L=3.0, horizon=120.0):
    """df: patient rows with time_months, event, rec_site, margin ('negative'/'positive')."""
    d = df[df.margin.isin(["negative", "positive"]) & (df.time_months > L)].copy()
    loco = d.event.eq("recurrence") & d.rec_site.eq("locoregional")
    t = d.time_months.to_numpy().copy()
    over = t > horizon
    loco = loco.to_numpy() & ~over
    t[over] = horizon
    return dict(time=t, loco=loco, margin_pos=d.margin.eq("positive").to_numpy())


# ---------------------------------------------------------------------------
# Profile over the cached field grid (script 13)
# ---------------------------------------------------------------------------
def _grid_worker(args):
    path, dt, lu3, R, data, seed = args
    z = np.load(path)
    SF = field_survival(z["t_rec"])
    g = np.log(2) / (dt / 30.4375)
    ll, par = profile_residual(SF, g, data, ResidualCRN(4000, seed))
    return dict(dt=dt, lu3=lu3, R=R, loglik=ll, **par)


def profile_grid(data, grid_dir, grid, key, processes=2, seed=0):
    """Profile log-likelihood at every cached field grid point."""
    import pandas as pd
    from multiprocessing import get_context
    jobs = [(str(grid_dir / f"{key(dt, lu3, R)}.npz"), dt, lu3, R, data, seed) for dt, lu3, R in grid]
    with get_context("fork").Pool(processes) as pool:
        rows = pool.map(_grid_worker, jobs)
    df = pd.DataFrame(rows)
    df["dev"] = 2 * (df.loglik.max() - df.loglik)
    return df.sort_values("loglik", ascending=False).reset_index(drop=True)


# ---------------------------------------------------------------------------
# Emulator for the field survival curve S_F(t; log dt, lu3, R)
# ---------------------------------------------------------------------------
def _features(ldt, lu3, R):
    """Full cubic polynomial in standardised (log dt, lu3, R): 20 terms."""
    a = (np.atleast_1d(ldt) - np.log(35.0)) / 0.6
    b = (np.atleast_1d(lu3) + 4.75) / 0.9
    c = (np.atleast_1d(R) - 8.75) / 7.5
    cols = [np.ones_like(a)]
    base = [a, b, c]
    for i in range(3):
        cols.append(base[i])
    for i in range(3):
        for j in range(i, 3):
            cols.append(base[i] * base[j])
    for i in range(3):
        for j in range(i, 3):
            for k in range(j, 3):
                cols.append(base[i] * base[j] * base[k])
    return np.column_stack(cols)


class FieldEmulator:
    """Per-time weighted least squares on logit S_F across grid points.
    tq: emulation times (months); predictions are monotone in t (running min)
    and linearly interpolated onto TGRID."""
    def __init__(self, points, curves, n_eff, tq=np.arange(0, 121, 3.0)):
        self.tq = tq
        P = np.asarray(points, float)
        X = _features(np.log(P[:, 0]), P[:, 1], P[:, 2])
        S = np.clip(curves, 0.5 / n_eff, 1 - 0.5 / n_eff)
        Y = np.log(S / (1 - S))
        W = n_eff * S * (1 - S)                       # inverse variance of logit
        self.coef = np.empty((X.shape[1], len(tq)))
        for j in range(len(tq)):
            w = np.sqrt(W[:, j])
            self.coef[:, j] = np.linalg.lstsq(X * w[:, None], Y[:, j] * w, rcond=None)[0]

    def predict(self, dt, lu3, R, tgrid=TGRID):
        y = _features(np.log(dt), lu3, R) @ self.coef
        s = 1 / (1 + np.exp(-y[0]))
        s = np.minimum.accumulate(np.minimum(s, 1.0))
        return np.interp(tgrid, self.tq, s)


def load_grid_curves(grid_dir, grid, key, tq=np.arange(0, 121, 3.0)):
    pts, cur = [], []
    for dt, lu3, R in grid:
        z = np.load(grid_dir / f"{key(dt, lu3, R)}.npz")
        pts.append((dt, lu3, R)); cur.append(field_survival(z["t_rec"], tq))
    return np.array(pts, float), np.array(cur)


def _grid_worker_emul(args):
    em, dt, lu3, R, data, seed = args
    SF = em.predict(dt, lu3, R)
    g = np.log(2) / (dt / 30.4375)
    ll, par = profile_residual(SF, g, data, ResidualCRN(4000, seed))
    return dict(dt=dt, lu3=lu3, R=R, loglik=ll, **par)


def profile_grid_emulated(data, em, grid, processes=2, seed=0):
    import pandas as pd
    from multiprocessing import get_context
    jobs = [(em, dt, lu3, R, data, seed) for dt, lu3, R in grid]
    with get_context("fork").Pool(processes) as pool:
        rows = pool.map(_grid_worker_emul, jobs)
    df = pd.DataFrame(rows)
    df["dev"] = 2 * (df.loglik.max() - df.loglik)
    return df.sort_values("loglik", ascending=False).reset_index(drop=True)


class GridInterpolator:
    """Local (multilinear) interpolation of logit S_F over (log dt, lu3, R)
    between grid points, per follow-up month. Intended for the high-precision
    grid (1,000 independent fields per point, SE <= 0.016): exact at grid
    points, no global smoothing bias."""
    def __init__(self, points, curves, n_fields, tq=np.arange(0, 121, 1.0)):
        from scipy.interpolate import RegularGridInterpolator
        self.tq = tq
        P = np.asarray(points, float)
        self.axes = [np.unique(np.log(P[:, 0])), np.unique(P[:, 1]), np.unique(P[:, 2])]
        shape = tuple(len(a) for a in self.axes) + (len(tq),)
        S = np.clip(curves, 0.5 / n_fields, 1 - 0.5 / n_fields)
        Y = np.full(shape, np.nan)
        for p, y in zip(P, np.log(S / (1 - S))):
            idx = (np.searchsorted(self.axes[0], np.log(p[0])), np.searchsorted(self.axes[1], p[1]),
                   np.searchsorted(self.axes[2], p[2]))
            Y[idx] = y
        assert not np.isnan(Y).any(), "grid is incomplete"
        self.f = RegularGridInterpolator(self.axes, Y, method="linear")

    def predict(self, dt, lu3, R, tgrid=TGRID):
        y = self.f([[np.log(dt), lu3, R]])[0]
        s = np.minimum.accumulate(1 / (1 + np.exp(-y)))
        return np.interp(tgrid, self.tq, s)


# ---------------------------------------------------------------------------
# Derived (clinical) quantities and synthetic cohorts -- shared by scripts 18/19
# ---------------------------------------------------------------------------
def derived_quantities(row, em, crn, L=3.0, t_eval=60.0):
    """Latent (no competing events) quantities at a grid point with its
    profiled residual parameters; identical to script 17's derived()."""
    i60 = np.searchsorted(TGRID, t_eval)
    SF = em.predict(row["dt"], row["lu3"], row["R"])
    g = np.log(2) / (row["dt"] / 30.4375)
    FR = residual_cdf(g, row["log10_nres_mean"], row["log10_nres_sd"], crn)
    out = dict(field_risk60=1 - SF[i60] / np.interp(L, TGRID, SF))
    k0 = np.searchsorted(TGRID, L)
    for m, pi in (("neg", row["pi_neg"]), ("pos", row["pi_pos"])):
        SR = 1 - pi * FR
        S = SF * SR
        S_c, SF_c, SR_c = S[k0:] / S[k0], SF[k0:] / SF[k0], SR[k0:] / SR[k0]
        resid_first = np.cumsum(SF_c[:-1] * -np.diff(SR_c))
        field_first = np.cumsum(SR_c[:-1] * -np.diff(SF_c))
        j = i60 - k0 - 1
        tot = resid_first[j] + field_first[j]
        out[f"risk60_{m}"] = 1 - S_c[i60 - k0]
        out[f"resid_share_{m}"] = resid_first[j] / tot if tot > 0 else np.nan
    return out


def synthetic_cohort(truth, real, field_times, rng, L=3.0, horizon=120.0):
    """One cohort like `real` (same size and margin mix; censoring drawn from
    real's non-locoregional exit distribution) generated from `truth`
    (dt, pi_neg, pi_pos, log10_nres_mean, log10_nres_sd); field-derived
    latent times are taken from `field_times` (a fresh simulation at the
    truth, one patient per field; at least 1.5x the cohort size)."""
    from .obs import km_left_truncated
    n, n_pos = len(real["time"]), int(real["margin_pos"].sum())
    ts, S = km_left_truncated(np.full(n, L), real["time"], ~real["loco"])
    g = np.log(2) / (truth["dt"] / 30.4375)
    FR = residual_cdf(g, truth["log10_nres_mean"], truth["log10_nres_sd"],
                      ResidualCRN(40000, int(rng.integers(1 << 30))))
    pool = len(field_times)
    # margin-positive candidates in proportion to the cohort (not exactly n_pos:
    # some candidates are lost to the landmark)
    n_pos_pool = int(np.ceil(pool * n_pos / n))
    mpos = np.r_[np.ones(n_pos_pool, bool), np.zeros(pool - n_pos_pool, bool)]
    u = rng.random(pool)
    TR = np.interp(u, FR, TGRID, right=np.inf); TR[u > FR[-1]] = np.inf
    TR[rng.random(pool) >= np.where(mpos, truth["pi_pos"], truth["pi_neg"])] = np.inf
    T = np.minimum(field_times, TR)
    uc = rng.random(pool)
    idx = np.searchsorted(-S, -uc, side="left")
    C = np.where(idx < len(ts), ts[np.minimum(idx, len(ts) - 1)], real["time"].max())
    time = np.minimum(T, C); loco = T <= C
    ok = time > L
    pos = np.where(ok & mpos)[0][:n_pos]; neg = np.where(ok & ~mpos)[0][: n - n_pos]
    if len(pos) < n_pos or len(neg) < n - n_pos:
        raise RuntimeError("field_times pool too small for the cohort")
    k = np.r_[pos, neg]
    return dict(time=np.minimum(time[k], horizon), loco=loco[k] & (time[k] <= horizon),
                margin_pos=mpos[k])


# ---------------------------------------------------------------------------
# Residual probability depending on covariates: logit pi_i = X_i . beta
# ---------------------------------------------------------------------------
def prepare_X(df, covariates, L=3.0, horizon=120.0):
    """Like prepare(), plus a design matrix X (intercept + covariates, all 0/1)
    and the index of each patient's covariate pattern."""
    d = df[df.margin.isin(["negative", "positive"]) & (df.time_months > L)].copy()
    loco = (d.event.eq("recurrence") & d.rec_site.eq("locoregional")).to_numpy()
    t = d.time_months.to_numpy().copy()
    over = t > horizon
    loco = loco & ~over
    t[over] = horizon
    cols = {"margin_pos": d.margin.eq("positive"),
            "adj_rt_yes": d.get("adj_rt", pd_series_false(d)).eq("yes"),
            "adj_rt_unknown": d.get("adj_rt", pd_series_false(d)).eq("unknown"),
            "advanced_stage": d.stage.astype(str).isin(["III", "IV"]),
            "oral_cavity": d.get("subsite", pd_series_false(d)).astype(str).str.lower()
                             .str.replace("_", " ").eq("oral cavity")}
    X = np.column_stack([np.ones(len(d))] + [cols[c].to_numpy().astype(float) for c in covariates])
    pats, pidx = np.unique(X, axis=0, return_inverse=True)
    return dict(time=t, loco=loco, margin_pos=d.margin.eq("positive").to_numpy(), X=X,
                patterns=pats, pattern_idx=pidx.ravel(), names=["intercept"] + list(covariates))


def pd_series_false(d):
    import pandas as pd
    return pd.Series("no", index=d.index)


def loglik_X(SF, FR, data, beta, L=3.0, tgrid=TGRID):
    pis = 1 / (1 + np.exp(-(data["patterns"] @ beta)))
    ll = 0.0
    for k, pi in enumerate(pis):
        sel = data["pattern_idx"] == k
        S = np.maximum(SF * (1.0 - pi * FR), 1e-300)
        t = data["time"][sel]; ev = data["loco"][sel]
        SL = np.interp(L, tgrid, S)
        Sc = np.interp(t, tgrid, S)
        lo = np.interp(np.maximum(t - 0.5, L), tgrid, S)
        hi = np.interp(t + 0.5, tgrid, S)
        p_ev = np.maximum(lo - hi, 1e-12)
        ll += np.sum(np.where(ev, np.log(p_ev), np.log(np.maximum(Sc, 1e-300)))) - len(t) * np.log(SL)
    return ll


def profile_residual_X(SF, g, data, crn, L=3.0, n_starts=3, seed=0):
    """Maximise over beta (logit pi coefficients, bounded to [-8, 8]) and the
    residual-size distribution for fixed SF, g."""
    k = data["patterns"].shape[1]
    def unpack(x):
        beta = 8 * np.tanh(x[:k] / 8)
        mu = 7 / (1 + np.exp(-np.clip(x[k], -30, 30)))
        sd = 0.05 + 2.45 / (1 + np.exp(-np.clip(x[k + 1], -30, 30)))
        return beta, mu, sd
    def nll(x):
        beta, mu, sd = unpack(x)
        return -loglik_X(SF, residual_cdf(g, mu, sd, crn), data, beta, L)
    rng = np.random.default_rng(seed)
    best = None
    for s in range(n_starts):
        x0 = np.zeros(k + 2); x0[0] = np.log(0.15 / 0.85); x0[k] = [0.0, 1.0, -1.0][s % 3]
        x0[:k] += rng.normal(0, 0.3, k) * (s > 0)
        simplex = np.vstack([x0] + [x0 + 1.0 * np.eye(k + 2)[j] for j in range(k + 2)])
        r = optimize.minimize(nll, x0, method="Nelder-Mead",
                              options=dict(xatol=1e-3, fatol=1e-4, maxiter=300 * (k + 2),
                                           initial_simplex=simplex))
        if best is None or r.fun < best.fun:
            best = r
    beta, mu, sd = unpack(best.x)
    out = {f"beta_{n}": b for n, b in zip(data["names"], beta)}
    out.update(log10_nres_mean=mu, log10_nres_sd=sd)
    return -best.fun, out


def _grid_worker_X(args):
    em, dt, lu3, R, data, seed = args
    SF = em.predict(dt, lu3, R)
    g = np.log(2) / (dt / 30.4375)
    ll, par = profile_residual_X(SF, g, data, ResidualCRN(4000, seed), seed=seed)
    return dict(dt=dt, lu3=lu3, R=R, loglik=ll, **par)


def profile_grid_X(data, em, grid, processes=2, seed=0):
    import pandas as pd
    from multiprocessing import get_context
    jobs = [(em, dt, lu3, R, data, seed) for dt, lu3, R in grid]
    with get_context("fork").Pool(processes) as pool:
        rows = pool.map(_grid_worker_X, jobs)
    df = pd.DataFrame(rows)
    df["dev"] = 2 * (df.loglik.max() - df.loglik)
    return df.sort_values("loglik", ascending=False).reset_index(drop=True)


def synthetic_cohort_X(beta, mu, sd, dt, real, field_times, rng, L=3.0, horizon=120.0):
    """Cohort like `real` (prepare_X output) generated from the covariate
    model: patients' covariate rows are resampled from `real` (so the margin /
    RT / stage mix is reproduced in expectation), pi_i = expit(X_i beta),
    residual times from the branching formula, censoring from real's
    non-locoregional exit distribution, field times from `field_times`."""
    from .obs import km_left_truncated
    n = len(real["time"])
    ts, S = km_left_truncated(np.full(n, L), real["time"], ~real["loco"])
    g = np.log(2) / (dt / 30.4375)
    FR = residual_cdf(g, mu, sd, ResidualCRN(40000, int(rng.integers(1 << 30))))
    pool = len(field_times)
    rows = rng.integers(0, n, pool)
    X = real["X"][rows]
    pi = 1 / (1 + np.exp(-(X @ beta)))
    u = rng.random(pool)
    TR = np.interp(u, FR, TGRID, right=np.inf); TR[u > FR[-1]] = np.inf
    TR[rng.random(pool) >= pi] = np.inf
    T = np.minimum(field_times, TR)
    uc = rng.random(pool)
    idx = np.searchsorted(-S, -uc, side="left")
    C = np.where(idx < len(ts), ts[np.minimum(idx, len(ts) - 1)], real["time"].max())
    time = np.minimum(T, C); loco = T <= C
    keep = np.where(time > L)[0][:n]
    if len(keep) < n:
        raise RuntimeError("field_times pool too small for the cohort")
    Xk = X[keep]
    pats, pidx = np.unique(Xk, axis=0, return_inverse=True)
    return dict(time=np.minimum(time[keep], horizon), loco=loco[keep] & (time[keep] <= horizon),
                margin_pos=Xk[:, 1] > 0, X=Xk, patterns=pats, pattern_idx=pidx.ravel(),
                names=real["names"])


def model_loco_cif(dt, lu3, R, pi, mu, sd, em, crn, comp_time, comp_event, grid, L=3.0):
    """Model-implied cumulative incidence of locoregional recurrence on `grid`
    (months), conditional on event-free at L, with competing events
    (distant recurrence, death) taken from the cohort's own Kaplan-Meier
    (locoregional events and censoring treated as censored)."""
    from .obs import km_left_truncated, step_eval
    SF = em.predict(dt, lu3, R)
    g = np.log(2) / (dt / 30.4375)
    S = SF * (1 - pi * residual_cdf(g, mu, sd, crn))
    S = np.interp(grid, TGRID, S) / np.interp(L, TGRID, S)
    ts, Sc = km_left_truncated(np.full(len(comp_time), L), comp_time, comp_event)
    sc = step_eval(ts, Sc, grid, left=True)
    return np.r_[0, np.cumsum(sc[1:] * -np.diff(S))]


def aj_loco_cif(time, loco, comp, grid):
    """Aalen-Johansen CIF of locoregional recurrence (everyone at risk from the
    landmark; time in months)."""
    ts = np.unique(time[loco | comp]); S = 1.0; cif = 0.0; out = []; k = 0
    for g_ in grid:
        while k < len(ts) and ts[k] <= g_:
            n = np.sum(time >= ts[k]); dl = np.sum((time == ts[k]) & loco)
            dd = np.sum((time == ts[k]) & (loco | comp))
            cif += S * dl / n; S *= 1 - dd / n; k += 1
        out.append(cif)
    return np.array(out)
