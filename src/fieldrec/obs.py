"""
fieldrec.obs -- observation model linking simulated locoregional recurrence
times to the clinical cumulative incidence of locoregional recurrence in the
presence of competing events (distant recurrence, death without recurrence).

Assumption: the latent locoregional time T (from the simulator) is
independent of the latent competing time C, whose survival S_C is estimated
non-parametrically from the cohort itself (Kaplan-Meier with delayed entry,
treating locoregional events and censoring as censored). Then

    CIF_loco(t | event-free at landmark L)
        = E[ 1{L < T <= t} * S_C(T-) ] / P(T > L)          (S_C(L) = 1)

which is estimated by averaging over simulated patients.
"""
import numpy as np


def km_left_truncated(entry, time, event):
    """Kaplan-Meier with delayed entry. Returns (event_times, S after each)."""
    entry = np.asarray(entry, float); time = np.asarray(time, float)
    event = np.asarray(event, bool)
    ts = np.unique(time[event])
    S = np.empty(len(ts)); s = 1.0
    for k, t in enumerate(ts):
        n = np.sum((entry < t) & (time >= t))
        dk = np.sum((time == t) & event)
        if n > 0:
            s *= 1.0 - dk / n
        S[k] = s
    return ts, S


def step_eval(ts, S, t, left=True):
    """Evaluate a right-continuous KM step function at t (S(t-) if left)."""
    t = np.atleast_1d(np.asarray(t, float))
    idx = np.searchsorted(ts, t, side="left" if left else "right") - 1
    out = np.where(idx >= 0, S[np.clip(idx, 0, None)], 1.0)
    return out


def competing_survival(entry, time, cause, competing=("distant", "death", "site unknown",
                                                      "intrathoracic")):
    """KM survival of the competing (non-locoregional) events."""
    cause = np.asarray(cause)
    ev = np.isin(cause, competing)
    return km_left_truncated(entry, time, ev)


def loco_cif_from_sim(t_sim, grid, comp_ts, comp_S, landmark=0.0):
    """Model-implied cumulative incidence of locoregional recurrence on grid,
    conditional on being event-free at `landmark`. t_sim: simulated
    locoregional times (np.inf = none within horizon)."""
    t_sim = np.asarray(t_sim, float)
    alive = t_sim > landmark
    p_alive = alive.mean()
    if p_alive == 0:
        return np.full(len(grid), np.nan)
    T = t_sim[alive & np.isfinite(t_sim)]
    sc = step_eval(comp_ts, comp_S, T, left=True)
    order = np.argsort(T)
    T, sc = T[order], sc[order]
    cum = np.cumsum(sc) / alive.sum()
    k = np.searchsorted(T, grid, side="right") - 1
    return np.where(k >= 0, cum[np.clip(k, 0, None)], 0.0)
