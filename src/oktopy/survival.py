"""Survival association for claims about outcome (opt-in: [tests] survival, with a [survival] block).

Why this module exists: `pathology_correlation` correlates a per-donor score with a continuous covariate
(Spearman along the stage). Survival is not that. It is time-to-event with censoring: a donor still alive at
last follow-up has a time that is a lower bound, not a value. Correlating a score against follow-up time
treats those bounds as observations and gives a wrong answer rather than no answer, which is worse than
declaring the claim untested.

The test here is the Cox proportional-hazards score test for a single covariate (Breslow handling of ties).
It needs only numpy and scipy, so it adds no dependency, and for a binary covariate it is the log-rank test.

Sign convention, which is the opposite of the hazard's: `effect` and `z` are positive when a HIGHER covariate
goes with LONGER survival. Claims in these projects are written "along overall survival", where
associated_pos means longer survival, so this keeps the claim's direction and the test's sign in step.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

__all__ = ["cox_score_test", "survival_values", "SURVIVAL_MIN_EVENTS", "SURVIVAL_MIN_DONORS"]

# A Cox score test on a handful of events is noise. These are the floors below which the test is not run;
# they mirror the floors the group tests use (3 donors a side, 6 donors along the stage).
SURVIVAL_MIN_DONORS = 10
SURVIVAL_MIN_EVENTS = 5


def cox_score_test(time, event, x):
    """Cox score test of covariate `x` against time-to-event (`time`, `event`: 1 = event, 0 = censored).

    Returns (z, p, events, n) with z positive when a higher `x` goes with LONGER survival (lower hazard).
    Returns (nan, nan, events, n) when there is nothing to test: no events, no variation in `x`, or a
    degenerate variance.
    """
    t = np.asarray(time, dtype=float)
    d = np.asarray(event, dtype=float)
    v = np.asarray(x, dtype=float)
    ok = np.isfinite(t) & np.isfinite(d) & np.isfinite(v) & (t > 0)
    t, d, v = t[ok], d[ok], v[ok]
    n, n_ev = len(t), int(d.sum())
    if n_ev == 0 or n == 0 or np.allclose(v, v[0]):
        return np.nan, np.nan, n_ev, n
    order = np.argsort(t, kind="mergesort")
    t, d, v = t[order], d[order], v[order]
    U = 0.0
    V = 0.0
    for tt in np.unique(t[d == 1]):
        at_risk = t >= tt            # sorted, so this is a suffix
        dies = (t == tt) & (d == 1)
        k = int(dies.sum())
        xr = v[at_risk]
        if xr.size == 0:
            continue
        mean = xr.mean()
        var = xr.var()               # population variance over the risk set (Breslow)
        U += v[dies].sum() - k * mean
        V += k * var
    if not np.isfinite(V) or V <= 0:
        return np.nan, np.nan, n_ev, n
    z_hazard = U / np.sqrt(V)
    p = 2.0 * stats.norm.sf(abs(z_hazard))
    # flip: positive means longer survival, matching "along overall survival"
    return -float(z_hazard), float(p), n_ev, n


def survival_values(meta: pd.DataFrame, spec: dict):
    """Pull (time, event) out of a unit table using the [survival] config block.

    `spec` names the columns: time, event, and optionally event_values (strings counted as an event).
    Returns a DataFrame indexed like `meta` with columns time and event, rows without both dropped.
    Returns None when the dataset's unit table does not carry the columns, which is the usual reason a
    survival claim is not testable in a given dataset.
    """
    tcol, ecol = str(spec.get("time", "")), str(spec.get("event", ""))
    if not tcol or tcol not in meta.columns or not ecol or ecol not in meta.columns:
        return None
    t = pd.to_numeric(meta[tcol], errors="coerce")
    raw = meta[ecol]
    vals = spec.get("event_values")
    if vals:
        e = raw.astype(str).str.strip().str.lower().isin([str(x).strip().lower() for x in vals]).astype(float)
        e[raw.isna()] = np.nan
    else:
        e = pd.to_numeric(raw, errors="coerce")
    out = pd.DataFrame({"time": t, "event": e}, index=meta.index).dropna()
    out = out[out.time > 0]
    return out if len(out) else None
