"""The Cox score test behind survival claims, and the guarantee that it changes nothing when switched off.

Survival is time-to-event with censoring, so the engine cannot answer a survival claim by correlating a score
with follow-up time. These tests pin the three things that matter: the statistic agrees with an independent
implementation, its sign follows the claim's wording ("along overall survival", positive = longer survival),
and with [tests] survival absent the code path is unreachable so every other field's output is untouched.
"""
import numpy as np
import pandas as pd
import pytest
from scipy import stats

from oktopy.survival import (SURVIVAL_MIN_DONORS, SURVIVAL_MIN_EVENTS, cox_score_test,
                             survival_values)


def _weibullish(rng, n, beta, x, censor=0.0):
    """Times from a proportional-hazards model with log-hazard beta*x, optionally right-censored."""
    t = np.exp(-beta * x + rng.normal(scale=0.3, size=n))
    d = np.ones(n) if censor == 0 else (rng.random(n) > censor).astype(float)
    return t, d


def test_matches_scipy_logrank_for_a_binary_covariate():
    """For a two-group covariate the Cox score test IS the log-rank test; scipy has one, so compare."""
    rng = np.random.default_rng(3)
    for _ in range(5):
        n = 120
        g = rng.integers(0, 2, n).astype(float)
        t, d = _weibullish(rng, n, -0.8, g, censor=0.25)
        z, p, n_ev, _ = cox_score_test(t, d, g)
        a = stats.CensoredData(uncensored=t[(g == 0) & (d == 1)], right=t[(g == 0) & (d == 0)])
        b = stats.CensoredData(uncensored=t[(g == 1) & (d == 1)], right=t[(g == 1) & (d == 0)])
        ref = stats.logrank(a, b)
        assert z == pytest.approx(ref.statistic, abs=1e-8)
        assert p == pytest.approx(ref.pvalue, rel=1e-8)
        assert n_ev == int(d.sum())


def test_sign_follows_the_claim_wording_not_the_hazard():
    """Claims read "along overall survival": positive must mean LONGER survival, i.e. a lower hazard."""
    rng = np.random.default_rng(0)
    n = 200
    x = rng.normal(size=n)
    protective, d = _weibullish(rng, n, -1.5, x)      # high x -> long time
    harmful, _ = _weibullish(rng, n, 1.5, x)          # high x -> short time
    assert cox_score_test(protective, d, x)[0] > 0
    assert cox_score_test(harmful, d, x)[0] < 0


def test_censoring_is_not_treated_as_an_observation():
    """The point of the module: a correlation against follow-up time gets this wrong, the score test does not.

    Everyone with a high score is censored early (still alive at a short follow-up); everyone with a low score
    is observed to die later. Raw follow-up time correlates strongly and negatively with the score, so Spearman
    reports "high score, shorter survival" with a tiny p value. But nobody with a high score has been seen to
    die at all, so there is no evidence either way, and the score test says so by declining: at the only event
    time the risk set holds just the low-score arm, the covariate does not vary, and there is nothing to test.
    Declining is the correct answer here, and it is the one a correlation cannot give.
    """
    x = np.r_[np.ones(40), np.zeros(40)]
    time = np.r_[np.full(40, 1.0), np.full(40, 5.0)]
    event = np.r_[np.zeros(40), np.ones(40)]          # high-score arm entirely censored
    rho, p_spearman = stats.spearmanr(x, time)
    assert rho < 0 and p_spearman < 1e-10             # the naive answer: "high score, shorter survival"
    z, p, n_ev, n = cox_score_test(time, event, x)
    assert np.isnan(z) and np.isnan(p)                # the score test declines instead
    assert n_ev == 40 and n == 80                     # and still reports what it saw


def test_censored_and_observed_arms_are_weighted_by_who_is_still_at_risk():
    """A softer version: both arms have events, but the high-score arm is heavily censored early.

    Spearman on raw time is dominated by the censored short times. The score test uses only the comparisons
    that censoring leaves intact, so it reaches a weaker conclusion from the same data.
    """
    rng = np.random.default_rng(11)
    x = np.r_[np.ones(60), np.zeros(60)]
    time = np.r_[rng.uniform(0.5, 1.5, 60), rng.uniform(4.0, 6.0, 60)]
    event = np.r_[np.zeros(60), np.ones(60)]
    event[:6] = 1.0                                   # six of the high-score arm are observed to die early
    _, p_spearman = stats.spearmanr(x, time)
    z, p, _, _ = cox_score_test(time, event, x)
    assert p_spearman < 1e-20
    assert np.isfinite(z) and p > p_spearman          # less certain than the correlation claims to be


def test_returns_nothing_to_test_rather_than_a_number():
    n = 50
    rng = np.random.default_rng(1)
    t = np.exp(rng.normal(size=n))
    x = rng.normal(size=n)
    assert np.isnan(cox_score_test(t, np.zeros(n), x)[0])        # no events
    assert np.isnan(cox_score_test(t, np.ones(n), np.ones(n))[0])  # no variation in the covariate


def test_survival_values_reads_the_unit_table_or_declines():
    meta = pd.DataFrame({"os_time": [1.0, 2.0, np.nan, 4.0], "os_event": [1, 0, 1, "x"]},
                        index=list("abcd"))
    out = survival_values(meta, {"time": "os_time", "event": "os_event"})
    assert list(out.index) == ["a", "b"]                          # nan time and unparsable event dropped
    assert survival_values(meta, {"time": "missing", "event": "os_event"}) is None
    assert survival_values(meta, {}) is None


def test_event_values_maps_strings():
    meta = pd.DataFrame({"t": [1.0, 2.0, 3.0], "status": ["DECEASED", "LIVING", "deceased"]})
    out = survival_values(meta, {"time": "t", "event": "status", "event_values": ["deceased"]})
    assert list(out.event) == [1.0, 0.0, 1.0]


def test_floors_are_stated_not_implied():
    """The thresholds are policy, not accident: a Cox test on a handful of events is noise."""
    assert SURVIVAL_MIN_DONORS >= 10
    assert SURVIVAL_MIN_EVENTS >= 5


def test_off_by_default_so_other_fields_are_untouched():
    """With no [tests] survival the contrast code is None, so no claim can route to the survival branch."""
    from oktopy import retest
    if retest.SURVIVAL_CONTRAST is None:
        assert retest.SURVIVAL_SPEC == {}
    else:                                   # a project that switched it on must also name the columns
        assert retest.SURVIVAL_SPEC.get("time") and retest.SURVIVAL_SPEC.get("event")


def test_gene_claims_reach_the_cox_test_without_an_edger_fit(monkeypatch):
    """0.13.0 fix: survival is not a group contrast, so no edgeR table exists for it; gene_level_test used to skip
    the claim there, and no gene-based survival claim was ever tested. Now it goes to the donor score's Cox test,
    and one gene is enough."""
    from oktopy import retest
    rng = np.random.default_rng(3)
    n = 120
    units = [f"d{i}|R" for i in range(n)]
    expr = rng.normal(size=n)
    time = rng.exponential(np.exp(expr))  # higher expression -> longer survival
    event = (rng.random(n) < 0.7).astype(int)
    zt = pd.DataFrame([expr, rng.normal(size=n)], index=["SPARC", "OTHER"], columns=units)
    ut = pd.DataFrame({"os_days": time, "os_event": event}, index=units)
    monkeypatch.setattr(retest, "SURVIVAL_CONTRAST", "survival")
    monkeypatch.setattr(retest, "SURVIVAL_SPEC", {"time": "os_days", "event": "os_event"})
    monkeypatch.setattr(retest, "unit_logcpm_z", lambda ds, reg, cls: zt)
    monkeypatch.setattr(retest, "unit_table", lambda ds: ut)
    monkeypatch.setattr(retest, "de_table", lambda *a: pytest.fail("survival must not need an edgeR table"))
    df = retest.gene_level_test("ds", ["R"], ["ALL"], "survival", {"SPARC": 1})
    assert len(df) == 1 and df.z.iloc[0] > 3 and df.n_genes.iloc[0] == 1  # longer survival, as claimed
    df = retest.gene_level_test("ds", ["R"], ["ALL"], "survival", {"SPARC": -1})  # claimed shorter: opposite sign
    assert df.z.iloc[0] < -3
