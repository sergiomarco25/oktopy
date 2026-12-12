"""Rating rules 3.0.0, the support score ([rating] scheme = "score"; claims/RATING.md section 7): one dataset never
decides Supported or Contradicted, a firm verdict survives leaving any dataset out, and without the switch the
interval rules apply."""
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from oktopy import rating

CLAIM = SimpleNamespace(claim_id="x-C01", direction="up", paper="x", source_dataset="A", unit_of_analysis="donor",
                        regions="", cell_state="", organisms="human", null_claim=0)
COHORTS = {d: d for d in "ABCDEF"}


def _tests(zs, n=40):
    def outcome(z):  # the engine's outcomes encode the orientation
        return "reproduced" if z > 1.96 else "direction_only" if z > 0 else "contradicted" if z < -1.96 \
            else "not_reproduced"
    return pd.DataFrame([{"claim_id": CLAIM.claim_id, "dataset": d, "variant": "",
                          "outcome": outcome(z), "z": z, "p": 1e-4,
                          "template_used": "geneset_shift", "role": "cross", "region_match": "same", "n_case": n,
                          "n_ref": n, "n_tests": 1, "d_native": np.nan, "se_native": np.nan, "regions_tested": "R1"}
                         for d, z in zip("ABCDEF", zs)])


@pytest.fixture
def score(monkeypatch):
    monkeypatch.setattr(rating, "SCHEME", "score")
    return lambda zs: rating.rate_claim(CLAIM, _tests(zs), COHORTS, pd.Series(dtype=object))[0]


def test_one_dataset_is_likely_not_supported(score):
    out = score([5.0])
    assert out["verdict"] == "Likely supported" and out["score"] >= 95


def test_consistent_datasets_supported(score):
    out = score([4.0, 3.5, 4.5])
    assert out["verdict"] == "Supported" and out["score_loo_min"] >= 80 and out["n_for"] == 3


def test_pooled_without_single_significant_dataset(score):
    out = score([1.9, 1.8, 1.9, 1.7, 1.8])  # none significant alone, consistent: pooled evidence decides
    assert out["verdict"] == "Supported" and out["n_for"] == 0


def test_pattern_direction_not_detection(score, monkeypatch):
    monkeypatch.setattr(rating, "EFFECT_T", set())
    monkeypatch.setattr(rating, "PATTERN_T", {"geneset_shift"})
    out = score([1.5, 1.2, 1.7, 1.4])  # all point the claimed way, none detected: never "Likely not"
    assert out["verdict"] == "Likely supported", out["verdict"]
    assert score([3.0, 2.5, 1.2, 1.4])["verdict"] in ("Likely supported", "Supported")


def test_one_outlier_does_not_contradict(score):
    out = score([3.0, 3.0, 3.0, -6.0])
    assert out["verdict"] != "Contradicted" and out["n_against"] == 1


def test_consistent_opposite_contradicted(score):
    out = score([-4.0, -3.5, -4.5])
    assert out["verdict"] == "Contradicted" and out["score"] <= 5 and out["score_loo_max"] <= 20


def test_single_opposite_is_likely_not(score):
    assert score([-5.0])["verdict"] == "Likely not"


def test_score_monotone_and_bounded():
    se = np.array([.25, .25])
    vals = [rating.score_prob(np.array([d, d]), se) for d in (-1, -.3, 0, .3, 1)]
    assert all(0 <= v <= 1 for v in vals) and vals == sorted(vals) and abs(vals[2] - .5) < .02
    assert rating.beta_prob(5, 5) > .95 and rating.beta_prob(0, 5) < .05


def test_interval_scheme_unchanged():
    out, _ = rating.rate_claim(CLAIM, _tests([5.0]), COHORTS, pd.Series(dtype=object))
    assert rating.SCHEME == "interval" and "score" not in out


def test_other_species_rated_apart_per_model(monkeypatch):
    """[tests] cross_species with the score: one rating per target model (the [groups] contrast labels), never mixed
    with the claim's own rating, and off without the score."""
    monkeypatch.setattr(rating, "SCHEME", "score")
    sp = pd.concat([_tests([4.0, 3.5, 4.5]).assign(contrast="bleo_fibrotic_vs_control"),
                    _tests([-3.0, -2.5]).assign(contrast="silica_vs_control", dataset=["E", "F"])], ignore_index=True)
    sp["role"], sp["state_relation"] = "other_species", ["same", "same", "partial", "same", "same"]
    monkeypatch.setattr(rating, "load_species_tests", lambda: sp)
    monkeypatch.setattr(rating.cfg, "CONFIG", {"groups": {"by": {"comparison": "contrast"}, "labels": {"comparison": {
        "bleo": "mouse: bleomycin", "silica": "mouse: silica"}}}})
    claims = pd.DataFrame([vars(CLAIM)])
    out = rating.species_ratings(claims, COHORTS, pd.Series(dtype=object)).set_index("target")
    assert set(out.index) == {"mouse: bleomycin", "mouse: silica"} and set(out.facet) == {"species"}
    assert out.loc["mouse: bleomycin", "verdict"] == "Supported" and out.loc["mouse: bleomycin", "k_tests"] == 3
    assert out.loc["mouse: silica", "verdict"] in ("Contradicted", "Likely not")
    monkeypatch.setattr(rating, "SCHEME", "interval")
    assert rating.species_ratings(claims, COHORTS, pd.Series(dtype=object)) is None


def test_region_scope_claimed(monkeypatch):
    """[rating] region_scope = "claimed": a putamen claim is rated on its putamen tests only; its tests elsewhere
    are rated per other region (each region of a multi-region dataset singly), never in the claim's own rating."""
    monkeypatch.setattr(rating, "SCHEME", "score")
    monkeypatch.setattr(rating, "REGION_SCOPE", "claimed")
    monkeypatch.setattr(rating, "REGION_TARGETS", {"DLPFC": "PFC"})
    claim = SimpleNamespace(**{**vars(CLAIM), "regions": "putamen"})
    claims = pd.DataFrame([vars(claim)])
    t = _tests([4.0, 3.5, -4.0, -3.0, -3.5])
    t["region_match"] = ["same", "same", "other", "other", "other"]
    t["regions_tested"] = ["putamen", "putamen", "SN", "SN", "PFC;SN"]  # E: two regions pooled, left out
    own, elsewhere = rating.region_scope_split(claims, t)
    assert set(own.dataset) == {"A", "B"} and not elsewhere
    # E samples PFC (as DLPFC) and SN: its per-region tests come from `oktopy tests regions`
    rt = _tests([1.0, 1.0, 1.0, 1.0, -3.2, 3.1]).iloc[4:].assign(target_region=["SN", "DLPFC"], region_match="other")
    rt["dataset"] = ["E", "E"]
    monkeypatch.setattr(rating, "load_region_tests", lambda: rt)
    out = rating.region_ratings(claims, COHORTS, pd.Series(dtype=object), t).set_index("target")
    assert set(out.index) == {"SN", "PFC"} and set(out.facet) == {"region"}
    assert out.loc["SN", "k_tests"] == 3 and out.loc["SN", "verdict"] in ("Contradicted", "Likely not")
    assert out.loc["PFC", "k_tests"] == 1 and out.loc["PFC", "verdict"] == "Likely supported"
    r, _ = rating.rate_claim(claim, rating.pick_variant(own), COHORTS, pd.Series(dtype=object))
    assert r["k_tests"] == 2 and "other region" not in r["reasons"]
    # only other-region tests: Untested in its own scope, the regions it was tested in named
    _, elsewhere = rating.region_scope_split(claims, t[t.region_match.eq("other")])
    assert elsewhere == {"x-C01": ["PFC", "SN"]}
    monkeypatch.setattr(rating, "REGION_SCOPE", "pooled")
    assert rating.region_ratings(claims, COHORTS, pd.Series(dtype=object), t) is None
    assert len(rating.region_scope_split(claims, t)[0]) == 5
