"""Rating rules 2.1.0: the robustness domain and the age-confounding flag (claims/RATING.md section 4), switched on with
[rating] robustness. The primary test keeps the verdict; a same-question method that passed its shuffled-label check
and loses every reproduction lowers certainty by one; gains, camera and uncalibrated methods never count; without the
switch nothing changes."""
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from oktopy import multiverse as mv
from oktopy import rating

CLAIM = SimpleNamespace(claim_id="x-C01", direction="up", paper="x", source_dataset="A", unit_of_analysis="donor",
                        regions="", cell_state="", organisms="human", null_claim=0)
COHORTS = {d: d for d in "ABCDE"}


def _tests(datasets=("A", "B", "C", "D"), z=3.0, n=40):  # SMD 0.67, no upgrade; 4 datasets: narrow prediction interval
    return pd.DataFrame([{"claim_id": CLAIM.claim_id, "dataset": d, "variant": "", "outcome": "reproduced", "z": z,
                          "p": 1e-4, "template_used": "geneset_shift", "role": "cross", "region_match": "same",
                          "n_case": n, "n_ref": n, "n_tests": 1, "d_native": np.nan, "se_native": np.nan,
                          "regions_tested": "R1"} for d in datasets])


def _agree(rows):
    """Agreement rows as `oktopy multiverse summary` writes them, run through the rating's filter."""
    base = {"mode": "cross", "claim_id": CLAIM.claim_id, "variant": "", "contrast": "X_vs_control",
            "template_used": "geneset_shift", "outcome_primary": "reproduced", "method_calibrated": True,
            "age_r": 0.0}
    return pd.DataFrame([{**base, **r} for r in rows])


@pytest.fixture
def robust(monkeypatch, tmp_path):
    """Switch robustness on with an agreement table; returns a function that rates the claim."""
    monkeypatch.setattr(rating, "ROBUSTNESS", True)

    def rate(rows, tests=None):
        f = tmp_path / "agreement.tsv"
        _agree(rows).to_csv(f, sep="\t", index=False)
        rating.load_agreement(f)
        out, flags = rating.rate_claim(CLAIM, _tests() if tests is None else tests, COHORTS, pd.Series(dtype=object))
        return out, flags[0]
    yield rate
    rating.AGREE.clear()


def _off():
    out, flags = rating.rate_claim(CLAIM, _tests(), COHORTS, pd.Series(dtype=object))
    return out, flags[0]


def test_same_question_methods_agree_between_modules():
    assert rating.SAME_QUESTION == mv.SAME_QUESTION
    assert "camera" not in rating.SAME_QUESTION and set(rating.SAME_QUESTION) < set(mv.SENSITIVITY)


def test_off_by_default_changes_nothing():
    assert rating.ROBUSTNESS is False  # the example project does not switch it on
    out, flags = _off()
    assert "robustness" not in out and "rob_flag" not in flags
    assert out["verdict"] == "Supported" and out["certainty"] == "High"


def test_lost_everywhere_lowers_certainty_by_one(robust):
    base, _ = _off()
    lost = [{"method": "donor_score_adjusted", "dataset": d, "outcome_method": "not_reproduced"} for d in "ABCD"]
    out, _ = robust(lost)
    assert out["verdict"] == base["verdict"] == "Supported"
    assert out["robustness"] == -1 and out["certainty"] == "Moderate"
    assert "robustness: the covariate-adjusted donor score reproduces the claim in none" in out["reasons"]
    keys = list(out)
    assert keys.index("robustness") == keys.index("dependence") + 1


def test_kept_in_one_dataset_is_robust(robust):
    rows = [{"method": "donor_score_adjusted", "dataset": d, "outcome_method": o}
            for d, o in (("A", "not_reproduced"), ("B", "reproduced"), ("C", "not_reproduced"), ("D", "not_reproduced"))]
    out, _ = robust(rows)
    assert out["robustness"] == 0 and out["certainty"] == "High"


def test_only_checked_datasets_count(robust):
    """The method was checked (calibrated) only in A, where it loses: lost everywhere it could be checked."""
    rows = [{"method": "limma_voom", "dataset": "A", "outcome_method": "not_reproduced"},
            {"method": "limma_voom", "dataset": "B", "outcome_method": "reproduced", "method_calibrated": False}]
    out, _ = robust(rows)
    assert out["robustness"] == -1 and "limma-voom" in out["reasons"] and "(A)" in out["reasons"]


def test_camera_gains_and_untestable_rows_never_count(robust):
    rows = [{"method": "camera", "dataset": d, "outcome_method": "not_reproduced"} for d in "ABC"]
    rows += [{"method": "propeller", "dataset": "A", "outcome_method": "not_testable"}]
    rows += [{"method": "deseq2", "dataset": "E", "outcome_primary": "not_reproduced", "outcome_method": "reproduced"}]
    out, _ = robust(rows)
    assert out["robustness"] == 0 and out["certainty"] == "High" and "robustness" not in out["reasons"]


def test_age_confounding_is_risk_of_bias_not_indirectness(robust):
    """A, B and C (75% of the weight) correlate with age and lose the reproduction with adjustment; D keeps it, so
    the robustness domain is not triggered, but risk of bias is."""
    rows = [{"method": "donor_score_adjusted", "dataset": "A", "outcome_method": "not_reproduced", "age_r": -0.6},
            {"method": "donor_score_adjusted", "dataset": "B", "outcome_method": "not_reproduced", "age_r": 0.8},
            {"method": "donor_score_adjusted", "dataset": "C", "outcome_method": "not_reproduced", "age_r": 0.5},
            {"method": "donor_score_adjusted", "dataset": "D", "outcome_method": "reproduced", "age_r": 0.1}]
    out, flags = robust(rows)
    assert out["robustness"] == 0 and out["rob"] == -1 and out["indirectness"] == 0
    assert "75% of weight" in out["reasons"] and "(A, B, C)" in out["reasons"]
    assert flags.set_index("dataset").rob_flag.to_dict() == {"A": "confounded with age", "B": "confounded with age",
                                                            "C": "confounded with age", "D": ""}
    weak = [dict(r, age_r=0.3) for r in rows]  # below confound_r: no flag
    out, flags = robust(weak)
    assert out["rob"] == 0 and not flags.rob_flag.ne("").any()


def test_missing_agreement_table_stops_with_a_hint(monkeypatch, tmp_path):
    with pytest.raises(SystemExit, match="oktopy multiverse summary"):
        rating.load_agreement(tmp_path / "none.tsv")


def test_confounding_reads_donors_once(monkeypatch):
    from oktopy import retest as rt
    rng = np.random.default_rng(0)
    donors = [f"d{i}" for i in range(20)]
    age = np.r_[rng.normal(80, 3, 10), rng.normal(65, 3, 10)]
    ut = pd.DataFrame({"donor": donors * 2, "age": np.r_[age, age].astype(str),
                       "X_vs_control": (["case"] * 10 + ["ref"] * 10) * 2,
                       "Y_vs_control": ([""] * 5 + ["case"] * 5 + ["ref"] * 10) * 2},
                      index=[f"{d}|{r}" for r in ("R1", "R2") for d in donors])
    monkeypatch.setattr(rt, "unit_table", lambda ds: ut)
    rows = {r["contrast"]: r for r in mv.confounding("A")}
    x = (np.arange(20) < 10).astype(float)
    assert rows["X_vs_control"]["n_donors"] == 20
    assert rows["X_vs_control"]["age_r"] == pytest.approx(np.corrcoef(x, age)[0, 1])
    assert rows["Y_vs_control"]["n_donors"] == 15
    get = mv.age_r_of(list(rows.values()))
    assert get("A", "X_vs_control+Y_vs_control") == max(rows["X_vs_control"]["age_r"], rows["Y_vs_control"]["age_r"],
                                                        key=abs)
    assert np.isnan(get("A", "Z_vs_control")) and np.isnan(get("B", "X_vs_control"))


def test_contrasts_defined_by_age_are_not_flagged(robust):
    """|r| >= defining_r: an age contrast, which the adjusted score does not adjust for age; no age-confounding flag."""
    from oktopy import multiverse as mv
    assert rating.THRESH["defining_r"] == mv.DEFINING_R
    rows = [{"method": "donor_score_adjusted", "dataset": d, "outcome_method": "not_reproduced", "age_r": 0.97}
            for d in "ABC"] + [{"method": "donor_score_adjusted", "dataset": "D", "outcome_method": "reproduced"}]
    out, flags = robust(rows)
    assert out["rob"] == 0 and not flags.rob_flag.ne("").any()
