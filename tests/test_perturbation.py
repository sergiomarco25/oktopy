"""Phase 7c perturbations (oktopy.perturbation): the replay recomputes the donor score and CLR composition statistics
exactly as the re-test computes them, so with every donor kept it gives the re-test's z; dropping units changes them."""
import numpy as np
import pandas as pd
import pytest

from oktopy import perturbation as pt
from oktopy import retest as rt


def _units(n_case=8, n_ref=8, regions=("R1", "R2")):
    donors = [f"d{i}" for i in range(n_case + n_ref)]
    rows = [{"unit": f"{d}|{r}", "donor": d, "region": r, "X_vs_control": "case" if i < n_case else "ref"}
            for r in regions for i, d in enumerate(donors)]
    return pd.DataFrame(rows).set_index("unit")


@pytest.fixture
def fake(monkeypatch):
    rng = np.random.default_rng(3)
    ut = _units()
    genes = [f"G{i}" for i in range(30)]
    lc = pd.DataFrame(rng.normal(size=(30, len(ut))), index=genes, columns=ut.index)
    lc.loc["G1", ut.X_vs_control.eq("case").values] += 1.0          # a shift in cases
    def zt_of(reg):  # one region's units, z-scored per gene as retest.unit_logcpm_z does
        x = lc.loc[:, lc.columns.str.endswith("|" + reg)]
        return x.sub(x.mean(1), axis=0).div(x.std(1), axis=0)
    cells = []
    for u, r in ut.iterrows():
        k = 30 + int(rng.integers(0, 20))
        share = 0.4 if r.X_vs_control == "case" else 0.2
        cls = rng.choice(["A", "B", "C"], size=k, p=[share, 0.5 - share / 2, 0.5 - share / 2])
        cells += [{"donor": r.donor, "region": r.region, "cell_class": c} for c in cls]
    obs = pd.DataFrame(cells)
    meta = ut[["donor", "region", "X_vs_control"]].copy()
    monkeypatch.setattr(rt, "unit_logcpm_z", lambda ds, reg, cls: zt_of(reg))
    monkeypatch.setattr(rt, "unit_table", lambda ds: ut)
    monkeypatch.setattr(rt, "cell_obs", lambda ds: obs)
    monkeypatch.setattr(rt, "unit_meta", lambda ds: meta)
    return ut


def test_replay_with_all_donors_equals_the_retest(fake):
    d = pt.Data("fake")
    keep = set(fake.index)
    genes = {"G1": 1, "G2": 1, "G3": -1}
    ref = rt.donor_score_test("fake", "R1", "ALL", "X_vs_control", genes)
    z, p, n = d.score_stat({"region": "R1", "cls": "ALL", "contrast": "X_vs_control", "genes": genes}, keep)
    assert z == pytest.approx(ref["z"]) and p == pytest.approx(ref["p"]) and n == ref["n_case"] + ref["n_ref"]
    _ = d.meta
    comp = rt.composition_test("fake", ["R1", "R2"], ["A", "B"], "X_vs_control", 1)
    got = d.comp_stats({"regions": ["R1", "R2"], "classes": ["A", "B"], "contrast": "X_vs_control"}, keep)
    assert len(got) == len(comp)
    assert np.allclose([g[0] for g in got], comp.z) and np.allclose([g[1] for g in got], comp.p)
    rec = {"entries": [{"kind": "comp", "regions": ["R1", "R2"], "classes": ["A"], "contrast": "X_vs_control"}],
           "expected": 1}
    z, p, o = d.replay(rec, keep, null_claim=False)
    sub = comp[comp.cell_class.eq("A")]
    zs, ps = rt.stouffer(sub.z, sub.n_case + sub.n_ref)
    assert z == pytest.approx(zs) and o == rt.classify_outcome(zs, ps, 1) == "reproduced"


def test_dropping_donors_changes_the_comparison(fake):
    d = pt.Data("fake")
    _ = d.meta
    e = {"kind": "score", "region": "R1", "cls": "ALL", "contrast": "X_vs_control", "genes": {"G1": 1, "G2": 1}}
    full = d.score_stat(e, set(fake.index))
    one_out = d.score_stat(e, set(fake.index[~fake.donor.eq("d0")]))
    assert one_out[2] == full[2] - 1 and one_out[0] != full[0]
    too_few = set(fake.index[fake.donor.isin(["d0", "d1", "d8"])])  # 2 cases, 1 reference: no test
    assert d.score_stat(e, too_few) is None
    rec = {"entries": [e], "expected": 1}
    assert d.replay(rec, too_few, null_claim=False)[2] == "not_testable"
    # no-difference claims: the equivalence-style rule (reproduced when p >= 0.05)
    flat = {"kind": "score", "region": "R1", "cls": "ALL", "contrast": "X_vs_control", "genes": {"G10": 1, "G11": 1}}
    z, p, o = d.replay({"entries": [flat], "expected": 1}, set(fake.index), null_claim=True)
    assert o == ("reproduced" if p >= 0.05 else "contradicted")


def test_only_plain_score_and_composition_rows_are_perturbed():
    labels = {"donor signature score (Mann-Whitney)"}
    score = {"kind": "score", "plain": True}
    ok = {"entries": [score, score], "label": "geneset_shift", "n_df": 2, "tests": list(labels) * 2}
    assert pt.perturbable(ok, labels)
    assert not pt.perturbable({**ok, "tests": ["donor signature score (Mann-Whitney)", "single gene (FDR)"]}, labels)
    assert not pt.perturbable({**ok, "n_df": 3}, labels)                       # a DE-based region x class mixed in
    assert not pt.perturbable({**ok, "entries": [score, {**score, "plain": False}]}, labels)  # sex-split units
    assert not pt.perturbable({**ok, "label": "composition_labels"}, labels)
    comp = {"entries": [{"kind": "comp", "plain": True, "n_rows": 4}], "label": "composition_clr", "n_df": 4,
            "tests": []}
    assert pt.perturbable(comp, labels) and not pt.perturbable({**comp, "n_df": 5}, labels)
