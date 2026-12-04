"""Subpopulation states (oktopy.states, [tests] states): author labels, label transfer with its marker check, the share,
state-vs-state and claim-mapping rules, and that nothing changes with the switch off."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ad = pytest.importorskip("anndata")
sp = pytest.importorskip("scipy.sparse")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from oktopy import retest, runner, states  # noqa: E402

SPEC = {
    "min_cells": 10, "min_auc": 0.7, "transfer_genes": 15, "max_ref_cells": 500,
    "groups": {"mac": {"within": ["Macro"], "states": {
        "S1 macrophages": {"species": "human", "markers": ["M1", "M2", "M3"], "match": ["s1"]},
        "S2 macrophages": {"species": "human", "markers": ["N1", "N2", "N3"], "match": ["s2"]}}}},
    "author": {"ref": {"mac": {"a1": "S1 macrophages", "a2": "S2 macrophages"}}},
}
GENES = ([f"G{i}" for i in range(30)] + [f"H{i}" for i in range(30)] + ["M1", "M2", "M3", "N1", "N2", "N3"] +
         [f"B{i}" for i in range(60)])


def make(path, name, n_donors=12, author=True, seed=0):
    """Donors d0..: the first half are cases with 60% of macrophages in S1, references 20%. S1 cells raise G* and M*,
    S2 cells H* and N*; 40 astrocyte-like cells per donor raise B* only."""
    rng = np.random.default_rng(seed)
    rows, X = [], []
    base = np.full(len(GENES), 1.0)
    for i in range(n_donors):
        case = i < n_donors // 2
        n1 = 60 if case else 20
        for j in range(100):
            s1 = j < n1
            mu = base.copy()
            mu[[GENES.index(g) for g in GENES if g.startswith(("G", "M")) and s1]] = 8
            mu[[GENES.index(g) for g in GENES if g.startswith(("H", "N")) and not s1]] = 8
            X.append(rng.poisson(mu))
            rows.append({"donor": f"{name}{i}", "region": "lung", "disease": "X" if case else "control",
                         "cell_class": "Macro", "author_cell_type": ("a1" if s1 else "a2") if author else "c0"})
        for _ in range(40):
            mu = base.copy()
            mu[[GENES.index(g) for g in GENES if g.startswith("B")]] = 8
            X.append(rng.poisson(mu))
            rows.append({"donor": f"{name}{i}", "region": "lung", "disease": "X" if case else "control",
                         "cell_class": "Astro", "author_cell_type": "b" if author else "c1"})
    obs = pd.DataFrame(rows)
    obs.index = [f"{name}_c{i}" for i in range(len(obs))]
    a = ad.AnnData(sp.csr_matrix(np.asarray(X, dtype=np.float32)), obs=obs)
    a.var_names = GENES
    a.write_h5ad(path / f"{name}.h5ad")


@pytest.fixture
def proj(tmp_path, monkeypatch):
    make(tmp_path, "ref", seed=1)
    make(tmp_path, "tgt", author=False, seed=2)
    monkeypatch.setattr(states, "H", tmp_path)
    monkeypatch.setattr(states, "RES", tmp_path / "results")
    monkeypatch.setattr(states, "SPEC", SPEC)
    monkeypatch.setattr(states, "dataset_species", lambda ds, spec=None: "human")
    monkeypatch.setattr(states, "STATE_CLAIMS_FILE", tmp_path / "state_claims.tsv")
    monkeypatch.setattr(retest, "UNIT_COLUMNS", ["donor", "region", "disease", "cell_class"])
    monkeypatch.setattr(retest, "unit_groups", lambda meta: pd.DataFrame(
        {"c": np.where(meta.disease.astype(str).eq("X"), "case", "ref")}, index=meta.index))
    for f in (states.obs, states.genes, states.source_table, states.state_pb, states.transfer_features,
              states.state_claims):
        f.cache_clear()
    yield tmp_path
    for f in (states.obs, states.genes, states.source_table, states.state_pb, states.transfer_features,
              states.state_claims):
        f.cache_clear()


def test_off_by_default():
    """The example project does not switch states on: no state step, no state tests, rating version unchanged."""
    assert not states.ON and not retest.STATES_ON
    assert runner.commands("states", ["a", "b"]) == []


def test_config_parsing():
    g = states.groups(SPEC)
    assert g["mac"]["within"] == ["Macro"] and set(g["mac"]["states"]) == {"S1 macrophages", "S2 macrophages"}
    assert states.author_maps(SPEC)["ref"]["mac"] == ("author_cell_type", {"a1": "S1 macrophages",
                                                                           "a2": "S2 macrophages"})
    assert states.states_for("mac", "mouse", SPEC) == []
    assert states.safe("KRT5-/KRT17+ cells") == "KRT5-_KRT17+_cells"
    assert states.state_class("SPP1+ macrophages") == "state_SPP1+_macrophages"


def test_transfer_recovers_labels_without_markers(proj):
    m = states.train("mac", "human", spec=SPEC)
    assert m["refs"] == ["ref"]
    assert not {"M1", "M2", "M3", "N1", "N2", "N3"} & set(m["genes"])  # canonical markers are never features
    rows = states.group_rows("tgt", "mac", SPEC)
    labs, top = states.assign(m, "tgt", rows)
    truth = np.where(np.arange(len(rows)) % 100 < np.repeat(np.r_[np.full(6, 60), np.full(6, 20)], 100), "S1 macrophages",
                     "S2 macrophages")
    assert (labs == truth).mean() > 0.95


def test_label_sidecar_and_share(proj):
    side, src = states.label("tgt", spec=SPEC)
    assert set(side.columns) == {"mac"} and side["mac"].notna().sum() == 1200  # macrophages only
    r = src.set_index("state")
    assert (r.source == "transferred").all() and r.usable.all() and (r.auc > 0.9).all()
    states.source_table.cache_clear()
    df = states.share_test("tgt", ["lung"], "S1 macrophages", "c")
    assert len(df) == 1 and df.z.iloc[0] > 2 and df.prop_case.iloc[0] == pytest.approx(0.6, abs=0.05)
    # the reference keeps its authors' labels
    _, src_ref = states.label("ref", spec=SPEC)
    assert (src_ref.source == "author").all()


def test_versus_and_expression_rows(proj):
    side, _ = states.label("ref", spec=SPEC)
    states.pseudobulk("ref", side)
    states.state_pb.cache_clear()
    pb = states.state_pb("ref")
    assert set(pb.obs.state) == {"S1 macrophages", "S2 macrophages", states.GROUP_TOTAL}
    up = states.versus_test("ref", ["lung"], "S1 macrophages", "S2 macrophages", {"G1": 1, "G2": 1}, 10)
    assert up.z.iloc[0] > 2 and up.n_case.iloc[0] == 12
    rest = states.versus_test("ref", ["lung"], "S2 macrophages", "rest", {"G1": 1, "G2": 1}, 10)
    assert rest.z.iloc[0] < -2  # G genes are lower in S2 than in the rest of the group: against the claim


def test_claim_mapping(proj):
    row = lambda **k: pd.Series({"claim_id": "p-C1", "cell_state": "", "contrast": "case_vs_control",
                                 "test_template": "composition_donor", **k})
    assert states.claim_state(row(cell_state="S1 cells"), SPEC) == ("S1 macrophages", "rest", "share")
    assert states.claim_state(row(cell_state="nothing"), SPEC) is None
    assert states.claim_state(row(cell_state="S2", test_template="geneset_shift"), SPEC) == (
        "S2 macrophages", "rest", "expression")
    assert states.claim_state(row(cell_state="S2", test_template="de_pseudobulk", contrast="within"), SPEC) == (
        "S2 macrophages", "rest", "versus")
    # state signatures within a class keep the existence test unless the table names a test
    assert states.claim_state(row(cell_state="S2", test_template="state_signature", contrast="within"), SPEC) is None
    (proj / "state_claims.tsv").write_text("claim_id\tstate\tref_state\ttest\tnote\n"
                                           "p-C1\tS1 macrophages\tS2 macrophages\t\t\n")
    states.state_claims.cache_clear()
    assert states.claim_state(row(cell_state="nothing"), SPEC) == ("S1 macrophages", "S2 macrophages", "versus")


def test_share_refactor_unchanged(tmp_path, monkeypatch):
    """label_composition_test gives the same rows through share_from_labels as the author-label test always did."""
    obs = pd.DataFrame({"donor": np.repeat([f"d{i}" for i in range(8)], 50), "region": "R",
                        "disease": np.repeat(["X"] * 4 + ["control"] * 4, 50), "cell_class": "Micro"})
    obs["state"] = np.where(np.tile(np.arange(50), 8) < np.repeat([30] * 4 + [10] * 4, 50), "S1", "S0")
    o = obs.copy()
    monkeypatch.setattr(retest, "unit_groups", lambda meta: pd.DataFrame(
        {"c": np.where(meta.disease.astype(str).eq("X"), "case", "ref")}, index=meta.index))
    df = retest.share_from_labels(o, "state", ["S1"], ["Micro"], "", ["R"], "c")
    assert df.test.iloc[0] == "author-label share (Mann-Whitney)" and df.cell_class.iloc[0] == "Micro"
    assert df.prop_case.iloc[0] == pytest.approx(0.6) and df.prop_ref.iloc[0] == pytest.approx(0.2)
