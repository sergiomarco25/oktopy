"""oktopy 0.9.0: why claims are untested (oktopy.untested), marker-gated subpopulations, within-group communication,
merged classes through state_labels rows for every dataset, and the overlap of two regions. All synthetic data."""
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from oktopy import communication, landscape, states, untested  # noqa: E402

SW = {"genesets": False, "landscape": False, "communication": False, "states": False, "designs": False,
      "communication_within": False, "share_along_stage": False}


def claim(**kw):
    base = dict(test_template="de_pseudobulk", context_status="ok", contrast="AD_vs_control", cell_state="",
                statement="", requires="", testable_with="", cell_types="Microglia")
    return {**base, **kw}


def rows(*notes, n=3):
    return pd.DataFrame([{"claim_id": "c", "dataset": f"d{i}", "outcome": "not_testable", "note": nt}
                         for nt in notes for i in range(n)])


# ---------------------------------------------------------------- untested categories

def test_every_code_has_a_category_and_text():
    for code, (reason, fix) in untested.CODES.items():
        assert untested.category_of(code) in untested.CATEGORIES and reason and fix


def test_derive_kinds():
    d = lambda c, t=None, **kw: untested.derive(c, t, {**SW, **kw}, set())[0]
    assert d(claim(test_template="not_testable", statement="Organoids treated with X lose Y")) == "by_design.experiment"
    assert d(claim(test_template="not_testable", statement="Immunostaining shows fewer neurons")) == "modality.protein"
    assert d(claim(test_template="chromatin_da")) == "modality.atac"
    assert d(claim(test_template="trajectory")) == "engine.trajectory"
    assert d(claim(context_status="not_available")) == "data.no_comparison"
    assert d(claim(statement="Cholesterol biosynthesis genes fall"), rows("no signature genes")) == "resource.geneset"
    assert d(claim(statement="Cholesterol biosynthesis genes fall"), rows("no signature genes"),
             genesets=True) == "curation.geneset_row"
    assert d(claim(statement="Inferred FOXO3 transcription factor activity is up"),
             rows("no signature genes")) == "resource.regulon"
    assert d(claim(test_template="communication_liana", contrast="within"),
             rows("contrast 'within' with template 'communication_liana' handled in a later pass")) == "engine.within"
    assert d(claim(test_template="communication_liana", contrast="within"), rows("x"),
             communication_within=True) == "curation.within_row"
    assert d(claim(), rows("too few nuclei or marker genes detected")) == "data.too_few"
    assert d(claim(requires="MBP immunohistochemistry"), rows("contrast 'within' with template 'x' handled")) == \
        "modality.protein"
    assert d(claim(), rows("other species (human claim, mouse data)")) == "data.species"


def test_too_few_or_no_comparison():
    c = claim(contrast="cognition")
    t = rows("no region/class/contrast with enough units or genes")
    assert untested.derive(c, t, SW, set(), avail=lambda con: False)[0] == "data.no_comparison"
    assert untested.derive(c, t, SW, set(), avail=lambda con: True)[0] == "data.too_few"


def test_from_text_reads_earlier_curation():
    assert untested.from_text("protein or histology measure") == "modality.protein"
    assert untested.from_text("lineage tracing/perturbation") == "by_design.experiment"
    assert untested.from_text("no engine test for this design (trajectory)") == "engine.trajectory"
    assert untested.from_text("modality.atac") == "modality.atac"
    assert untested.from_text("data") == "data.no_comparison"


def test_classify_counts_add_up(tmp_path, monkeypatch):
    monkeypatch.setattr(untested, "OVERRIDE_FILE", tmp_path / "untested_reasons.tsv")
    (tmp_path / "untested_reasons.tsv").write_text("claim_id\tcategory\treason\nc3\tin vitro/organoid\tan iPSC study\n")
    monkeypatch.setattr(untested, "_switches", lambda: dict(SW))
    monkeypatch.setattr(untested, "_mapped", lambda cid: set())
    rating = pd.DataFrame({"claim_id": ["c1", "c2", "c3", "c4"], "verdict": ["Untested", "Untested", "Untested",
                                                                              "Supported"], "reasons": ""})
    claims = pd.DataFrame([{**claim(test_template="chromatin_da"), "claim_id": "c1"},
                           {**claim(test_template="mystery"), "claim_id": "c2"},
                           {**claim(), "claim_id": "c3"}, {**claim(), "claim_id": "c4"}])
    tests = pd.DataFrame({"claim_id": ["c1"], "dataset": ["d"], "outcome": ["not_testable"], "note": ["x"]})
    u = untested.classify(rating, claims, tests)
    assert list(u.claim_id) == ["c1", "c2", "c3"]  # only untested claims
    assert u.set_index("claim_id").code.to_dict() == {"c1": "modality.atac", "c2": "unclear",
                                                      "c3": "by_design.experiment"}
    assert u.set_index("claim_id").source["c3"] == "curated" and u.reason.str.len().gt(0).all()
    n = untested.counts(u)
    cats = n[n.code.eq("") & n.category.ne("all")]
    assert cats.n.sum() == len(u) == int(n[n.category.eq("all")].n.iloc[0])


# ---------------------------------------------------------------- marker-gated states

def test_gate_labels_top_cells(monkeypatch):
    rng = np.random.default_rng(0)
    X = rng.poisson(0.3, size=(400, 4)).astype(np.float32)
    X[:40, 0] += 5  # 40 cells high in both markers
    X[:40, 1] += 5
    monkeypatch.setattr(states, "genes", lambda ds: np.array(["M1", "M2", "G3", "G4"]))
    labs, kept = states.gate("ds", sp.csr_matrix(np.log1p(X)), {"S": ["M1", "M2"], "T": ["M1", "NOPE"]}, q=0.9)
    assert kept == {"S": ["M1", "M2"]}  # T has one marker measured: left out
    assert (labs[:40] == "S").mean() > 0.9 and (labs[40:] == "S").mean() < 0.05


def test_gate_markers_are_left_out(monkeypatch):
    t = pd.DataFrame({"state": ["S"], "source": ["markers"], "references": ["markers: RORB,KCNAB1"]})
    monkeypatch.setattr(states, "source_table", lambda ds: t)
    assert states.gate_markers("ds", "S", "rest") == {"RORB", "KCNAB1"}


# ---------------------------------------------------------------- within-group communication

def test_within_communication(monkeypatch, tmp_path):
    units = [f"u{i}|r" for i in range(10)]
    genes = ["L1", "L2", "L3", "R1", "R2", "R3"]
    rng = np.random.default_rng(1)

    def lc(level):
        x = pd.DataFrame(rng.normal(5, .2, (len(genes), len(units))), index=genes, columns=units)
        x.loc[["L1", "L2", "L3"]] = level + rng.normal(0, .2, (3, len(units)))
        return x
    tabs = {"A": lc(8.0), "B": lc(5.0), "C": lc(5.0)}
    res = pd.DataFrame({"ligand": ["L1", "L2", "L3"], "receptor": ["R1", "R2", "R3"]})
    f = tmp_path / "communication_within.tsv"
    f.write_text("claim_id\tsender\treceiver\tref_sender\tside\nx-C1\tA\tC\tB\tligand\n")
    monkeypatch.setattr(communication, "within_specs", lambda: {
        "x-C1": dict(zip(communication.WITHIN_COLUMNS, ["x-C1", "A", "C", "B", "", "", "", "ligand", "", "", ""]))})
    monkeypatch.setattr(communication, "_resource_path", lambda spec: "lr")
    monkeypatch.setattr(communication, "resource", lambda p: res)
    ctx = SimpleNamespace(claim_id="x-C1", contrast="within", direction="up")
    df, how = communication.within_test(ctx, "ds", ["r"], "", lambda d, r, c: tabs[c], lambda d: None,
                                        lambda d, r: ["A", "B", "C"], lambda c: c)
    assert len(df) == 1 and df.z.iloc[0] > 2 and df.effect.iloc[0] > 2 and how == "all pairs"


# ---------------------------------------------------------------- overlap across regions

def test_overlap_first_table_region(monkeypatch):
    g = [f"G{i}" for i in range(400)]

    def tab(deg):
        t = pd.DataFrame({"logFC": 1.0, "padj": 1.0}, index=g)
        t.loc[deg, "padj"] = 0.001
        return t
    late_pfc, early_mtg = tab(g[:60]), tab(g[20:80])
    seen = []

    def de_table(ds, reg, cls, con):
        seen.append((reg, con))
        return {("PFC", "late"): late_pfc, ("MTG", "early"): early_mtg}.get((reg, con))
    monkeypatch.setattr(landscape, "specs", lambda: {"x-C1": {"metric": "overlap", "classes": "Exc", "contrast": "late",
                                                              "region": "PFC", "other_contrast": "early",
                                                              "other_region": "MTG"}})
    ctx = SimpleNamespace(claim_id="x-C1", contrast="pathology", direction="up")
    df, exp = landscape.landscape_test(ctx, "ds", ["PFC", "MTG"], ["Exc"], de_table, lambda d: None, None)
    assert len(df) == 1 and df.z.iloc[0] > 3 and ("PFC", "late") in seen and ("MTG", "early") in seen
