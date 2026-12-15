"""oktopy 0.8.0: named gene sets, the ligand-receptor test, the DE-landscape test, share along the stage, the evidence
tables of the store, the version check of config switches and the indirect-organism rule. All synthetic data."""
import gzip
import sqlite3
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from oktopy import communication, genesets, landscape, retest  # noqa: E402

# ---------------------------------------------------------------- named gene sets


def write_gmt(path, sets):
    path.write_text("".join(f"{k}\tdesc\t" + "\t".join(v) + "\n" for k, v in sets.items()))


@pytest.fixture
def gene_library(tmp_path, monkeypatch):
    write_gmt(tmp_path / "lib.gmt", {"GOBP_RESPONSE_TO_UNFOLDED_PROTEIN": [f"U{i}" for i in range(8)],
                                     "GOBP_TINY": ["A", "B"], "HALLMARK_CHOLESTEROL_HOMEOSTASIS": [f"C{i}" for i in range(6)]})
    (tmp_path / "claims").mkdir()
    (tmp_path / "claims" / "geneset_claims.tsv").write_text(
        "claim_id\tsets\tnote\nx-C1\tGO:GOBP_RESPONSE_TO_UNFOLDED_PROTEIN\tUPR\nx-C2\tGO:GOBP_TINY\ttoo small\n"
        "x-C3\tGO:GOBP_RESPONSE_TO_UNFOLDED_PROTEIN;GO:HALLMARK_CHOLESTEROL_HOMEOSTASIS\ttwo sets\n")
    monkeypatch.setattr(genesets, "LIBRARIES", {"GO": str(tmp_path / "lib.gmt")})
    monkeypatch.setattr(genesets, "CLAIMS_FILE", tmp_path / "claims" / "geneset_claims.tsv")
    genesets.library.cache_clear()
    return tmp_path


def test_genesets_rows(gene_library):
    rows = genesets.signature_rows(have={"x-C3"})  # x-C3 already has genes of its own: left alone
    assert set(rows.claim_id) == {"x-C1"}  # x-C2's set is below MIN_SIZE: refused
    assert len(rows) == 8 and rows.kind.eq("pathway_genes").all()
    assert genesets.resolve("GO:GOBP_RESPONSE_TO_UNFOLDED_PROTEIN;GO:HALLMARK_CHOLESTEROL_HOMEOSTASIS")[:2] == ["U0", "U1"]
    with pytest.raises(KeyError):
        genesets.resolve("GO:NOPE")


def test_genesets_suggest(gene_library):
    sug = genesets.suggest("Unfolded protein response genes are up-regulated in neurons")
    assert sug and sug[0][1] == "GOBP_RESPONSE_TO_UNFOLDED_PROTEIN"


def test_genesets_off_without_config(monkeypatch, tmp_path):
    monkeypatch.setattr(genesets, "LIBRARIES", {})
    assert not genesets.enabled() and genesets.signature_rows(set()).empty


# ---------------------------------------------------------------- ligand-receptor test

RES = pd.DataFrame({"ligand": ["APOE", "SPP1", "TNC", "L1", "L2", "L3"],
                    "receptor": ["LRP1", "ITGAV_ITGB1", "CNTN1", "R1", "R2", "R3"]})


def test_pick_pairs():
    named, how = communication.pick_pairs(RES, "APOE-LRP and SPP1-integrin interactions are up")
    assert set(named.ligand) == {"APOE", "SPP1"} and how == "2 named pairs"
    allp, how = communication.pick_pairs(RES, "Cell-cell communication is globally decreased")
    assert len(allp) == len(RES) and how == "all pairs"
    rev, _ = communication.pick_pairs(RES, "CNTN1-TNC signalling is lost")  # named in the other order
    assert list(rev.ligand) == ["TNC"]


def test_class_pairs():
    assert communication.class_pairs(["A", "B"], ["A", "B", "C", "ALL"]) == [("A", "B"), ("B", "A")]
    assert set(communication.class_pairs(["A"], ["A", "B", "C"])) == {("A", "B"), ("A", "C"), ("B", "A"), ("C", "A")}
    assert len(communication.class_pairs(["ALL"], ["A", "B", "C"])) == 6


def lr_units(n=12, shift=1.5, seed=1):
    """Sender and receiver log2 CPM (genes x units); cases (first half) express every pair `shift` higher."""
    rng = np.random.default_rng(seed)
    units = [f"d{i}|R" for i in range(n)]
    case = np.array([i < n // 2 for i in range(n)])
    genes = ["APOE", "SPP1", "TNC", "L1", "L2", "L3", "LRP1", "ITGAV", "ITGB1", "CNTN1", "R1", "R2", "R3"]
    base = rng.normal(6, .3, (len(genes), n)) + np.where(case, shift, 0)
    lc = pd.DataFrame(base, index=genes, columns=units)
    ut = pd.DataFrame({"c": np.where(case, "case", "ref")}, index=units)
    return lc, ut


def test_communication_test_detects_rise(monkeypatch):
    lc, ut = lr_units()
    monkeypatch.setattr(communication, "_resource_path", lambda spec: "x")
    monkeypatch.setattr(communication, "resource", lambda path: RES)
    ctx = SimpleNamespace(claim_id="x-C9")
    df, how = communication.communication_test(
        ctx, "ds", ["R"], ["A", "B"], "c", "Communication between A and B increases", lambda d, r, c: lc,
        lambda d: ut, "stage", lambda u: None, lambda d, r: ["A", "B"])
    assert how == "all pairs" and len(df) == 2  # A>B and B>A
    res = retest.summarise(df, 1, "communication_lr")
    assert res["outcome"] == "reproduced" and res["z"] > 0


def test_communication_complex_needs_every_subunit():
    lc, _ = lr_units()
    assert communication._gene_level(lc, "ITGAV_ITGB1") is not None
    assert communication._gene_level(lc, "ITGAV_NOPE") is None


# ---------------------------------------------------------------- DE landscape


def de(genes, padj, lfc):
    return pd.DataFrame({"logFC": lfc, "padj": padj}, index=genes)


def test_landscape_metrics():
    rng = np.random.default_rng(0)
    g = [f"g{i}" for i in range(400)]
    # three classes with disjoint DEG sets: every DEG is specific to one class
    tabs = {c: de(g, [0.01 if k * 50 <= i < (k + 1) * 50 else 0.9 for i in range(400)], -1.0)
            for k, c in enumerate(["A", "B", "C"])}
    r = landscape.specific_share(tabs, rng)
    assert r["effect"] == pytest.approx(1.0) and r["z"] > 0
    tabs["A"] = de(g, [0.01 if i < 200 else 0.9 for i in range(400)], -1.0)
    t = landscape.top_class(tabs, "A")
    assert t["is_top"] and t["z"] > 0 and t["p"] < 0.05
    s = landscape.share_down({"A": tabs["A"]})
    assert s["effect"] == 1.0 and s["z"] > 0  # every DEG down: z > 0
    o = landscape.overlap(tabs["A"], de(g, [0.01 if i < 150 else 0.9 for i in range(400)], 1.0))
    assert o["z"] > 0 and o["p"] < 1e-6


def test_landscape_router(tmp_path, monkeypatch):
    g = [f"g{i}" for i in range(300)]
    dd = tmp_path / "ds" / "de"
    dd.mkdir(parents=True)
    for k, c in enumerate(["A", "B_cells"]):
        with gzip.open(dd / f"R__{c}__c.tsv.gz", "wt") as f:
            de(g, [0.01 if k * 60 <= i < (k + 1) * 60 else 0.9 for i in range(300)], -1.0).rename_axis(
                "gene").to_csv(f, sep="\t")
    spec = tmp_path / "landscape.tsv"
    spec.write_text("claim_id\tmetric\tclasses\ttarget\tvalue\tother_contrast\tother_region\tnote\n"
                    "x-C5\tspecific_share\t\t\t0.95\t\t\t\n")
    monkeypatch.setattr(landscape, "FILE", spec)
    landscape.specs.cache_clear()
    table = lambda d, r, c, con: pd.read_csv(dd / f"{r}__{retest.fname(c)}__{con}.tsv.gz", sep="\t", index_col=0)
    ctx = SimpleNamespace(claim_id="x-C5", contrast="c", direction="up")
    df, exp = landscape.landscape_test(ctx, "ds", ["R"], ["A", "B_cells"], table, lambda d: dd,
                                       np.random.default_rng(0))
    assert exp == 1 and len(df) == 1 and df.effect.iloc[0] == pytest.approx(1.0)


# ---------------------------------------------------------------- version check of switches


def test_newer_features():
    from oktopy.cli import newer_features
    conf = {"rating": {"scheme": "score"}, "tests": {"states": True, "genesets": {"GO": "x.gmt"}}}
    got = newer_features(conf, "0.6.0")
    assert any("scheme" in x and "0.7.0" in x for x in got) and any("genesets" in x for x in got)
    assert not any("states" in x for x in got)  # states came with 0.4.0
    assert newer_features(conf, "0.8.0") == [] and newer_features(conf, "") == []


# ---------------------------------------------------------------- evidence tables never leak private datasets


def test_release_drops_pooled_evidence(tmp_path):
    from oktopy import release
    db = tmp_path / "s.sqlite"
    con = sqlite3.connect(db)
    pd.DataFrame({"claim_id": ["p-C1"], "paper": ["p"]}).to_sql("claim", con, index=False)
    pd.DataFrame({"claim_id": ["p-C1", "p-C1"], "dataset": ["pub", "secret"], "outcome": ["reproduced"] * 2}).to_sql(
        "claim_dataset", con, index=False)
    pd.DataFrame({"claim_id": ["p-C1"] * 2, "dataset": ["pub", "secret"], "weight": [.4, .6]}).to_sql(
        "rating_test", con, index=False)
    pd.DataFrame({"claim_id": ["p-C1"], "scope": ["all"], "datasets": ["pub;secret"]}).to_sql(
        "claim_meta", con, index=False)
    pd.DataFrame({"claim_id": ["p-C1"] * 2, "dataset": ["pub", "secret"], "fragile": [False, True]}).to_sql(
        "perturbation_lodo", con, index=False)
    for t, cols in {"signature": "signature_id, paper", "claim_signature": "claim_id, signature_id",
                    "signature_gene": "signature_id, gene", "source": "paper_id", "consensus_statement": "our_evidence",
                    "question": "id", "claim_relation": "claim_a, claim_b"}.items():
        con.execute(f"CREATE TABLE {t} ({cols})")
    con.execute("ALTER TABLE claim ADD COLUMN tier")
    con.execute("ALTER TABLE claim ADD COLUMN rank")
    removed = release.make_public(con, {"secret"}, set())
    have = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    assert "rating_test" not in have and "claim_meta" not in have
    assert [r[0] for r in con.execute("SELECT dataset FROM perturbation_lodo")] == ["pub"]
    assert removed["evidence tables pooled over private data"] == 2


# ---------------------------------------------------------------- indirect organisms


def test_indirect_organisms_default_is_macaque():
    from oktopy import rating
    assert rating.INDIRECT_ORG == ["macaque"]
    assert "de_landscape" in rating.PATTERN_T


def test_load_evidence_skips_empty_files(tmp_path, monkeypatch):
    from oktopy import build_store
    (tmp_path / "perturbation" / "a").mkdir(parents=True)
    (tmp_path / "perturbation" / "b").mkdir(parents=True)
    (tmp_path / "perturbation" / "a" / "lodo.tsv").write_text("\n")
    (tmp_path / "perturbation" / "b" / "lodo.tsv").write_text("claim_id\tdataset\tfragile\nx\tb\tFalse\n")
    monkeypatch.setattr(build_store, "RES", tmp_path)
    monkeypatch.setattr(build_store, "OUT_GIT", tmp_path / "none")
    out = build_store.load_evidence()
    assert list(out) == ["perturbation_lodo"] and len(out["perturbation_lodo"]) == 1


def test_specific_share_reads_the_claim_not_chance():
    """97 % of DEGs specific to one class supports 'DEGs are cell-type specific', even when random draws would give
    ~100 % (few DEGs per class); a mostly shared response does not."""
    rng = np.random.default_rng(1)
    g = [f"g{i}" for i in range(4000)]
    tabs = {c: de(g, [0.01 if (k * 30 <= i < (k + 1) * 30) or i < 1 else 0.9 for i in range(4000)], 1.0)
            for k, c in enumerate("ABC")}
    r = landscape.specific_share(tabs, rng)
    assert r["effect"] > 0.9 and r["z"] > 0
    shared = {c: de(g, [0.01 if i < 40 else 0.9 for i in range(4000)], 1.0) for c in "ABC"}
    assert landscape.specific_share(shared, rng)["z"] < 0


def test_landscape_metrics_without_tables():
    rng = np.random.default_rng(0)
    assert landscape.share_down({}) is None and landscape.top_class({}, "A") is None
    assert landscape.specific_share({}, rng) is None
