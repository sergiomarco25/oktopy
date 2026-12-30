"""[pipeline] bulk: datasets of whole-sample RNA. Off by default; when on, a sample is one unit (no cell floor, no marker
label check), the export has only the whole-sample block, the cell-level tests are not testable, and gene tests of a
claim about named cell types are marked as a proxy (bulk_proxy) for the rating."""
import collections
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ad = pytest.importorskip("anndata")
pytest.importorskip("scanpy")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from oktopy import config as cfg  # noqa: E402
from oktopy import harmonise, pseudobulk, retest  # noqa: E402


def bulk_on(monkeypatch, *datasets):
    monkeypatch.setattr(cfg, "BULK", frozenset(datasets))


def samples(n=6):
    obs = pd.DataFrame({"donor": [f"p{i}" for i in range(n)], "region": "R", "disease": "case",
                        "author_cell_type": "bulk tissue"}, index=[f"s{i}" for i in range(n)])
    X = np.random.default_rng(0).poisson(50, (n, 8)).astype(np.float32)
    return ad.AnnData(X, obs=obs, var=pd.DataFrame(index=[f"G{i}" for i in range(8)]))


def test_off_by_default_so_other_fields_are_untouched():
    assert cfg.BULK == frozenset()
    assert not cfg.is_bulk("anything")


def test_the_cell_floor_is_why_bulk_needs_its_own_mode():
    a = samples()
    a.obs["cell_class"] = "All"
    for c in harmonise.OBS:  # the schema columns finalise() adds before pseudobulk
        a.obs[c] = a.obs.get(c, np.nan)
    assert harmonise.pseudobulk(a).n_obs == 0  # default floor of 10 cells: every one-row sample dropped
    assert harmonise.pseudobulk(a, min_cells=1).n_obs == 6


def finalise(tmp_path, monkeypatch, a, author_to_class):
    monkeypatch.setattr(harmonise, "OUT", tmp_path)
    monkeypatch.setattr(harmonise, "REGIONS", {"R"})
    monkeypatch.setattr(harmonise, "DISEASES", {"case"})
    monkeypatch.setattr(harmonise, "CELL_CLASSES", ["All", "Unknown"])
    return harmonise.finalise(a, "bk", author_to_class)


def test_bulk_harmonise_keeps_every_sample_and_skips_the_label_check(tmp_path, monkeypatch, capsys):
    bulk_on(monkeypatch, "bk")
    finalise(tmp_path, monkeypatch, samples(), {"bulk tissue": "All"})
    pb = ad.read_h5ad(tmp_path / "pseudobulk" / "bk.h5ad")
    assert pb.n_obs == 6 and set(pb.obs.n_cells) == {1}
    assert pd.read_csv(tmp_path / "bk_label_check.tsv", sep="\t").empty
    assert "no marker label check" in capsys.readouterr().out


def test_bulk_needs_its_label_mapped(tmp_path, monkeypatch):
    bulk_on(monkeypatch, "bk")
    with pytest.raises(AssertionError, match="AUTHOR_TO_CLASS"):
        finalise(tmp_path, monkeypatch, samples(), {})


def test_bulk_export_has_only_the_whole_sample(tmp_path, monkeypatch):
    bulk_on(monkeypatch, "bk")
    n = 8
    obs = pd.DataFrame({"donor": [f"p{i}" for i in range(n)], "region": "R", "cell_class": "All", "n_cells": 1},
                       index=[str(i) for i in range(n)])
    (tmp_path / "pseudobulk").mkdir()
    ad.AnnData(np.random.default_rng(1).poisson(5, (n, 6)).astype(np.float32), obs=obs).write_h5ad(
        tmp_path / "pseudobulk" / "bk.h5ad")
    monkeypatch.setattr(pseudobulk, "H", tmp_path)
    monkeypatch.setattr(pseudobulk, "RES", tmp_path / "out")
    monkeypatch.setattr(pseudobulk, "CONTRASTS", ["c"])
    monkeypatch.setattr(pseudobulk, "MIN_CELLS", 1)  # even with no floor, no per-class block is written for bulk
    monkeypatch.setattr(pseudobulk, "donor_extras", lambda ds: pd.DataFrame(index=pd.Index(obs.donor.unique())))
    monkeypatch.setattr(pseudobulk, "unit_groups", lambda meta: pd.DataFrame(
        {"c": ["case", "ref"] * (len(meta) // 2)}, index=meta.index))
    pseudobulk.export("bk")
    out = tmp_path / "out" / "bk" / "input"
    assert sorted(p.name for p in out.glob("*.csv.gz")) == ["R__ALL.csv.gz"]
    assert pd.read_csv(out / "R__ALL.csv.gz", index_col=0).shape[1] == n


Ctx = collections.namedtuple("Ctx", "claim_id test_template contrast cell_classes cell_state regions direction null_claim")


def ctx(**kw):
    base = dict(claim_id="x-C01", test_template="de_pseudobulk", contrast="c", cell_classes="Macrophage",
                cell_state="", regions="R", direction="up", null_claim=False)
    return Ctx(**{**base, **kw})


SIG = pd.DataFrame({"claim_id": "x-C01", "gene": ["G1", "G2"], "kind": "named_genes", "signature_id": "s"})


@pytest.mark.parametrize("kw,phrase", [
    (dict(test_template="composition_donor"), "no cell-type composition"),
    (dict(contrast="within"), "no cells inside the biopsy"),
])
def test_cell_level_claims_are_not_testable_on_bulk(monkeypatch, kw, phrase):
    bulk_on(monkeypatch, "bk")
    called = []
    monkeypatch.setattr(retest, "_test_claim", lambda *a, **k: called.append(1) or [])
    (r,) = retest.test_claim(ctx(**kw), "bk", SIG if kw.get("contrast") else pd.DataFrame())
    assert r["outcome"] == "not_testable" and phrase in r["note"] and not called


def test_gene_claims_run_on_the_whole_sample_and_are_marked_a_proxy(monkeypatch):
    bulk_on(monkeypatch, "bk")
    seen = {}

    def fake(c, ds, sigs, claim=None, cell_level=True):
        seen.update(classes=c.cell_classes, cell_level=cell_level)
        return [{"template_used": "de_genes", "outcome": "reproduced", "z": 3.0, "p": 0.003}]
    monkeypatch.setattr(retest, "_test_claim", fake)
    (r,) = retest.test_claim(ctx(), "bk", SIG)
    assert seen == {"classes": "ALL", "cell_level": False}
    assert r["bulk_proxy"] == "cell type" and "stands in for Macrophage" in r["note"]
    (r,) = retest.test_claim(ctx(cell_classes="ALL"), "bk", SIG)  # a whole-tissue claim: direct, no proxy
    assert "bulk_proxy" not in r


def test_single_cell_datasets_never_take_the_bulk_path(monkeypatch):
    bulk_on(monkeypatch, "bk")
    monkeypatch.setattr(retest, "_bulk_test_claim", lambda *a, **k: pytest.fail("bulk path for a single-cell dataset"))
    monkeypatch.setattr(retest, "_test_claim", lambda *a, **k: [{"outcome": "reproduced"}])
    assert retest.test_claim(ctx(), "sc", SIG) == [{"outcome": "reproduced"}]
