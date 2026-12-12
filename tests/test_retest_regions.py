"""`oktopy tests regions` ([rating] region_scope): each claim that names a region is tested in every other region of
a multi-region dataset, one region at a time, on its own comparison; single-region datasets and claims without a
region are left out, and genetic claims are not tested by region."""
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from oktopy import contexts, retest  # noqa: E402

CLAIMS = """- id: a2020-C01
  paper: a2020
  region: putamen
- id: a2020-C02
  paper: a2020
  region: multiple
- id: b2021-C01
  paper: b2021
  region: striatum
- id: b2021-C02
  paper: b2021
  region: putamen
"""


@pytest.fixture
def project(tmp_path, monkeypatch):
    (tmp_path / "claims").mkdir()
    (tmp_path / "claims" / "claims.yaml").write_text(CLAIMS)
    pd.DataFrame({"claim_id": ["a2020-C01", "a2020-C02", "b2021-C01", "b2021-C02"],
                  "dataset": ["multi", "multi", "other", "other"], "status": "ok", "regions": "putamen",
                  "cell_classes": "A", "direction": "up", "contrast": "PD_vs_control",
                  "test_template": ["de_genes", "de_genes", "de_genes", "genetic_enrichment"], "cell_state": "",
                  "null_claim": "False"}).to_csv(tmp_path / "claims" / "contexts.tsv", sep="\t", index=False)
    pd.DataFrame({"donor": ["d1", "d1", "d1"], "region": ["putamen", "caudate", "SN"]}).to_csv(
        tmp_path / "multi_donors.tsv", sep="\t", index=False)
    pd.DataFrame({"donor": ["d1"], "region": ["SN"]}).to_csv(tmp_path / "one_donors.tsv", sep="\t", index=False)
    monkeypatch.setattr(retest, "ROOT", tmp_path)
    monkeypatch.setattr(retest, "H", tmp_path)
    monkeypatch.setattr(retest, "RES", tmp_path / "results")
    monkeypatch.setattr(contexts, "REGION_MAP", {"putamen": {"putamen"}, "striatum": {"putamen", "caudate"}})
    monkeypatch.setattr(retest, "signatures", lambda: pd.DataFrame(columns=["claim_id", "gene"]))
    called = []
    monkeypatch.setattr(retest, "test_claim", lambda c, ds, sig, claim=None: called.append((c.claim_id, c.regions)) or
                        [{"template_used": c.test_template, "outcome": "reproduced", "regions_tested": c.regions}])
    return tmp_path, called


def test_each_other_region_singly(project):
    tmp, called = project
    df = retest.run("regions", "multi")
    assert sorted(called) == [("a2020-C01", "SN"), ("a2020-C01", "caudate"), ("b2021-C01", "SN")]
    assert set(df.region_match) == {"other"} and dict(zip(zip(df.claim_id, df.target_region), df.role)) == {
        ("a2020-C01", "SN"): "source", ("a2020-C01", "caudate"): "source", ("b2021-C01", "SN"): "replication"}
    assert (tmp / "results" / "tests" / "regions" / "multi.tsv").exists()


def test_single_region_dataset_not_retested(project):
    _, called = project
    df = retest.run("regions", "one")
    assert called == [] and df.empty
