"""[tests] match_species (oktopy.retest): with it a claim is tested only in datasets of its own species; other pairs
are not testable with an "other species" note. Off (the default), every claim is tested in every dataset."""
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from oktopy import retest  # noqa: E402

CLAIMS = """- id: hu2020-C01
  paper: hu2020
  region: lung
- id: mo2021-C01
  paper: mo2021
  region: lung
- id: mix2022-C01
  paper: mix2022
  region: lung
- id: mix2022-C02
  paper: mix2022
  region: lung
"""


@pytest.fixture
def project(tmp_path, monkeypatch):
    """Claims from a source dataset "src": a human claim, a mouse claim and two claims of a paper with both species
    (one of them assigned to mouse in claims/claim_species.tsv); a human dataset "hs" and a mouse dataset "mm"."""
    (tmp_path / "claims").mkdir()
    (tmp_path / "inventory").mkdir()
    (tmp_path / "claims" / "claims.yaml").write_text(CLAIMS)
    pd.DataFrame({"claim_id": ["hu2020-C01", "mo2021-C01", "mix2022-C01", "mix2022-C02"], "dataset": "src",
                  "status": "ok", "regions": "lung", "cell_classes": "A", "direction": "up",
                  "contrast": "within", "test_template": "state_existence", "cell_state": "", "null_claim": "False"}
                 ).to_csv(tmp_path / "claims" / "contexts.tsv", sep="\t", index=False)
    pd.DataFrame({"paper_id": ["hu2020", "mo2021", "mix2022"], "species": ["Homo sapiens", "mouse", "human + mouse"]}
                 ).to_csv(tmp_path / "inventory" / "papers.tsv", sep="\t", index=False)
    pd.DataFrame({"cohort": ["src", "hs", "mm"], "species": ["human", "human", "mouse"]}).to_csv(
        tmp_path / "inventory" / "datasets.tsv", sep="\t", index=False)
    (tmp_path / "claims" / "claim_species.tsv").write_text("claim_id\tspecies\nmix2022-C02\tmouse\n")
    for ds in ("hs", "mm"):
        pd.DataFrame({"donor": ["d1"], "region": ["lung"]}).to_csv(tmp_path / f"{ds}_donors.tsv", sep="\t",
                                                                    index=False)
    monkeypatch.setattr(retest, "ROOT", tmp_path)
    monkeypatch.setattr(retest, "H", tmp_path)
    monkeypatch.setattr(retest, "signatures", lambda: pd.DataFrame(columns=["claim_id", "gene"]))
    called = []
    monkeypatch.setattr(retest, "test_claim", lambda c, ds, sig, claim=None: called.append((c.claim_id, ds)) or
                        [{"template_used": c.test_template, "outcome": "reproduced"}])
    return tmp_path, called


def _outcomes(df):
    return dict(zip(df.claim_id, df.outcome))


def test_species_set():
    assert retest.species_set("human + mouse") == {"human", "mouse"}
    assert retest.species_set("Human;Mouse") == {"human", "mouse"}
    assert retest.species_set("Mus musculus") == {"mouse"}
    assert retest.species_set("any") == set() and retest.species_set("") == set()


def test_off_tests_every_pair(project, monkeypatch):
    tmp, called = project
    monkeypatch.setattr(retest, "MATCH_SPECIES", False)
    for ds in ("hs", "mm"):
        df = retest.run("cross", ds, out_dir=tmp / "out")
        assert set(df.outcome) == {"reproduced"} and len(df) == 4
    assert len(called) == 8


def test_on_tests_only_same_species(project, monkeypatch):
    tmp, called = project
    monkeypatch.setattr(retest, "MATCH_SPECIES", True)
    hs = retest.run("cross", "hs", out_dir=tmp / "out")
    mm = retest.run("cross", "mm", out_dir=tmp / "out")
    assert _outcomes(hs) == {"hu2020-C01": "reproduced", "mo2021-C01": "not_testable",
                             "mix2022-C01": "reproduced", "mix2022-C02": "not_testable"}
    assert _outcomes(mm) == {"hu2020-C01": "not_testable", "mo2021-C01": "reproduced",
                             "mix2022-C01": "reproduced", "mix2022-C02": "reproduced"}
    assert hs.set_index("claim_id").note["mo2021-C01"] == "other species (mouse claim, human data)"
    assert mm.set_index("claim_id").note["hu2020-C01"] == "other species (human claim, mouse data)"
    # skipped pairs never reach the test (no data read, no random draws)
    assert ("mo2021-C01", "hs") not in called and ("hu2020-C01", "mm") not in called
    # written to the store's input table with the note
    saved = pd.read_csv(tmp / "out" / "cross" / "hs.tsv", sep="\t")
    assert saved.set_index("claim_id").note["mix2022-C02"] == "other species (mouse claim, human data)"


def test_internal_mode_too(project, monkeypatch):
    tmp, called = project
    monkeypatch.setattr(retest, "MATCH_SPECIES", True)
    df = retest.run("internal", "src", out_dir=tmp / "out")
    assert _outcomes(df) == {"hu2020-C01": "reproduced", "mo2021-C01": "not_testable",
                             "mix2022-C01": "reproduced", "mix2022-C02": "not_testable"}


def test_no_dataset_species_no_restriction(project, monkeypatch):
    tmp, called = project
    monkeypatch.setattr(retest, "MATCH_SPECIES", True)
    pd.DataFrame({"cohort": ["src", "hs", "mm"]}).to_csv(tmp / "inventory" / "datasets.tsv", sep="\t", index=False)
    df = retest.run("cross", "mm", out_dir=tmp / "out")
    assert set(df.outcome) == {"reproduced"}
