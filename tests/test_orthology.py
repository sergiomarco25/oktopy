"""Cross-species translation (oktopy.orthology): one-to-one orthologues only, never the same spelling; curated state
counterparts; nothing happens without [tests.cross_species] orthology / states."""
import pandas as pd
import pytest

from oktopy import orthology

MGI = """DB Class Key\tCommon Organism Name\tNCBI Taxon ID\tSymbol
1\tmouse, laboratory\t10090\tSpp1
1\thuman\t9606\tSPP1
2\tmouse, laboratory\t10090\tKrt8
2\thuman\t9606\tKRT8
3\tmouse, laboratory\t10090\tCcl3
3\tmouse, laboratory\t10090\tCcl3b
3\thuman\t9606\tCCL3
4\thuman\t9606\tMMP7
5\tmouse, laboratory\t10090\tMmp7
5\tmouse, laboratory\t10090\tMmp7b
5\thuman\t9606\tMMP7B
6\tmouse, laboratory\t10090\tEar2
7\tmouse, laboratory\t10090\tCldn4
7\thuman\t9606\tCLDN4
8\tmouse, laboratory\t10090\tCldn13
8\thuman\t9606\tCLDN4
9\tmouse, laboratory\t10090\tTrim30a
9\thuman\t9606\tTRIM5
10\tmouse, laboratory\t10090\tTrim12a
10\thuman\t9606\tTRIM5
"""
STATES = ("state\tspecies\tcounterpart\tcounterpart_species\trelation\treference\tnote\n"
          "Krt8+ ADI\tmouse\tTransitional AT2\thuman\tequivalent\tref A\t\n"
          "Krt8+ ADI\tmouse\tAberrant basaloid\thuman\tpartial\tref B\tbasal features\n"
          "AT2\t\tAT2\t\tsame\tref C\t\n"
          "SCGB3A2+ secretory\thuman\t\tmouse\tnone\tref D\tno respiratory bronchioles in mouse\n")


@pytest.fixture
def cs(tmp_path, monkeypatch):
    (tmp_path / "hom.rpt").write_text(MGI)
    (tmp_path / "corr.tsv").write_text(STATES)
    monkeypatch.setattr(orthology, "ROOT", tmp_path)
    monkeypatch.setattr(orthology, "_cs", lambda: {"orthology": "hom.rpt", "states": "corr.tsv"})
    orthology.pairs.cache_clear(), orthology.state_table.cache_clear()
    yield
    orthology.pairs.cache_clear(), orthology.state_table.cache_clear()


def test_one_to_one_only(cs):
    m = orthology.translate(["SPP1", "Krt8", "CCL3", "MMP7", "FOO"], "human", "mouse")
    assert m == {"SPP1": "Spp1", "Krt8": "Krt8", "CCL3": None, "MMP7": None, "FOO": None}
    assert orthology.translate(["Ear2", "Spp1"], "mouse", "human") == {"Ear2": None, "Spp1": "SPP1"}
    # a gene in several one-to-one classes: the same-symbol partner, else none
    assert orthology.translate(["CLDN4", "TRIM5"], "human", "mouse") == {"CLDN4": "Cldn4", "TRIM5": None}
    assert orthology.translate(["Cldn13", "Trim30a"], "mouse", "human") == {"Cldn13": None, "Trim30a": None}


def test_signature_rows_translated_and_named(cs):
    sigs = pd.DataFrame({"claim_id": "x", "gene": ["SPP1", "CCL3", "KRT8"], "kind": "named_genes"})
    out, note = orthology.translate_sigs(sigs, "human", "mouse")
    assert list(out.gene) == ["Spp1", "Krt8"] and "2 of 3" in note and "CCL3" in note
    same, n2 = orthology.translate_sigs(sigs, "human", "human")
    assert same is sigs and n2 == ""


def test_state_counterparts(cs):
    assert [x[0] for x in orthology.state_counterparts("Krt8+ ADI", "mouse", "human")] == ["Transitional AT2",
                                                                                         "Aberrant basaloid"]
    assert orthology.state_counterparts("AT2", "human", "mouse")[0][:2] == ("AT2", "same")
    assert orthology.state_counterparts("SCGB3A2+ secretory", "human", "mouse")[0][:2] == ("", "none")
    assert orthology.state_counterparts("Club", "human", "mouse") == []


def test_off_without_config(monkeypatch):
    monkeypatch.setattr(orthology, "_cs", lambda: {})
    orthology.state_table.cache_clear()
    assert not orthology.enabled() and orthology.state_counterparts("AT2", "human", "mouse") is None
