"""Synthesis layer (docs/synthesis.md): the rating rule, strata, the narrative checks, and off = unchanged."""
import sqlite3

import pandas as pd

from oktopy import synthesis as sy

S, P, I, C, U = "Supported", "Partly supported", "Inconclusive", "Contradicted", "Untested"


def r(*members):
    return sy.rate([(st, v, c, p) for st, v, c, p in members])


def test_rule_verdicts():
    assert r()["verdict"] == "not yet tested"
    assert r(("supporting", U, None, "a"))["verdict"] == "not yet tested"
    assert r(("supporting", S, "High", "a"), ("supporting", S, "Moderate", "b"))["verdict"] == "supported"
    # 2 for, 1 unsettled: F = 2/3 T -> supported; 1 for, 1 unsettled -> partly
    assert r(("supporting", S, "Low", "a"), ("supporting", S, "Low", "b"), ("supporting", I, None, "c"))["verdict"] == "supported"
    assert r(("supporting", S, "Low", "a"), ("supporting", I, None, "b"))["verdict"] == "partly supported"
    assert r(("supporting", P, "Low", "a"))["verdict"] == "partly supported"
    # mostly unsettled: a little weight for is not enough for partly supported
    assert r(("supporting", P, "Low", "a"), *[("supporting", I, None, x) for x in "bcdefg"])["verdict"] == "inconclusive"
    assert r(("supporting", S, "Low", "a"), ("supporting", C, "Low", "b"))["verdict"] == "contested"
    # an opposing member that is supported counts against; a contradicted one for
    assert r(("supporting", S, "Low", "a"), ("opposing", S, "Low", "b"))["verdict"] == "contested"
    assert r(("opposing", C, "Low", "a"))["verdict"] == "supported"
    assert r(("supporting", C, "Low", "a"), ("supporting", C, "Low", "b"))["verdict"] == "contradicted"
    assert r(("supporting", I, None, "a"), ("supporting", I, None, "b"))["verdict"] == "inconclusive"
    assert r(("supporting", C, "Low", "a"), ("supporting", I, None, "b"))["verdict"] == "inconclusive"
    # untested members do not count
    assert r(("supporting", S, "Low", "a"), ("supporting", U, None, "b"))["verdict"] == "supported"


def test_rule_certainty():
    two = r(("supporting", S, "High", "a"), ("supporting", S, "Moderate", "b"))
    assert two["certainty"] == "Moderate"  # median of High, Moderate = the lower one
    one_paper = r(("supporting", S, "High", "a"), ("supporting", S, "High", "a"))
    assert one_paper["certainty"] == "Moderate"  # one paper: one level down
    assert r(("supporting", S, "Very low", "a"))["certainty"] == "Very low"  # floor
    assert r(("supporting", S, "Low", "a"), ("supporting", C, "Low", "b"))["certainty"] is None


def test_strata():
    strata = [dict(id="human_lung", claims=dict(organisms=["human"], regions=["lung", "airway"]),
                   datasets=dict(organism=["Homo sapiens"])),
              dict(id="mouse", claims=dict(organisms=["mouse"]), datasets=dict(organism=["Mus musculus"]))]
    assert sy.stratum_of(dict(organisms="human", regions="lung;airway"), strata, "claims") == "human_lung"
    assert sy.stratum_of(dict(organisms="human", regions="lung;BAL"), strata, "claims") is None
    assert sy.stratum_of(dict(organisms="human;mouse", regions="lung"), strata, "claims") is None
    assert sy.stratum_of(dict(organisms="mouse", regions="lung"), strata, "claims") == "mouse"
    assert sy.stratum_of(dict(organism="Mus musculus"), strata, "datasets") == "mouse"


def _project(tmp_path, statements, narrative):
    (tmp_path / "claims").mkdir()
    (tmp_path / "claims" / "synthesis.yaml").write_text(statements)
    (tmp_path / "claims" / "narrative.md").write_text(narrative)
    cfg = dict(strata=[dict(id="h", label="Human", claims=dict(organisms=["human"]), datasets=dict(organism=["Homo sapiens"])),
                       dict(id="m", label="Mouse", claims=dict(organisms=["mouse"]), datasets=dict(organism=["Mus musculus"]))])
    claims = pd.DataFrame(dict(claim_id=["a1", "a2", "b1", "m1"], paper=["a", "a", "b", "m"], verdict=[S, S, C, None],
                               certainty=["Moderate", "Low", "Low", None], organisms=["human", "human", "human", "mouse"],
                               origin="published"))
    tests = pd.DataFrame(dict(claim_id=["a1", "a1", "a2", "b1", "m1"], dataset=["d1", "d2", "d1", "d1", "d3"],
                              outcome=["reproduced", "direction_only", "reproduced", "not_reproduced", "not_testable"]))
    datasets = pd.DataFrame(dict(dataset=["d1", "d2", "d3"], organism=["Homo sapiens", "Homo sapiens", "Mus musculus"]))
    return sy.build(cfg, tmp_path, claims, tests, datasets)


STMTS = """statements:
  - {id: S1, statement: X rises in human disease, short: X rises, supporting: [a1, a2]}
  - {id: S2, statement: Y is lost, short: Y lost, supporting: [a1], opposing: [b1]}
  - {id: S3, statement: Z in mice, short: Z mice, supporting: [m1]}
"""


def test_build_and_numbers(tmp_path):
    res = _project(tmp_path, STMTS, "## overview: O\nThe atlas re-tests {field.claims} claims.\n\n"
                   "## h: Human\nX rises [[S1|supported]] and Y [[S2|supported]].\n\n## m: Mouse\nUntested [[S3|not yet tested]].\n")
    st = res["statements"].set_index("statement_id")
    assert st.loc["S1", "verdict"] == "supported" and st.loc["S1", "stratum"] == "h"
    assert st.loc["S1", "datasets"] == 2 and st.loc["S1", "tests"] == 3 and st.loc["S1", "papers"] == 1
    assert st.loc["S2", "verdict"] == "supported"  # opposing claim contradicted counts for
    assert st.loc["S3", "verdict"] == "not yet tested" and st.loc["S3", "stratum"] == "m"
    assert res["values"]["field.claims"] == 4 and res["values"]["stratum.h.datasets"] == 2
    assert (res["problems"].level == "error").sum() == 0, res["problems"]
    html = res["sections"].set_index("section").loc["overview", "html"]
    assert "re-tests 4 claims" in html
    assert 'href="#statement/S1"' in res["sections"].set_index("section").loc["h", "html"]
    stmts, rel = sy.consensus_tables(res)
    assert set(rel.relation) == {"supports_statement", "opposes_statement"} and len(stmts) == 3


def test_narrative_checks(tmp_path):
    res = _project(tmp_path, STMTS, "## overview: O\nWe looked at 12 papers.\n\n"
                   "## h: Human\nX rises [[S1|contradicted]]. This sentence cites nothing. Also [[nope]] and {field.bogus}.\n")
    p = res["problems"]
    errs = " | ".join(p[p.level == "error"].problem)
    assert "numbers typed" in errs
    assert "cited as 'contradicted'" in errs
    assert "sentence without a citation" in errs
    assert "neither a statement nor a claim" in errs
    assert "{field.bogus}" in errs
    assert "S3" in set(p[p.level == "warning"].item)  # not cited


def test_curated_verdict_is_flagged(tmp_path):
    res = _project(tmp_path, STMTS.replace("short: Z mice,", "short: Z mice, verdict: supported,"), "## overview: O\nText.\n")
    st = res["statements"].set_index("statement_id")
    assert st.loc["S3", "verdict"] == "supported" and st.loc["S3", "computed_verdict"] == "not yet tested"
    assert any("differs from the computed" in x for x in res["problems"].problem)


def test_off_is_unchanged(store_db):
    from oktopy import atlas
    from oktopy import config as cfg
    assert sy.settings(cfg.CONFIG) is None
    con = sqlite3.connect(store_db)
    names = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    con.close()
    assert not any(n.startswith("synthesis_") for n in names)
    assert atlas.synthesis_data(store_db) == {}


def test_unrated_members_are_untested(tmp_path):
    res = _project(tmp_path, STMTS, "## overview: O\nText.\n")
    st = res["statements"].set_index("statement_id")
    assert st.loc["S3", "tested"] == 0 and st.loc["S3", "member_verdicts"] == "1 Untested"  # m1 verdict None


def test_list_items_abbreviations_headings(tmp_path):
    res = _project(tmp_path, STMTS, "## overview: O\nText.\n\n## h: Human\n- X rises [[S1|supported]]\n"
                   "- Y falls in other cells\n\nCells rise, e.g. Fibroblasts, vs. controls [[S2|supported]].\n\n"
                   "## Bad heading\n")
    errs = list(res["problems"][res["problems"].level == "error"].problem)
    assert sum("sentence without a citation" in e for e in errs) == 1 and any("Y falls" in e for e in errs)
    assert any("heading without an id" in e for e in errs)


def test_sentences():
    assert sy.sentences("A rises, e.g. B. Then C [[x]]. Smith et al. Found it.") == ["A rises, e.g. B.", "Then C [[x]].",
                                                                                   "Smith et al. Found it."]
