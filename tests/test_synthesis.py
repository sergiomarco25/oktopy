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


def test_atlas_script_has_no_repeated_top_level_names():
    """A name declared twice at the top level of the page script is a SyntaxError: the browser runs none of the
    script and the page stays empty (0.5.0 declared SYN twice). Checks const/let/var/function/class declarations."""
    import collections
    import re
    from pathlib import Path
    import oktopy
    from oktopy.atlas import template_text
    t = template_text()
    js = t[t.index("<script>") + 8:t.rindex("</script>")]
    names, depth, i, n = collections.Counter(), 0, 0, len(js)
    decl = re.compile(r"(?:const|let|var)\s+([A-Za-z_$][\w$]*)|(?:async\s+)?function\s*\*?\s*([A-Za-z_$][\w$]*)|class\s+([A-Za-z_$][\w$]*)")
    while i < n:  # walk the script, skipping strings, templates, comments and regex literals, tracking brace depth
        c = js[i]
        if c in "\"'":
            j = i + 1
            while js[j] != c:
                j += 2 if js[j] == "\\" else 1
            i = j + 1
            continue
        if c == "`":  # template literal, with nested ${ ... } (brace-balanced, may hold further templates)
            stack, j = [0], i + 1
            while stack:
                d = js[j]
                if d == "\\":
                    j += 2
                    continue
                if stack[-1] == 0:
                    if d == "`":
                        stack.pop()
                    elif js.startswith("${", j):
                        stack.append(1)
                        j += 1
                else:
                    if d == "{":
                        stack[-1] += 1
                    elif d == "}":
                        stack[-1] -= 1
                        if stack[-1] == 0:
                            stack.pop()
                    elif d == "`":
                        stack.append(0)
                    elif d in "\"'":
                        k = j + 1
                        while js[k] != d:
                            k += 2 if js[k] == "\\" else 1
                        j = k
                    elif d == "/" and js[:j].rstrip()[-1:] in tuple("(,=:[!&|?{};+-*%<>~^"):
                        # a regex literal inside ${ ... }, such as .replace(/"/g, ...): its quotes open no string
                        k, cls = j + 1, False
                        while cls or js[k] != "/":
                            if js[k] == "\\":
                                k += 1
                            elif js[k] == "[":
                                cls = True
                            elif js[k] == "]":
                                cls = False
                            k += 1
                        j = k
                j += 1
            i = j
            continue
        if js.startswith("//", i):
            i = js.index("\n", i)
            continue
        if js.startswith("/*", i):
            i = js.index("*/", i) + 2
            continue
        if c == "/":  # a regex literal when the previous token cannot end an expression
            prev = js[:i].rstrip()[-1:]
            if prev and prev in "(,=:[!&|?{};+-*%<>~^" or js[:i].rstrip().endswith(("return", "typeof")):
                j, cls = i + 1, False
                while cls or js[j] != "/":
                    if js[j] == "\\":
                        j += 1
                    elif js[j] == "[":
                        cls = True
                    elif js[j] == "]":
                        cls = False
                    j += 1
                i = j + 1
                continue
        if c in "{(":
            depth += 1
        elif c in "})":
            depth -= 1
        elif depth == 0 and (i == 0 or not (js[i - 1].isalnum() or js[i - 1] in "_$.")):
            m = decl.match(js, i)
            if m:
                names[m.group(1) or m.group(2) or m.group(3)] += 1
                if m.group(1):  # a comma list at depth 0: const A = ..., B = ...
                    k, d2 = m.end(), 0
                    while k < n and not (d2 == 0 and js[k] in ";\n"):
                        if js[k] in "([{":
                            d2 += 1
                        elif js[k] in ")]}":
                            d2 -= 1
                        elif d2 == 0 and js[k] == ",":
                            mm = re.match(r",\s*([A-Za-z_$][\w$]*)\s*=", js[k:])
                            if mm:
                                names[mm.group(1)] += 1
                        k += 1
                i = m.end()
                continue
        i += 1
    assert depth == 0
    assert len(names) > 100
    assert [k for k, v in names.items() if v > 1] == []


def test_rules_for_the_atlas_match_the_rating():
    from oktopy import synthesis
    r = synthesis.rules()
    assert r["version"] == synthesis.RULES_VERSION
    assert {k: tuple(v) for k, v in r["weights"].items()} == synthesis.WEIGHTS
