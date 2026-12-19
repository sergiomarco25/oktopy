"""Experiment records (oktopy.experiments): the rules every record must meet, on the worked example and on small
fixtures that must fail; the store, knowledge graph, MCP tools and release diff that show them; and that the rating
never reads them.

Needs pandas, pyyaml and jsonschema; the atlas check also needs node (skipped without it).
"""
import json
import os
import shutil
import sqlite3
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from oktopy import experiments as X
from oktopy import schema
from oktopy.contexts import CONTRAST_LABELS, contrast_of

PROJ = Path(os.environ["OKTOPY_PROJECT"])


def claim(cid, **kw):
    c = dict(id=cid, paper=cid.split("-")[0], statement="s", quote="", modality="snRNA", claim_type="de_gene",
             direction="up", comparison="case vs control")
    c.update(kw)
    return c


def record(eid, claims, **kw):
    r = dict(id=eid, paper=eid.split("-")[0], claims=claims, statement="An experiment.", quote=f"quote of {eid}",
             figure=f"Fig. {eid[-2:]}", assay="RNAscope", readout="mRNA", targets=["SPP1"], region="front",
             cell_type="Immune", comparison="case vs control", direction="up", n_case=4, n_ref=4,
             unit_of_analysis="donors", tissue_source="same_cohort", result="confirms")
    r.update(kw)
    return r


def check(records, claims, aliases=None):
    groups = {}
    for r in records:
        groups.setdefault(r["paper"], []).append(r)
    return X.check(sorted(groups.items()), claims,
                   claim_contrast={c["id"]: contrast_of(c["comparison"]) for c in claims}, contrast_of=contrast_of,
                   kind_of=lambda k: (CONTRAST_LABELS.get(k) or ("",))[0],
                   aliases={"CD45": "PTPRC"} if aliases is None else aliases, claim_modalities=["imaging"],
                   validator=X.validator(schema.experiment_schema()))


def fields(problems):
    return {(i, f) for i, f, _ in problems}


CLAIMS = [claim("p2020-C01"), claim("p2020-C02", direction="NA", comparison="case vs control"),
          claim("p2020-C03", claim_type="state_existence", direction="exists", comparison="within cases"),
          claim("p2020-C04", modality="imaging"), claim("q2021-C01")]
SEQ = [c for c in CLAIMS if c["modality"] != "imaging"]


# ---------------------------------------------------------------- the worked example
def test_example_records_follow_every_rule():
    claims = [c for f in sorted((PROJ / "claims").glob("*.yaml")) if f.stem not in
              ("claims", "findings", "background", "questions", "synthesis", "experiments")
              for c in yaml.safe_load(f.read_text()) or []]
    groups = X.load(PROJ / "claims" / "experiments")
    assert {r["result"] for _, recs in groups for r in recs} >= {"confirms", "contradicts", "not_significant"}
    assert X.check_project(PROJ, claims=claims) == []


def test_schema_is_valid_and_written():
    import jsonschema
    s = schema.experiment_schema()
    jsonschema.Draft7Validator.check_schema(s)
    assert {"id", "claims", "targets", "result"} <= set(s["required"])
    assert s["properties"]["result"]["enum"] == ["confirms", "direction_only", "not_significant", "contradicts",
                                                  "no_contrast"]


# ---------------------------------------------------------------- 1. schema and ids
def test_ids_are_paper_E_nn_in_order_and_unique():
    good = record("p2020-E01", ["p2020-C01"])
    assert check([good], SEQ) == []
    p = check([good, record("p2020-E03", ["p2020-C01"], quote="other", figure="Fig. 9")], SEQ)
    assert ("p2020-E03", "id") in fields(p)
    p = check([record("p2020-E01", ["p2020-C01"], readout="RNA")], CLAIMS)  # not in the vocabulary
    assert ("p2020-E01", "readout") in fields(p)
    p = check([record("p2020-E01", ["p2020-C01"], quote=" ".join(["word"] * 41))], CLAIMS)
    assert ("p2020-E01", "quote") in fields(p)


# ---------------------------------------------------------------- 2. and 3. links
def test_links_point_to_existing_sequencing_claims_of_the_same_paper():
    p = check([record("p2020-E01", ["p2020-C09"])], CLAIMS)
    assert ("p2020-E01", "claims") in fields(p)
    p = check([record("p2020-E01", ["q2021-C01"])], CLAIMS)
    assert any("claim of q2021" in m for *_, m in p)
    p = check([record("p2020-E01", ["p2020-C04"])], CLAIMS)
    assert any("rests only on imaging" in m for *_, m in p)
    p = check([record("p2020-E01", [])], CLAIMS)
    assert ("p2020-E01", "claims") in fields(p)


# ---------------------------------------------------------------- 4. no experiment stored twice
def test_no_experiment_is_stored_as_a_claim_too():
    p = check([], CLAIMS)
    assert ("p2020-C04", "modality") in fields(p)  # an imaging claim
    claims = SEQ
    assert check([], claims) == []
    p = check([record("p2020-E01", ["p2020-C01"], former_claim_id="p2020-C02")], claims)
    assert ("p2020-E01", "former_claim_id") in fields(p)  # the converted claim is still there
    two = [record("p2020-E01", ["p2020-C01"], figure="Fig. 1"),
           record("p2020-E02", ["p2020-C01"], figure="Fig. 1", quote="another quote")]
    assert ("p2020-E02", "figure") in fields(check(two, claims))
    quoted = [dict(c, quote="the same words") if c["id"] == "p2020-C01" else c for c in claims]
    p = check([record("p2020-E01", ["p2020-C01"], quote="the same words")], quoted)
    assert ("p2020-E01", "quote") in fields(p)


def test_a_claim_kept_as_a_claim_may_rest_on_an_experiment():
    """kept_as_claim: an imaging claim the paper states as a conclusion, which no sequencing claim states, stays a claim
    when it says why and a record documents its experiment; the record may link to it."""
    kept = SEQ + [claim("p2020-C04", modality="imaging", direction="enriched", comparison="marker+ vs marker- cells",
                        kept_as_claim="a conclusion of the paper that no sequencing claim states")]
    rec = record("p2020-E01", ["p2020-C04"], comparison="marker+ vs marker- cells", direction="enriched")
    assert check([rec], kept) == []  # the same comparison text needs no contrast rule and no note
    assert ("p2020-C04", "kept_as_claim") in fields(check([], kept))  # no record documents the experiment
    seq = SEQ + [claim("p2020-C06", kept_as_claim="why")]
    assert ("p2020-C06", "kept_as_claim") in fields(check([], seq))  # a sequencing claim needs no exception
    assert ("p2020-E01", "claims") in fields(check([rec], CLAIMS))  # without the field the link still fails


# ---------------------------------------------------------------- 5. the experiment supports the linked claim
def test_agreement_with_the_linked_claim():
    claims = CLAIMS + [claim("p2020-C05", claim_type="composition", direction="enriched")]
    ok = [record("p2020-E01", ["p2020-C01"], result="direction_only"),
          record("p2020-E02", ["p2020-C01"], direction="down", result="contradicts", figure="Fig. 2", quote="b"),
          record("p2020-E03", ["p2020-C03"], comparison="none", direction="NA", result="no_contrast", quote="c"),
          record("p2020-E04", ["p2020-C01"], comparison="late-stage cases vs control", quote="d", figure="Fig. 4",
                 notes="Comparison differs: late-stage cases only.")]
    assert [x for x in check(ok, claims) if x[0] != "p2020-C04"] == []
    # negative fixtures that must fail
    bad = check([record("p2020-E01", ["p2020-C05"], direction="down")], claims)  # confirms, down vs enriched
    assert ("p2020-E01", "direction") in fields(bad)
    bad = check([record("p2020-E01", ["p2020-C02"], direction="up")], claims)  # confirms a no-difference claim
    assert ("p2020-E01", "direction") in fields(bad)
    bad = check([record("p2020-E01", ["p2020-C01"], direction="up", result="contradicts")], claims)
    assert ("p2020-E01", "direction") in fields(bad)
    bad = check([record("p2020-E01", ["p2020-C01"], comparison="none", direction="NA", result="no_contrast")], claims)
    assert ("p2020-E01", "claims") in fields(bad)  # a two-group claim with a direction needs a contrast
    bad = check([record("p2020-E01", ["p2020-C01"], comparison="late-stage cases vs control")], claims)
    assert ("p2020-E01", "comparison") in fields(bad)  # another contrast, not explained in the notes
    bad = check([record("p2020-E01", ["p2020-C01"], comparison="none", direction="up", result="confirms")], claims)
    assert ("p2020-E01", "direction") in fields(bad)


def test_direction_table():
    assert X.same_direction("up", "enriched") and X.same_direction("associated_neg", "down")
    assert X.opposite_direction("down", "associated_pos") and not X.same_direction("NA", "NA")
    assert not X.same_direction("exists", "exists")


# ---------------------------------------------------------------- 6. targets are symbols
def test_targets_are_gene_symbols():
    p = check([record("p2020-E01", ["p2020-C01"], targets=["CD45"])], CLAIMS)
    assert ("p2020-E01", "targets") in fields(p)
    p = check([record("p2020-E01", ["p2020-C01"], counterstain=["CD45"])], CLAIMS)
    assert ("p2020-E01", "counterstain") in fields(p)
    assert X.read_aliases(PROJ / "claims" / "vocab" / "target_aliases.tsv")["CD31"] == "PECAM1"


# ---------------------------------------------------------------- store, graph, MCP
def test_store_holds_the_experiments(store_db):
    con = sqlite3.connect(store_db)
    n = con.execute("SELECT count(*) FROM experiment").fetchone()[0]
    links = set(con.execute("SELECT experiment_id, claim_id FROM experiment_claim"))
    assert n == 4 and ("smith2024-E01", "smith2024-C02") in links
    assert (PROJ / "claims" / "store" / "experiment.tsv").is_file()
    from oktopy import kg
    g = kg.build(store_db)
    assert g.nodes["experiment:smith2024-E01"]["type"] == "experiment"
    rels = {(r, d) for s, r, d, _ in g.edges if s == "experiment:smith2024-E01"}
    assert ("checks", "claim:smith2024-C02") in rels and ("measures_gene", "gene:SPP1") in rels


def test_mcp_tools_show_experiments(store_db):
    from oktopy import mcp_server as M
    c = M.t_get_claim("smith2024-C02")
    assert [x["experiment_id"] for x in c["experiments"]] == ["smith2024-E01"]
    w = M.t_search_claims(has_experiment=True, limit=100)
    assert {x["claim_id"] for x in w["claims"]} == {"smith2024-C01", "smith2024-C02", "smith2024-C04",
                                                   "jones2025-C02"}
    assert {x["claim_id"] for x in M.t_search_claims(assay="IHC", limit=100)["claims"]} == {"smith2024-C01",
                                                                                         "jones2025-C02"}
    wo = M.t_search_claims(has_experiment=False, limit=100)
    assert not {x["claim_id"] for x in wo["claims"]} & {x["claim_id"] for x in w["claims"]}
    assert M.t_gene("PTPRC")["experiments_measuring_gene"]


# ---------------------------------------------------------------- 7. the rating never reads experiments
RATED = ("verdict", "certainty", "rating", "score")


def _ratings(db):
    con = sqlite3.connect(db)
    cols = [r[1] for r in con.execute("PRAGMA table_info(claim)")]
    want = [c for c in RATED if c in cols]
    return {r[0]: r[1:] for r in con.execute(f"SELECT claim_id, {', '.join(want)} FROM claim")}


def test_rating_is_unchanged_without_the_experiments(store_db, tmp_path):
    copy = tmp_path / "noexp"
    shutil.copytree(PROJ, copy, ignore=shutil.ignore_patterns("__pycache__"))
    shutil.rmtree(copy / "claims" / "experiments")
    (copy / "claims" / "experiments.yaml").unlink()
    env = {**os.environ, "OKTOPY_PROJECT": str(copy)}
    for step in (["merge"], ["contexts"], ["store"], ["rating"], ["store"]):
        r = subprocess.run([sys.executable, "-m", "oktopy", *step], cwd=copy, env=env, capture_output=True, text=True)
        assert r.returncode == 0, (step, r.stdout[-1500:], r.stderr[-1500:])
    other = copy / store_db.relative_to(PROJ)
    assert sqlite3.connect(other).execute("SELECT count(*) FROM experiment").fetchone()[0] == 0
    assert _ratings(other) == _ratings(store_db)


# ---------------------------------------------------------------- 8. release diff
def test_release_diff_reports_a_converted_claim_as_moved(store_db, tmp_path):
    from oktopy import release_diff as rd
    old = tmp_path / "old.sqlite"
    shutil.copy(store_db, old)
    con = sqlite3.connect(old)
    con.execute("INSERT INTO claim (claim_id, statement, verdict) VALUES ('smith2024-C07', 'Imaging claim.', "
                "'Untested')")
    con.commit()
    con.close()
    rows, labels = rd.diff(old, store_db)
    assert {(r["claim_id"], r["change"], r["new"]) for r in rows} == {("smith2024-C07", "moved_to_experiment",
                                                                      "smith2024-E03")}
    rd.write(rows, labels, tmp_path / "out")
    assert "moved to experiment `smith2024-E03`" in (tmp_path / "out" / "CHANGES.md").read_text()


def test_a_public_release_drops_the_experiments_of_private_papers(store_db, tmp_path):
    from oktopy import release
    db = tmp_path / "public.sqlite"
    shutil.copy(store_db, db)
    con = sqlite3.connect(db)
    removed = release.make_public(con, [], ["smith2024"])
    left = {r[0] for r in con.execute("SELECT paper FROM experiment")}
    links = con.execute("SELECT count(*) FROM experiment_claim WHERE claim_id LIKE 'smith2024-%'").fetchone()[0]
    con.close()
    assert removed["experiments of private papers"] == 3 and left == {"jones2025"} and links == 0


# ---------------------------------------------------------------- 10. atlas
def test_atlas_shows_experiments(store_db, tmp_path):
    node = shutil.which("node")
    if node is None:
        if os.environ.get("OKTOPY_E2E") == "1":
            pytest.fail("node not installed")
        pytest.skip("node not installed")
    out = tmp_path / "atlas.html"
    r = subprocess.run([sys.executable, "-m", "oktopy", "atlas", "--out", str(out)], cwd=PROJ, capture_output=True,
                       text=True)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    s = out.read_text()
    i = s.index("const D = ") + len("const D = ")
    d, _ = json.JSONDecoder().raw_decode(s[i:])
    assert len(d["experiments"]) == 4
    smoke = Path(__file__).parent / "atlas_smoke.js"
    r = subprocess.run([node, str(smoke), str(out)], capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.startswith("ok"), r.stdout[-2000:] + r.stderr[-4000:]
    assert "experiments ok" in r.stdout
