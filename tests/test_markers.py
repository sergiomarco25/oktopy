"""Marker records (oktopy.markers): the rules every record must meet, on the worked example and on small fixtures
that must fail; the quote check against a full text; the store tables, the MCP tools and the public release that
show them; the atlas pages; and that the rating never reads them.

Needs pandas, pyyaml and jsonschema; the atlas check also needs node (skipped without it).
"""
import json
import os
import shutil
import sqlite3
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
import yaml

from oktopy import markers as M
from oktopy import schema

PROJ = Path(os.environ["OKTOPY_PROJECT"])


def record(mid, **kw):
    r = dict(id=mid, paper=mid.split("-")[0], datasets=["d1"], level="class", label="immune cells", class_="Immune",
             genes=["PTPRC", "CD74"], quote=f"quote of {mid}", location="Results, first section", species="human")
    r["class"] = r.pop("class_")
    r.update(kw)
    return r


def check(records, **kw):
    """oktopy.markers.check on records grouped into files by the paper part of their id."""
    from oktopy import experiments
    groups = {}
    for r in records:
        groups.setdefault(r["id"].split("-")[0], []).append(r)
    args = dict(classes=["Immune", "Epithelial"], datasets={"d1", "d2"}, papers={"p2020", "q2021"},
                aliases={"CD45": "PTPRC"}, descriptors={"resting": "resting"},
                validator=experiments.validator(schema.marker_schema()))
    args.update(kw)
    return M.check(sorted(groups.items()), **args)


def fields(problems):
    return {(i, f) for i, f, _ in problems}


# ---------------------------------------------------------------- the worked example and the schema
def test_example_records_follow_every_rule():
    assert M.check_project(PROJ) == []
    assert len([r for _, rs in M.load(PROJ / "claims" / "markers") for r in rs]) == 11


def test_schema_is_valid_and_written():
    import jsonschema
    s = schema.marker_schema()
    jsonschema.Draft7Validator.check_schema(s)
    assert s["properties"]["level"]["enum"] == ["class", "subclass"]
    paths = schema.write(PROJ / "claims" / "schema")
    assert PROJ / "claims" / "schema" / "marker.schema.json" in paths


# ---------------------------------------------------------------- rules: each problem is reported
def test_a_good_record_passes():
    assert check([record("p2020-M01"), record("p2020-M02", level="subclass", label="Imm1", parent="immune cells",
                                              descriptor="resting", genes=["LYZ"])]) == []


def test_bad_class_unknown_dataset_alias_gene_and_duplicate_id_are_each_reported():
    bad = [record("p2020-M01", **{"class": "Immune cells"}), record("p2020-M02", datasets=["d1", "nowhere"]),
           record("p2020-M03", genes=["CD45", "CD74"]), record("p2020-M03")]
    p = check(bad)
    assert ("p2020-M01", "class") in fields(p)
    assert ("p2020-M02", "datasets") in fields(p)
    assert ("p2020-M03", "genes") in fields(p) and any("alias" in m and "PTPRC" in m for _, _, m in p)
    assert any(i == "p2020-M03" and f == "id" and m == "duplicate" for i, f, m in p)


def test_ids_papers_levels_species_and_descriptors():
    p = check([record("p2020-M02"), record("q2021-M01", paper="p2020"), record("z2030-M01"),
               record("q2021-M02", level="type", species="rat"),
               record("q2021-M03", level="subclass", parent="", descriptor="unheard of"),
               record("q2021-M04", genes=["CD74", "CD74"], quote=" ".join(["word"] * 41))])
    f = fields(p)
    assert ("p2020-M02", "id") in f  # numbered in order: the first record of a file is M01
    assert ("q2021-M01", "paper") in f and ("z2030-M01", "paper") in f
    assert {("q2021-M02", "level"), ("q2021-M02", "species")} <= f
    assert {("q2021-M03", "parent"), ("q2021-M03", "descriptor")} <= f
    assert {("q2021-M04", "genes"), ("q2021-M04", "quote")} <= f
    assert ("q2021-M03", "descriptor") in fields(check([record("q2021-M01"), record("q2021-M02"),
                                                       record("q2021-M03", level="subclass", parent="x",
                                                              descriptor="resting")], descriptors=None))


def test_merge_reports_the_problems_in_validation_tsv(tmp_path):
    copy = tmp_path / "proj"
    shutil.copytree(PROJ, copy, ignore=shutil.ignore_patterns("__pycache__"))
    f = copy / "claims" / "markers" / "jones2025.yaml"
    recs = yaml.safe_load(f.read_text())
    recs[0]["class"] = "Not a class"
    recs[1]["datasets"] = ["no-such-dataset"]
    recs[2]["genes"] = ["CD45"]
    recs[3]["id"] = recs[2]["id"]
    f.write_text(yaml.safe_dump(recs, sort_keys=False))
    alias = copy / "claims" / "vocab" / "target_aliases.tsv"
    r = subprocess.run([sys.executable, "-m", "oktopy", "merge"], cwd=copy, capture_output=True, text=True,
                       env={**os.environ, "OKTOPY_PROJECT": str(copy)})
    assert r.returncode == 0, r.stderr[-1500:]
    v = pd.read_csv(copy / "claims" / "validation.tsv", sep="\t")
    got = set(zip(v.claim, v.field))
    assert {("jones2025-M01", "class"), ("jones2025-M02", "datasets"), ("jones2025-M03", "genes")} <= got
    assert ((v.claim == "jones2025-M03") & (v.field == "id") & (v.problem == "duplicate")).any()
    assert "CD45" in alias.read_text()
    assert len(yaml.safe_load((copy / "claims" / "markers.yaml").read_text())) == 11


# ---------------------------------------------------------------- quotes against the full text
def test_quote_check_finds_verbatim_quotes(tmp_path):
    xml = tmp_path / "p2020.xml"
    xml.write_text("<article><body><sec><title>Results</title><p>Nuclei were clustered into seven cell types: "
                   "oligodendrocytes (<italic>MBP</italic>, <italic>PLP1</italic>), astrocytes&#x00A0;(GFAP)."
                   "</p><p>Second paragraph.</p></sec></body></article>")
    text = M.text_of(xml)
    good = record("p2020-M01", quote="clustered into seven cell types: oligodendrocytes (MBP, PLP1), astrocytes (GFAP)")
    loose = record("p2020-M02", quote="Clustered  into seven cell types — oligodendrocytes (MBP,PLP1)")
    wrong = record("p2020-M03", quote="clustered into eight cell types")
    across = record("p2020-M04", quote="astrocytes (GFAP). Second paragraph")
    dots = record("p2020-M05", quote="clustered into ... cell types")
    other = record("q2021-M01")
    p = M.quote_problems([good, loose, wrong, across, dots, other, other], {"p2020": text})
    assert fields(p) == {("p2020-M03", "quote"), ("p2020-M05", "quote"), ("q2021", "quote")}
    assert len(p) == 3  # a paper without a text is reported once
    assert M.read_texts(["p2020", "q2021"], tmp_path) == {"p2020": text}


def test_quotes_command_exits_1_on_a_missing_quote(tmp_path):
    texts = tmp_path / "texts"
    texts.mkdir()
    for p, recs in M.load(PROJ / "claims" / "markers"):
        (texts / f"{p}.txt").write_text("Intro. " + " ".join(r["quote"] + "." for r in recs) + " End.")
    env = {**os.environ, "OKTOPY_PROJECT": str(PROJ)}
    run = lambda *a: subprocess.run([sys.executable, "-m", "oktopy", "markers", "quotes", "--texts", str(texts), *a],  # noqa: E731
                                    cwd=PROJ, capture_output=True, text=True, env=env)
    r = run()
    assert r.returncode == 0 and "0 problems" in r.stdout, r.stdout + r.stderr
    (texts / "jones2025.txt").write_text("Nothing quoted here.")
    r = run("jones2025")
    assert r.returncode == 1 and "jones2025-M01\tquote\tnot found verbatim" in r.stdout


# ---------------------------------------------------------------- store tables and similarity
def test_jaccard_of_a_hand_made_pair():
    recs = [record("p2020-M01", level="subclass", parent="x", genes=["A", "B", "C"]),
            record("q2021-M01", level="subclass", parent="y", genes=["B", "C", "D", "E"]),
            record("q2021-M02", level="subclass", parent="y", genes=["A"], species="mouse"),
            record("q2021-M03", level="subclass", parent="y", genes=["A"], **{"class": "Epithelial"}),
            record("q2021-M04", genes=["A", "B"])]
    m, g, sim = M.tables(recs)
    assert len(m) == 5 and len(g) == 3 + 4 + 1 + 1 + 2
    assert [(s["marker_a"], s["marker_b"], s["jaccard"], s["n_shared"], s["shared"]) for s in sim] == [
        ("p2020-M01", "q2021-M01", 0.4, 2, "B;C")]  # |{B,C}| / |{A,B,C,D,E}|; other species, class or level: no pair
    assert M.jaccard([], []) == 0.0


def test_class_summary_and_consensus():
    recs = [record("p2020-M01", genes=["A", "B"]), record("q2021-M01", genes=["B", "C"]),
            record("r2022-M01", genes=["B", "A", "D"]), record("s2023-M01", genes=["E"]),
            record("q2021-M02", level="subclass", parent="x", genes=["Z"])]
    m, _, _ = M.tables(recs)
    s = M.class_summary(m)["Immune"]["human"]
    assert s["n_papers"] == 4 and s["consensus"] == ["B", "A"]  # B in 3 of 4, A in 2 of 4 (half, and at least 2)
    assert [x[:2] for x in s["genes"]][:2] == [["B", 3], ["A", 2]] and "Z" not in [x[0] for x in s["genes"]]
    one = M.class_summary(M.tables([record("p2020-M01", genes=["A"])])[0])["Immune"]["human"]
    assert one["consensus"] == []  # one paper is no consensus


def test_store_holds_the_markers(store_db):
    con = sqlite3.connect(store_db)
    assert con.execute("SELECT count(*) FROM marker").fetchone()[0] == 11
    assert con.execute("SELECT count(*) FROM marker_gene").fetchone()[0] == 29  # 15 + 14 genes
    j = con.execute("SELECT jaccard, n_shared, shared FROM marker_subclass_similarity WHERE marker_a = "
                    "'jones2025-M03' AND marker_b = 'smith2024-M05'").fetchone()
    assert j == (0.5, 2, "IFI6;ISG15")
    norm = dict(con.execute("SELECT marker_id, descriptor_norm FROM marker WHERE level = 'subclass'"))
    assert norm["jones2025-M03"] == norm["smith2024-M05"] == "interferon-responsive" and norm["jones2025-M04"] == ""
    for t in ("marker", "marker_gene", "marker_subclass_similarity"):
        assert (PROJ / "claims" / "store" / f"{t}.tsv").is_file()


def test_a_paper_row_without_pmid_keeps_the_pmids_as_written(tmp_path):
    """A marker-only source paper may be a preprint without a PMID; the other PMIDs must not become floats."""
    from oktopy.build_store import read_papers
    f = tmp_path / "papers.tsv"
    f.write_text("paper_id\tyear\tpmid\na2019\t2019\t31042697\nb2022\t2022\t\n")
    p = read_papers(f)
    assert p.pmid.tolist() == ["31042697", ""] and p.year.tolist() == [2019, 2022]


def test_mcp_tools_show_markers(store_db):
    from oktopy import mcp_server as S
    r = S.t_get_markers("immune")
    assert r["cell_type"] == "Immune" and r["n_records"] == 6
    assert r["class_markers"]["human"]["consensus"] == ["PTPRC"]
    assert [x["marker_b"] for x in r["similar_subclasses"]][:1] == ["smith2024-M05"]
    assert {x["marker_id"] for x in S.t_get_markers("Immune", level="subclass")["records"]} == {
        "smith2024-M05", "smith2024-M06", "jones2025-M03", "jones2025-M04"}
    assert S.t_get_markers("Imm1")["cell_type"] == "Immune"  # a paper's label finds its class
    assert {x["paper"] for x in S.t_get_markers("Immune", paper="jones2025")["records"]} == {"jones2025"}
    with pytest.raises(S.ToolError):
        S.t_get_markers("Nothing")
    assert {x["marker_id"] for x in S.t_gene("ifi6")["marker_records_naming_gene"]} == {"smith2024-M05",
                                                                                      "jones2025-M03"}
    assert "get_markers" in S.READ_ONLY_TOOLS


# ---------------------------------------------------------------- without markers: empty tables, same ratings
RATED = ("verdict", "certainty", "rating", "score")


def _ratings(db):
    con = sqlite3.connect(db)
    cols = [r[1] for r in con.execute("PRAGMA table_info(claim)")]
    want = [c for c in RATED if c in cols]
    return {r[0]: r[1:] for r in con.execute(f"SELECT claim_id, {', '.join(want)} FROM claim")}


def test_rating_is_unchanged_without_the_markers(store_db, tmp_path):
    copy = tmp_path / "nomarkers"
    shutil.copytree(PROJ, copy, ignore=shutil.ignore_patterns("__pycache__"))
    shutil.rmtree(copy / "claims" / "markers")
    (copy / "claims" / "markers.yaml").unlink()
    env = {**os.environ, "OKTOPY_PROJECT": str(copy)}
    for step in (["merge"], ["contexts"], ["store"], ["rating"], ["store"]):
        r = subprocess.run([sys.executable, "-m", "oktopy", *step], cwd=copy, env=env, capture_output=True, text=True)
        assert r.returncode == 0, (step, r.stdout[-1500:], r.stderr[-1500:])
    other = copy / store_db.relative_to(PROJ)
    con, ref = sqlite3.connect(other), sqlite3.connect(store_db)
    for t in ("marker", "marker_gene", "marker_subclass_similarity"):
        assert con.execute(f"SELECT count(*) FROM {t}").fetchone()[0] == 0
    assert not (copy / "claims" / "markers.yaml").exists()
    assert _ratings(other) == _ratings(store_db)
    assert pd.read_csv(copy / "claims" / "store" / "claim_rating.tsv", sep="\t").equals(
        pd.read_csv(PROJ / "claims" / "store" / "claim_rating.tsv", sep="\t"))
    tables = lambda c: {r[0] for r in c.execute("SELECT name FROM sqlite_master WHERE type='table'")}  # noqa: E731
    assert tables(con) == tables(ref)


# ---------------------------------------------------------------- public release
def test_a_public_release_scopes_the_markers(store_db, tmp_path):
    from oktopy import atlas, release
    db = tmp_path / "public.sqlite"
    shutil.copy(store_db, db)
    con = sqlite3.connect(db)
    removed = release.make_public(con, ["smith2024"], ["jones2025"])
    left = con.execute("SELECT DISTINCT paper, datasets FROM marker").fetchall()
    genes = {r[0] for r in con.execute("SELECT DISTINCT marker_id FROM marker_gene")}
    sims = con.execute("SELECT count(*) FROM marker_subclass_similarity WHERE marker_a LIKE 'jones2025%' "
                       "OR marker_b LIKE 'jones2025%'").fetchone()[0]
    con.close()
    assert removed["marker records of private papers"] == 5 and set(left) == {("smith2024", "")}
    assert removed["marker records without their private datasets"] == 6
    assert all(g.startswith("smith2024") for g in genes) and sims == 0
    d = atlas.markers_data(db)["markers"]  # the page data name the private dataset nowhere
    assert d["by_dataset"] == {} and all(r["datasets"] == [] for r in d["records"].values())


# ---------------------------------------------------------------- atlas
def _page_project(tmp_path):
    """The example with harmonised donor tables and cell-type reports for its two datasets and a third dataset whose
    source paper has no marker records, so the dataset pages show the genes section."""
    copy = tmp_path / "proj"
    shutil.copytree(PROJ, copy, ignore=shutil.ignore_patterns("__pycache__"))
    marks = {"Epithelial": ["EPCAM", "KRT8", "KRT18"], "Immune": ["PTPRC", "CD74", "LYZ"],
             "Fibroblast": ["COL1A1", "DCN", "LUM"], "Endothelial": ["PECAM1", "VWF", "CDH5"]}
    harm, ct = copy / "data" / "harmonised", copy / "data" / "results" / "celltypes"
    harm.mkdir(parents=True, exist_ok=True)
    ct.mkdir(parents=True, exist_ok=True)
    for ds in ("smith2024", "jones2025", "third"):
        pd.DataFrame([dict(dataset=ds, donor=f"{ds}_d{i}", sample=f"s{i}", region="front",
                           disease="case" if i % 2 else "control", sex="F" if i % 3 else "M", age=60 + i, pmi=5,
                           stage=i % 4) for i in range(8)]).to_csv(harm / f"{ds}_donors.tsv", sep="\t", index=False)
        classes = list(marks)
        genes = [g for c in classes for g in marks[c]]
        own = lambda c, g: g in marks[c]  # noqa: E731
        (ct / f"{ds}.json").write_text(json.dumps(dict(
            dataset=ds, classes=classes, genes=genes, gene_class={g: c for c in classes for g in marks[c]},
            mean=[[2.0 if own(c, g) else 0.2 for g in genes] for c in classes],
            frac=[[0.9 if own(c, g) else 0.1 for g in genes] for c in classes],
            z=[[1.5 if own(c, g) else -0.5 for g in genes] for c in classes], n_cells={c: 100 for c in classes},
            degs={c: [[g, 3.0, 0.9, 0.1, 0.0] for g in marks[c][:2]] for c in classes}, deg_method="synthetic",
            annotation=dict(kind="author", mapping=[["Epi", "Epithelial", 100]]))))
    return copy


def test_atlas_shows_the_markers(store_db, tmp_path):
    node = shutil.which("node")
    if node is None:
        if os.environ.get("OKTOPY_E2E") == "1":
            pytest.fail("node not installed")
        pytest.skip("node not installed")
    copy = _page_project(tmp_path)
    env = {**os.environ, "OKTOPY_PROJECT": str(copy)}
    out = tmp_path / "atlas.html"
    for step in (["store"], ["atlas", "--out", str(out)]):
        r = subprocess.run([sys.executable, "-m", "oktopy", *step], cwd=copy, env=env, capture_output=True, text=True)
        assert r.returncode == 0, (step, r.stdout[-1500:], r.stderr[-1500:])
    s = out.read_text()
    i = s.index("const D = ") + len("const D = ")
    d, _ = json.JSONDecoder().raw_decode(s[i:])
    assert len(d["markers"]["records"]) == 11 and set(d["markers"]["by_dataset"]) == {"smith2024", "jones2025"}
    assert ["jones2025-M03", "smith2024-M05", 0.5, 2, ["IFI6", "ISG15"]] in d["markers"]["similarity"]
    assert set(d["celltypes"]) == {"smith2024", "jones2025", "third"}
    smoke = Path(__file__).parent / "atlas_smoke.js"
    r = subprocess.run([node, str(smoke), str(out)], capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.startswith("ok"), r.stdout[-2000:] + r.stderr[-4000:]
    assert "markers ok (1 without records)" in r.stdout
    # in a real DOM (jsdom, where NODE_PATH finds it): the switch, the ordering toggle and the select re-render
    if subprocess.run([node, "-e", "require.resolve('jsdom')"], capture_output=True).returncode == 0:
        h = Path(__file__).parent / "js" / "atlas_harness.cjs"
        r = subprocess.run([node, str(h), str(out)], capture_output=True, text=True)
        res = json.loads(r.stdout)
        assert r.returncode == 0 and res["ok"], res["errors"][:5]
        assert res["markers"] == {"switch": 2, "order": 1, "select": 1}
