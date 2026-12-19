"""The worked example end to end: `oktopy example` then `oktopy run` (harmonise, pseudobulk, edgeR DE, re-tests,
meta-analysis, store, rating, atlas), and the verdicts of the claims whose answer the synthetic data plant.

Needs oktopy[analysis] and R with edgeR and data.table; skipped without them unless OKTOPY_E2E=1 (CI sets it, so a
missing dependency fails there instead of skipping). Takes a few minutes.
"""
import os
import shutil
import sqlite3
import subprocess
import sys

import pytest

from oktopy import example

REQUIRED = os.environ.get("OKTOPY_E2E") == "1"

# claim -> verdicts the planted effects allow (synthetic data: _synthetic.py in the example's loaders)
EXPECTED = {
    "smith2024-C01": {"Supported"},                     # immune share x2 in cases
    "jones2025-C01": {"Supported"},
    "smith2024-C02": {"Supported"},                     # SPP1 x3 in immune cells
    "smith2024-C03": {"Supported"},                     # interferon genes x2 / x1.6 in epithelial cells
    "jones2025-C03": {"Supported"},
    "smith2024-C04": {"Contradicted"},                  # HIF1A claimed up, planted down
    "smith2024-C06": {"Supported"},                     # MKI67 rises with stage
    "jones2025-C02": {"Inconclusive", "No effect"},     # COL3A1 claimed down, unchanged
    "smith2024-C05": {"Inconclusive", "Supported (no effect)"},  # endothelial share unchanged (needs power)
    "jones2025-C04": {"Untested"},                      # spatial claim, no spatial data
}


def _have_r():
    r = shutil.which("Rscript")
    if r is None:
        return False
    code = "suppressPackageStartupMessages({library(edgeR); library(data.table)})"
    return subprocess.run([r, "--vanilla", "-e", code], capture_output=True).returncode == 0


def _skip_or_fail(reason):
    if REQUIRED:
        pytest.fail(reason)
    pytest.skip(reason)


def _smoke_atlas(page, tmp_path):
    """Run the page in node (tests/atlas_smoke.js): as built, and with group comparisons added to its data."""
    import json
    from pathlib import Path
    node = shutil.which("node")
    if node is None:
        if REQUIRED:
            pytest.fail("node not installed")
        return
    smoke = Path(__file__).parent / "atlas_smoke.js"
    r = subprocess.run([node, str(smoke), str(page)], capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.startswith("ok"), r.stdout[-2000:] + r.stderr[-4000:]
    assert "donors ok" in r.stdout, "the dataset pages show no donor metadata (oktopy.donors)"
    # every route in a real DOM (jsdom), with the UMAP controls checked, where jsdom can be found (NODE_PATH)
    if subprocess.run([node, "-e", "require.resolve('jsdom')"], capture_output=True).returncode == 0:
        h = Path(__file__).parent / "js" / "atlas_harness.cjs"
        r = subprocess.run([node, str(h), str(page), "--max", "10"], capture_output=True, text=True)
        assert r.returncode == 0, r.stdout[-4000:] + r.stderr[-2000:]
    s = page.read_text()
    i = s.index("const D = ") + len("const D = ")
    d, n = json.JSONDecoder().raw_decode(s[i:])
    dss = [x["dataset"] for x in d["datasets"]]
    c = d["claims"][0]["id"]
    ev = [e for e in d["evidence"] if e["c"] == c]
    d["groups"] = {
        "by": {"species": "species", "tissue": "region"},
        "attrs": {x: {"species": "human" if k % 2 == 0 else "mouse"} for k, x in enumerate(dss)},
        "species_tests": [{**e, "role": "other_species", "con": "a", "cc": "b"} for e in ev],
        "group": [{"claim_id": c, "grouping": "species", "grp": g, "k": 2, "datasets": "", "z": 2.5, "p": 0.01,
                   "call": "holds", "est": 0.4, "se": 0.1, "own": int(g == "human")} for g in ("human", "mouse")],
        "diff": [{"claim_id": c, "grouping": "species", "n_groups": 2, "pattern": "holds in all", "q": 5.0, "df": 1,
                  "p_between": 0.02, "larger_in": "human", "few": 0}]}
    # annotated papers, cell-type summaries, untested reasons and a page name other than "atlas"
    def note(cl, verdict):
        return {"id": cl["id"], "statement": "s", "quote": "q", "location": "Results", "verdict": verdict,
                "certainty": "Low", "centrality": "headline", "cell_types": [], "genes": [], "direction": "up",
                "contrast": "x", "organisms": "human", "reasons": "r",
                "tests": [{"d": dss[0], "role": "replication", "o": "reproduced", "sp": "human"},
                          {"d": dss[-1], "role": "other_species", "o": "not_reproduced", "sp": "mouse", "con": "a"}],
                "groups": {"species": [{"g": "human", "k": 1, "call": "holds"}]},
                "statements": [{"id": "S1", "t": "t", "v": "Supported", "stance": "supports"}]}
    cl3 = d["claims"][:3]
    meta = {"first_author": "A", "year": "2020", "title": "T", "journal": "J", "doi": "10.1/x"}
    d["manuscripts"] = {
        cl3[0]["paper"]: {"paper": cl3[0]["paper"], "mode": "full", "meta": meta,
                          "claims": {x["id"]: note(x, v) for x, v in zip(cl3, ("Supported", "Contradicted", "Untested"))},
                          "blocks": [{"k": "h", "lv": 1, "t": "Results"}, {"k": "p", "s": ["One.", "Two."]},
                                     {"k": "fig", "lab": "Figure 1", "s": ["Caption."]}],
                          "main": {cl3[0]["id"]: [[1, 0]]}, "related": {cl3[1]["id"]: [[1, 1]]},
                          "unplaced": [cl3[2]["id"]], "authors": ["A B"], "journal": "J", "year": "2020",
                          "licence": "cc by", "licence_text": "", "licence_url": "", "title": "T", "pmcid": "PMC1",
                          "generated": "2026-12-11"},
        "otherpaper": {"paper": "otherpaper", "mode": "notes", "meta": meta, "reason": "not open access",
                       "claims": {x["id"]: note(x, "Inconclusive") for x in cl3}, "title": "U", "journal": "J",
                       "year": "2021", "authors": []}}
    d["celltypes"] = {dss[0]: {"classes": ["A", "B"], "n_cells": {"A": 10, "B": 20}, "genes": ["G1", "G2"],
                               "gene_class": {"G1": "A", "G2": "B"}, "mean": [[1, 0], [0, 2]],
                               "frac": [[0.9, 0.1], [0.05, 0.8]],
                               "annotation": {"label_column": "author_cell_type", "n_author_labels": 2,
                                              "mapping": [["a", "A", 10], ["b", "B", 20]],
                                              "marker_check": {"metric": "m", "value": 0.97, "text": "t"},
                                              "method": "m", "notes": "n"}}}
    d["untested"] = {d["claims"][-1]["id"]: ["design", "a reason"]}
    d["field"]["noun"] = "review"
    for c, (v, sc) in zip(d["claims"], [("Likely supported", 88.0), ("Likely not", 12.0), ("Supported", 99.0)]):
        c.update(verdict=v, score=sc, score_loo_min=sc - 5, score_loo_max=min(100, sc + 1), score_pivot=dss[0],
                 n_for=1, n_against=0)  # rules 3.0.0 claims: the score block and the new verdicts on every page
    cls0 = next((x["cell_class"] for x in d.get("comp", []) if x.get("cell_class")), "ALL")
    d["genes_cols"] = {"gene": ["G1", "G1", "G2", "g2"], "cell_class": ["ALL", cls0, "ALL", "ALL"],
                       "con": ["a", "a", "a", "b"], "est": [1.0, -0.5, -2.0, 1.5], "fdr": [0.01, 0.2, 0.001, 0.03],
                       "k": [2, 2, 3, 2], "frac_dir": [1.0, 0.5, 1.0, 1.0]}
    d["gene_contrasts"] = [{"code": "a", "label": "human: A"}, {"code": "b", "label": "mouse: B"}]
    g = tmp_path / "atlas_groups.html"
    g.write_text(s[:i] + json.dumps(d) + s[i + n:])
    r = subprocess.run([node, str(smoke), str(g)], capture_output=True, text=True)
    assert r.returncode == 0 and r.stdout.startswith("ok"), r.stdout[-2000:] + r.stderr[-4000:]


def test_worked_example_runs_and_rates_the_planted_claims(tmp_path):
    for mod in ("anndata", "scanpy"):
        try:
            __import__(mod)
        except ImportError:
            _skip_or_fail(f"{mod} missing (pip install 'oktopy[analysis]')")
    if not _have_r():
        _skip_or_fail("no Rscript with edgeR and data.table")
    out = example.make(tmp_path / "example")
    env = {**os.environ, "OKTOPY_PROJECT": str(out)}
    r = subprocess.run([sys.executable, "-m", "oktopy", "run"], cwd=out, env=env, capture_output=True, text=True,
                       timeout=3600)
    assert r.returncode == 0, r.stdout[-4000:] + r.stderr[-4000:]
    db = out / "data" / "results" / "store" / "claim_store.sqlite"
    con = sqlite3.connect(db)
    got = dict(con.execute("SELECT claim_id, verdict FROM claim WHERE origin = 'published'"))
    assert set(got) == set(EXPECTED)
    wrong = {c: (got[c], sorted(ok)) for c, ok in EXPECTED.items() if got[c] not in ok}
    assert not wrong, wrong
    n_tests = con.execute("SELECT count(DISTINCT dataset) FROM claim_dataset WHERE outcome != 'not_testable'").fetchone()[0]
    assert n_tests == 2
    assert (out / "reports" / "atlas.html").stat().st_size > 50_000
    _smoke_atlas(out / "reports" / "atlas.html", tmp_path)
    # the same store must give the same bytes: a set reaching the page once made the build depend on the hash seed,
    # which breaks a release checksum (the page carries the store's build time, not the clock)
    pages = []
    for seed in ("0", "1"):
        q = tmp_path / f"seed{seed}.html"
        r2 = subprocess.run([sys.executable, "-m", "oktopy", "atlas", "--out", str(q)], cwd=out,
                            env={**env, "PYTHONHASHSEED": seed}, capture_output=True, text=True, timeout=900)
        assert r2.returncode == 0, r2.stdout[-2000:] + r2.stderr[-2000:]
        pages.append(q.read_bytes())
    assert pages[0] == pages[1], "the atlas is not byte-reproducible across PYTHONHASHSEED"
    # certainty: two cohorts start at Moderate; never above High, the untested claim Very low
    cert = dict(con.execute("SELECT claim_id, certainty FROM claim WHERE origin = 'published'"))
    assert cert["jones2025-C04"] == "Very low" and {cert[c] for c in got} <= {"High", "Moderate", "Low", "Very low"}
    # experiments are never rated: the same store and rating without the experiment files rate every claim the same
    assert con.execute("SELECT count(*) FROM experiment").fetchone()[0] == 4
    cols = [r[1] for r in con.execute("PRAGMA table_info(claim)")]
    rated = [c for c in ("verdict", "certainty", "rating", "score", "est") if c in cols]
    q = f"SELECT claim_id, {', '.join(rated)} FROM claim"
    with_exp = {r[0]: r[1:] for r in con.execute(q)}
    con.close()
    aside = tmp_path / "experiments_aside"
    shutil.move(str(out / "claims" / "experiments"), aside)
    (out / "claims" / "experiments.yaml").unlink()
    try:
        for step in (["merge"], ["store"], ["rating"], ["store"]):
            r = subprocess.run([sys.executable, "-m", "oktopy", *step], cwd=out, env=env, capture_output=True,
                               text=True)
            assert r.returncode == 0, (step, r.stdout[-2000:], r.stderr[-2000:])
        c2 = sqlite3.connect(db)
        assert c2.execute("SELECT count(*) FROM experiment").fetchone()[0] == 0
        assert {r[0]: r[1:] for r in c2.execute(q)} == with_exp
        c2.close()
    finally:
        shutil.move(str(aside), out / "claims" / "experiments")
        for step in (["merge"], ["store"], ["rating"], ["store"]):
            subprocess.run([sys.executable, "-m", "oktopy", *step], cwd=out, env=env, capture_output=True, text=True)
    con = sqlite3.connect(db)
    # phase 7c perturbations on the example: the replay reproduces every perturbed row, and leave-one-donor-out runs
    import tomllib
    import pandas as pd
    dss = tomllib.loads((out / "config" / "project.toml").read_text())["pipeline"]["datasets"]
    r = subprocess.run([sys.executable, "-m", "oktopy", "perturb", *dss, "--reps", "3", "--fractions", "0.5"],
                       cwd=out, env=env, capture_output=True, text=True, timeout=1800)
    assert r.returncode == 0, r.stdout[-4000:] + r.stderr[-4000:]
    for ds in dss:
        d = out / "data" / "results" / "perturbation" / ds
        chk, lodo = pd.read_csv(d / "check.tsv", sep="\t"), pd.read_csv(d / "lodo.tsv", sep="\t")
        assert len(chk) and chk.ok.all() and chk.stored_ok.all(), chk[~(chk.ok & chk.stored_ok)].head()
        assert len(lodo) == len(chk) and (lodo.drops == lodo.n_donors).all()
