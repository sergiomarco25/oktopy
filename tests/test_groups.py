"""Group comparisons of a claim's tests (oktopy.groups) and the other species' tests (retest `tests species`)."""
import shutil
import sqlite3
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from oktopy import groups

RAW = {"composition_clr"}


def _t(claim, ds, z, effect, n=20, template="de_genes", outcome="reproduced", role="replication", reg="lung"):
    return dict(claim_id=claim, dataset=ds, role=role, variant=np.nan, template_used=template, outcome=outcome,
                effect=effect, z=z, p=0.01, n_case=n // 2, n_ref=n // 2, regions_tested=reg)


ATTRS = {"h1": {"species": "human"}, "h2": {"species": "human"}, "h3": {"species": "human"},
         "m1": {"species": "mouse"}, "m2": {"species": "mouse"}}
BY = {"species": "species", "tissue": "region"}


def _compute(rows, direction=None, nulls=()):
    t = pd.DataFrame(rows)
    claims = set(t.claim_id)
    return groups.compute(t, direction or {c: "up" for c in claims}, set(nulls), ATTRS, BY, RAW,
                          own_species={c: "human" for c in claims})


def test_holds_in_one_species_only_and_the_difference():
    rows = [_t("A", d, 4.0, 1.0) for d in ("h1", "h2", "h3")] + [_t("A", d, 0.2, 0.05, outcome="direction_only")
                                                               for d in ("m1", "m2")]
    g, d = _compute(rows)
    sp = g[g.grouping.eq("species")].set_index("grp")
    assert sp.loc["human", "call"] == "holds" and sp.loc["mouse", "call"] == "not shown"
    assert sp.loc["human", "own"] == 1 and sp.loc["mouse", "own"] == 0
    assert sp.loc["human", "k"] == 3 and sp.loc["human", "datasets"] == "h1;h2;h3"
    row = d[d.grouping.eq("species")].iloc[0]
    assert row.pattern == "holds in human only" and row.n_groups == 2 and row.few == 0
    assert row.p_between < 0.05  # effect 1.0 (se 0.25) against 0.05 (se 0.25)
    tissue = d[d.grouping.eq("tissue")].iloc[0]
    assert tissue.pattern == "one group tested" and np.isnan(tissue.p_between)


def test_opposite_between_groups_and_few():
    rows = [_t("B", "h1", 3.0, 0.8), _t("B", "h2", 3.0, 0.8), _t("B", "m1", -3.5, -0.9, outcome="contradicted")]
    g, d = _compute(rows)
    row = d[d.grouping.eq("species")].iloc[0]
    assert row.pattern == "opposite between groups" and row.few == 1  # mouse has one dataset


def test_raw_sign_templates_are_oriented_by_the_claimed_direction():
    # a "down" claim tested by composition: raw z -3 means as claimed
    rows = [_t("C", d, -3.0, -0.5, template="composition_clr") for d in ("h1", "h2")]
    g, _ = _compute(rows, direction={"C": "down"})
    hum = g[(g.grouping == "species") & (g.grp == "human")].iloc[0]
    assert hum.call == "holds" and hum.z > 0 and hum.est > 0


def test_null_claim_calls():
    rows = [_t("N", "h1", 0.3, 0.02), _t("N", "h2", -0.2, -0.01), _t("N", "m1", 4.0, 0.9), _t("N", "m2", 3.5, 0.8)]
    g, d = _compute(rows, nulls={"N"})
    sp = g[g.grouping.eq("species")].set_index("grp")
    assert sp.loc["human", "call"] == "holds" and sp.loc["mouse", "call"] == "effect found"
    assert d[d.grouping.eq("species")].iloc[0].pattern == "holds in human only"


def test_untestable_rows_and_revised_variants_are_left_out():
    rows = [_t("D", "h1", 3.0, 0.5), _t("D", "h2", np.nan, np.nan, outcome="not_testable"),
            {**_t("D", "h3", -5.0, -2.0), "variant": "revised"}]
    g, _ = _compute(rows)
    hum = g[(g.grouping == "species") & (g.grp == "human")].iloc[0]
    assert hum.k == 1 and hum.datasets == "h1"


def test_labels_and_attributes():
    rules = [("Xenium|CosMx", "imaging panel"), ("snRNA", "snRNA"), ("sc|sci", "scRNA")]
    assert groups.label("CosMx (974 genes)", rules) == "imaging panel"
    assert groups.label("scRNA (Flex, FFPE)", rules) == "scRNA"
    assert groups.label("", rules) == "not reported"
    inv = pd.DataFrame({"cohort": ["a", "b"], "species": ["human", "mouse"], "modality": ["snRNA", "Xenium"]})
    a = groups.attributes(inv, {"species": "species", "assay": "modality", "tissue": "region"}, {"assay": rules})
    assert a == {"a": {"species": "human", "assay": "snRNA"}, "b": {"species": "mouse", "assay": "imaging panel"}}
    assert groups.settings({}) is None and groups.settings({"groups": {"by": {}}}) is None
    by, labels = groups.settings({"groups": {"by": {"species": "species"}, "labels": {"x": {"a": "b"}}}})
    assert by == {"species": "species"} and labels == {"x": [("a", "b")]}


def test_from_store_reads_the_other_species_table(tmp_path):
    (tmp_path / "inventory").mkdir()
    pd.DataFrame({"cohort": list(ATTRS), "species": [v["species"] for v in ATTRS.values()]}).to_csv(
        tmp_path / "inventory" / "datasets.tsv", sep="\t", index=False)
    con = sqlite3.connect(tmp_path / "s.sqlite")
    pd.DataFrame([_t("A", "h1", 4.0, 1.0), _t("A", "h2", 4.0, 1.0)]).to_sql("claim_dataset", con, index=False)
    pd.DataFrame([{**_t("A", "m1", 0.1, 0.01), "role": "other_species"}]).to_sql("claim_dataset_species", con,
                                                                                 index=False)
    pd.DataFrame({"claim_id": ["A"], "direction": ["up"], "null_claim": [0], "organisms": ["human"]}).to_sql(
        "claim", con, index=False)
    g, d = groups.from_store(con, tmp_path, {"groups": {"by": {"species": "species"}}}, RAW)
    assert set(g.grp) == {"human", "mouse"} and d.iloc[0].pattern == "holds in human only"
    assert groups.from_store(con, tmp_path, {}, RAW) is None


def test_counterpart_contrast(monkeypatch):
    from oktopy import retest
    monkeypatch.setattr(retest, "CROSS_SPECIES", {"contrasts": {"IPF_vs_control": "bleo_vs_control"}})
    assert retest.counterpart("within") == "within"
    assert retest.counterpart("IPF_vs_control") == "bleo_vs_control"
    assert retest.counterpart("aged_vs_young") is None


def test_atlas_script_parses_with_node(tmp_path):
    """The page script must parse: 0.5.0 shipped a SyntaxError and an empty page. Runs where node is installed
    (the CI runners); skipped elsewhere."""
    node = shutil.which("node")
    if not node:
        pytest.skip("node not installed")
    import oktopy
    t = (Path(oktopy.__file__).parent / "atlas_template.html").read_text()
    js = t[t.index("<script>") + 8:t.rindex("</script>")]
    f = tmp_path / "atlas.js"
    f.write_text(js)
    r = subprocess.run([node, "--check", str(f)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]


def test_difference_needs_two_datasets_per_group_and_an_effect_size():
    one = [_t("E", "h1", 4.0, 1.0), _t("E", "h2", 4.0, 1.0), _t("E", "m1", 0.2, 0.05, outcome="direction_only")]
    _, d = _compute(one)
    assert np.isnan(d[d.grouping.eq("species")].iloc[0].p_between)  # mouse has one dataset
    ex = [_t("F", d, 40.0, 0.5, template="state_existence") for d in ("h1", "h2")] + \
         [_t("F", d, 5.0, 0.01, template="state_existence") for d in ("m1", "m2")]
    _, d = _compute(ex)
    row = d[d.grouping.eq("species")].iloc[0]
    assert row.pattern == "holds in all" and np.isnan(row.p_between) and row.larger_in == ""


def test_larger_in_and_against_in_all():
    rows = [_t("G", d, 4.0, 1.0) for d in ("h1", "h2")] + [_t("G", d, 3.0, 0.2) for d in ("m1", "m2")]
    _, d = _compute(rows)
    row = d[d.grouping.eq("species")].iloc[0]
    assert row.pattern == "holds in all" and row.p_between < 0.05 and row.larger_in == "human"
    rows = [_t("H", d, -3.0, -0.5, outcome="contradicted") for d in ("h1", "m1")]
    _, d = _compute(rows)
    assert d[d.grouping.eq("species")].iloc[0].pattern == "against the claim in all"
