"""Donor metadata (oktopy.donors): how each column is summarised, per diagnosis group, from the donor table and the
donor_extras of the cell obs; only aggregates come out. Needs pandas; the h5ad round trip also needs anndata."""
import json

import numpy as np
import pandas as pd
import pytest

from oktopy import donors as D


def test_kind_is_decided_from_the_values():
    assert D.kind_of(pd.Series([0, 1, 2, 3, 4, 5, 6, 6])) == "levels"            # a stage
    assert D.kind_of(pd.Series(range(60, 72))) == "numeric"                       # 12 ages of 12 donors
    assert D.kind_of(pd.Series([1, 2, 3, 4, 5, 6, 7, 8, 9] * 3)) == "levels"      # 9 values, 3 donors each
    assert D.kind_of(pd.Series(["F", "M", "F"])) == "categories"
    assert D.kind_of(pd.Series([f"p{i}" for i in range(20)])) == "many"           # an id: never listed
    assert D.kind_of(pd.Series(["unknown", None, ""])) == "none"


def test_summaries_count_donors_and_missing_values():
    s = D.summarise(pd.Series([3, 3, 5, None, "unknown"]))
    assert (s["kind"], s["n"], s["n_missing"]) == ("levels", 3, 2)
    assert json.loads(s["counts"]) == {"3": 2, "5": 1} and s["summary"] == "3: 2; 5: 1"
    s = D.summarise(pd.Series(np.arange(50, 80)))
    assert s["kind"] == "numeric" and s["summary"] == "median 64.5 (50-79)"
    assert D.summarise(pd.Series(["a", "b", "a"]))["summary"] == "a: 2; b: 1"


def test_each_group_uses_the_datasets_kind():
    donors = pd.DataFrame({"donor": [f"d{i}" for i in range(12)], "disease": ["case"] * 9 + ["control"] * 3,
                           "age": list(range(70, 82)), "stage": [0, 1, 2, 3, 4, 5, 6, 6, 6, 0, 0, 1],
                           "empty": [None] * 12})
    rows = pd.DataFrame(D.summarise_dataset("x", donors, ["age", "stage", "empty", "absent"]))
    assert set(rows.column) == {"age", "stage"}                                   # unreported columns are left out
    assert set(rows.grp) == {"all", "case", "control"}
    age = rows[rows.column.eq("age")].set_index("grp")
    assert (age.kind == "numeric").all()                                          # 3 controls: still median, range
    assert age.loc["control", "summary"] == "median 80 (79-81)"
    st = rows[rows.column.eq("stage")].set_index("grp")
    assert st.loc["control", "summary"] == "0: 2; 1: 1"


def test_extras_join_the_donor_table_once_per_donor():
    table = pd.DataFrame({"donor": ["a", "a", "b"], "region": ["r1", "r2", "r1"], "disease": ["case", "case", "control"],
                          "sex": ["F", "F", "M"]})
    extras = pd.DataFrame({"donor": ["a", "a", "b", "b"], "genotype": [None, "x/y", "x/x", "x/x"]})
    d = D.per_donor(table, extras)
    assert len(d) == 2 and d.set_index("donor").genotype.to_dict() == {"a": "x/y", "b": "x/x"}


def test_columns_come_from_the_harmonise_spec():
    base, extras = D.columns({"obs": ["dataset", "donor", "sample", "region", "disease", "disease_raw", "sex", "age",
                                      "stage", "author_cell_type", "cell_class"], "donor_extras": ["genotype", "sex"]})
    assert base == ["sex", "age", "stage"] and extras == ["genotype"]


def test_load_reads_the_extras_from_the_h5ad(tmp_path):
    ad = pytest.importorskip("anndata")
    h, root = tmp_path / "harmonised", tmp_path / "proj"
    h.mkdir(); (root / "config").mkdir(parents=True)
    (root / "config" / "harmonise.toml").write_text(
        'obs = ["dataset", "donor", "sample", "region", "disease", "disease_raw", "sex", "age", "stage", '
        '"author_cell_type", "cell_class"]\ndonor_extras = ["genotype", "pair"]\n')
    pd.DataFrame({"dataset": "ds", "donor": ["a", "b", "c"], "region": "r", "disease": ["case", "case", "control"],
                  "sex": ["F", "M", "F"], "age": [70, 80, 75], "stage": [5, 6, 0], "Microglia": [10, 20, 30]}
                 ).to_csv(h / "ds_donors.tsv", sep="\t", index=False)
    obs = pd.DataFrame({"donor": ["a", "a", "b", "c"], "genotype": ["x/y", "x/y", "x/x", "x/x"]},
                       index=[f"c{i}" for i in range(4)]).astype("category")
    ad.AnnData(X=np.zeros((4, 1), dtype=np.float32), obs=obs).write_h5ad(h / "ds.h5ad")
    t = D.load(h, root)
    assert set(t.column) == {"sex", "age", "stage", "genotype"}                  # "pair" is absent from this dataset
    g = t[t.column.eq("genotype")].set_index("grp")
    assert g.loc["all", "summary"] == "x/x: 2; x/y: 1" and g.loc["control", "summary"] == "x/x: 1"
    assert "donor" not in t.columns                                               # aggregates only
