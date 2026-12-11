"""Curated design tests (oktopy.designs, [tests] designs = true and claims/design_tests.tsv). Off, or without the table,
nothing changes; on, each design is checked on small synthetic data with a known answer."""
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

ad = pytest.importorskip("anndata")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from oktopy import designs, rating, retest  # noqa: E402


def ctx(cid="c1", **kw):
    return SimpleNamespace(claim_id=cid, regions="R", cell_classes="", contrast=kw.pop("contrast", "c"),
                           direction="up", test_template="x", **kw)


def setup(tmp_path, monkeypatch, obs, X=None, var=None, xy=None, table=()):
    obs = obs.copy()
    obs.index = [f"cell{i}" for i in range(len(obs))]
    X = np.zeros((len(obs), 1), np.float32) if X is None else X
    var = pd.DataFrame(index=var if var is not None else ["G0"])
    import scipy.sparse as sps
    ad.AnnData(sps.csr_matrix(X.astype(np.float32)), obs=obs, var=var).write_h5ad(tmp_path / "ds.h5ad")
    if xy is not None:
        (tmp_path / "spatial").mkdir(exist_ok=True)
        pd.DataFrame(xy, index=obs.index).to_parquet(tmp_path / "spatial" / "ds.parquet")
    pd.DataFrame(list(table), columns=designs.COLUMNS).to_csv(tmp_path / "design_tests.tsv", sep="\t", index=False)
    monkeypatch.setattr(designs, "H", tmp_path)
    monkeypatch.setattr(designs, "RES", tmp_path)
    monkeypatch.setattr(designs, "DESIGN_FILE", tmp_path / "design_tests.tsv")
    monkeypatch.setattr(designs, "ON", True)
    monkeypatch.setattr(retest, "H", tmp_path)
    for f in (designs.table, designs.obs_table, designs.obs_table_all, designs.spatial, designs.path_pseudotime):
        f.cache_clear()
    monkeypatch.setattr(retest, "UNIT_COLUMNS", ["donor", "region", "disease", "cell_class"])
    import oktopy.contrasts as contrasts
    monkeypatch.setattr(contrasts, "unit_groups", lambda meta: pd.DataFrame(
        {"c": np.where(meta.disease.astype(str).eq("X"), "case", "ref")}, index=meta.index))
    return obs


def composition_obs(n_donors=12, share_case=0.4, share_ref=0.1):
    rows = []
    for i in range(n_donors):
        case = i < n_donors // 2
        k = int(100 * (share_case if case else share_ref))
        rows += [{"donor": f"d{i}", "region": "R", "disease": "X" if case else "control", "cell_class": "A",
                  "niche": "N1" if j < k else "N0", "grade": "hi" if j % 2 else "lo"} for j in range(100)]
    return pd.DataFrame(rows)


def test_off_or_no_table(tmp_path, monkeypatch):
    monkeypatch.setattr(designs, "ON", False)
    assert designs.design_test(ctx(), "ds") is None and designs.claims_for("ds") == set()
    monkeypatch.setattr(designs, "ON", True)
    monkeypatch.setattr(designs, "DESIGN_FILE", tmp_path / "none.tsv")
    designs.table.cache_clear()
    assert designs.table().empty and designs.design_test(ctx(), "ds") is None


def test_parse():
    p = designs.parse("column=CNiche; labels=C7, C9 ;expect=-1")
    assert p == {"column": "CNiche", "labels": "C7, C9", "expect": "-1"}
    assert designs.lst(p, "labels") == ["C7", "C9"]


def test_share_contrast_and_orientation(tmp_path, monkeypatch):
    obs = composition_obs()
    setup(tmp_path, monkeypatch, obs, table=[
        ("c1", "share", "ds", "column=niche; labels=N1; contrast=c", ""),
        ("c2", "share", "ds", "column=niche; labels=N1; contrast=c; expect=-1", ""),
        ("c3", "share", "other", "column=niche; labels=N1; contrast=c", "")])
    r = designs.design_test(ctx("c1"), "ds")[0]
    assert r["template_used"] == "design_share" and r["outcome"] == "reproduced" and r["z"] > 0
    assert r["n_case"] == 6 and r["n_ref"] == 6 and r["prop_case"] == pytest.approx(0.4)
    r2 = designs.design_test(ctx("c2"), "ds")[0]
    assert r2["outcome"] == "contradicted" and r2["z"] == pytest.approx(-r["z"])
    assert designs.design_test(ctx("c3"), "ds") is None  # listed for another dataset only
    assert designs.claims_for("ds") == {"c1", "c2"}


def test_donor_permutation_respects_donors():
    rng = np.random.default_rng(0)
    # d0-d4 have both grades, d5-d9 only "hi", d10-d14 only "lo"
    donors = [f"d{i}" for i in range(10)] + [f"d{i}" for i in range(5)] + [f"d{i}" for i in range(10, 15)]
    groups = ["hi"] * 10 + ["lo"] * 10
    v = np.r_[np.ones(10) * 2, np.zeros(10)] + rng.normal(0, 0.1, 20)
    r = designs.donor_permutation(v, donors, groups, "hi", "lo", 1, rng, "t")
    assert r["p"] < 0.01 and r["z"] > 0 and r["n_donors_both"] == 5
    # with only the 5 paired donors exchangeable, 2^5 relabellings bound p from below
    r5 = designs.donor_permutation(v[:15], donors[:15], groups[:15], "hi", "lo", 1, rng, "t")
    assert r5["p"] >= 1 / 32 - 1e-3
    v0 = rng.normal(0, 1, 20)
    r0 = designs.donor_permutation(v0, donors, groups, "hi", "lo", 1, rng, "t")
    assert r0["p"] > 0.01


def test_share_by_group(tmp_path, monkeypatch):
    obs = composition_obs(share_case=0.3, share_ref=0.3)
    # within each donor, the "hi" cells carry the label more often
    obs["niche"] = np.where(obs.grade.eq("hi") & (np.arange(len(obs)) % 4 == 1), "N1", "N0")
    setup(tmp_path, monkeypatch, obs, table=[
        ("c1", "share", "ds", "column=niche; labels=N1; group_column=grade; case=hi; ref=lo", "")])
    r = designs.design_test(ctx("c1"), "ds")[0]
    assert r["outcome"] == "reproduced" and r["n_case"] == 12 and r["n_ref"] == 12


def test_neighbours(tmp_path, monkeypatch):
    rng = np.random.default_rng(1)
    rows, xy = [], []
    for d in range(6):
        for s in range(2):
            for i in range(60):  # A cells, each with a B cell 1 unit away; C cells scattered
                x, y = rng.uniform(0, 1000, 2)
                rows += [{"donor": f"d{d}", "region": "R", "disease": "X", "cell_class": "Z", "sample": f"d{d}s{s}",
                          "lab": "A"}, {"donor": f"d{d}", "region": "R", "disease": "X", "cell_class": "Z",
                                        "sample": f"d{d}s{s}", "lab": "B"}]
                xy += [(x, y), (x + 1, y)]
            for i in range(300):
                rows.append({"donor": f"d{d}", "region": "R", "disease": "X", "cell_class": "Z",
                             "sample": f"d{d}s{s}", "lab": "C"})
                xy.append(tuple(rng.uniform(0, 1000, 2)))
    obs = pd.DataFrame(rows)
    setup(tmp_path, monkeypatch, obs, xy={"x": [p[0] for p in xy], "y": [p[1] for p in xy]}, table=[
        ("c1", "neighbours", "ds", "column=lab; from=A; to=B; k=1", ""),
        ("c2", "neighbours", "ds", "column=lab; from=A; to=C; k=1; expect=-1", ""),
        ("c3", "neighbours", "ds", "column=lab; from=A; to=B; vs=C; k=1", ""),
        ("c4", "neighbours", "ds", "column=lab; from=A; to=B; k=1", "")])
    r = designs.design_test(ctx("c1"), "ds")[0]
    assert r["outcome"] == "reproduced" and r["n_case"] == 6 and r["effect"] > 2 and r["d_native"] > 0
    assert designs.design_test(ctx("c2"), "ds")[0]["outcome"] == "reproduced"  # C depleted among nearest neighbours
    assert designs.design_test(ctx("c3"), "ds")[0]["outcome"] == "reproduced"
    designs.spatial.cache_clear()
    (tmp_path / "spatial" / "ds.parquet").unlink()
    r = designs.design_test(ctx("c4"), "ds")[0]
    assert r["outcome"] == "not_testable" and "coordinates" in r["note"]


def test_parts_weakest_and_untestable(tmp_path, monkeypatch):
    obs = composition_obs()
    obs["other"] = "N0"
    setup(tmp_path, monkeypatch, obs, table=[
        ("c1", "share", "ds", "column=niche; labels=N1; contrast=c", "strong part"),
        ("c1", "share", "ds", "column=niche; labels=N1; contrast=c; expect=-1", "opposite part"),
        ("c2", "share", "ds", "column=niche; labels=N1; contrast=c", ""),
        ("c2", "share", "ds", "column=missing; labels=N1; contrast=c", "")])
    r = designs.design_test(ctx("c1"), "ds")[0]
    assert r["outcome"] == "contradicted" and "2 parts" in r["note"]
    r = designs.design_test(ctx("c2"), "ds")[0]
    assert r["outcome"] == "not_testable" and "missing" in r["note"]


def test_native_interval_no_narrower_than_the_test():
    # 4 donors with similar values: d = 26, analytic se = 9, but the Wilcoxon test gives z = 1.53 (p = 0.125)
    r = designs.no_narrower({"z": 1.53, "d_native": 26.2, "se_native": 9.28})
    assert abs(r["se_native"] - 26.2 / 1.53) < 1e-9 and abs(r["d_native"] / r["se_native"]) < 1.96
    r = designs.no_narrower({"z": 5.0, "d_native": 1.0, "se_native": 0.3})  # already wider: unchanged
    assert r["se_native"] == 0.3
    assert "se_native" not in designs.no_narrower({"z": 2.0})


def test_pseudotime_trend_and_order(tmp_path, monkeypatch):
    rng = np.random.default_rng(2)
    rows, sp = [], []
    for d in range(8):
        for u in range(12):
            rank = d * 3 + u * 10 + 1
            n_b = 2 + u  # B rises along the rank within every donor
            for i in range(30):
                lab = "B" if i < n_b else "A"
                rows.append({"donor": f"d{d}", "region": "R", "disease": "X", "cell_class": "Z", "lab": lab})
                sp.append({"x": rng.uniform(), "y": rng.uniform(), "lumen_id": f"d{d}u{u}", "lumen_rank": rank})
    obs = pd.DataFrame(rows)
    setup(tmp_path, monkeypatch, obs, xy=pd.DataFrame(sp).to_dict("list"), table=[
        ("c1", "pseudotime_trend", "ds", "column=lab; labels=B", ""),
        ("c2", "pseudotime_order", "ds", "column=lab; first=A; then=B", ""),
        ("c3", "pseudotime_trend", "ds", "column=lab; labels=B; segment=late; expect=-1; min_units=4", "")])
    r = designs.design_test(ctx("c1"), "ds")[0]
    assert r["outcome"] == "reproduced" and r["effect"] > 0.9
    assert designs.design_test(ctx("c2"), "ds")[0]["outcome"] == "reproduced"
    assert designs.design_test(ctx("c3"), "ds")[0]["outcome"] == "contradicted"


def test_composition_distance(tmp_path, monkeypatch):
    rows = []
    for d in range(18):
        grade = ["near", "query", "far"][d % 3]
        frac = {"near": 0.6, "query": 0.5, "far": 0.1}[grade]
        rows += [{"donor": f"d{d}", "region": "R", "disease": "X", "cell_class": "Z", "grade": grade,
                  "niche": "N1" if j < int(200 * frac) else ("N2" if j % 2 else "N3")} for j in range(200)]
    setup(tmp_path, monkeypatch, pd.DataFrame(rows), table=[
        ("c1", "composition_distance", "ds", "column=niche; group_column=grade; query=query; near=near; far=far", "")])
    r = designs.design_test(ctx("c1"), "ds")[0]
    assert r["z"] > 0 and r["n_case"] == 6


def test_path_designs(tmp_path, monkeypatch):
    pytest.importorskip("scanpy")
    rng = np.random.default_rng(3)
    n_g = 40
    rows, X, P = [], [], []
    for d in range(6):
        for st, t in (("S0", 0.0), ("S1", 0.5), ("S2", 1.0)):
            for i in range(60):
                pos = np.clip(t + rng.normal(0, 0.08), 0, 1)
                lam = np.r_[5 + 20 * pos * np.ones(n_g // 2), 25 - 20 * pos * np.ones(n_g // 2)]
                X.append(rng.poisson(lam))
                P.append(pos)
                rows.append({"donor": f"d{d}", "region": "R", "disease": "X", "cell_class": "Z", "st": st})
    genes = [f"G{i}" for i in range(n_g)] + ["UP1", "DN1"]
    P = np.asarray(P)
    X = np.c_[np.asarray(X), rng.poisson(1 + 10 * P), rng.poisson(11 - 10 * P)]
    setup(tmp_path, monkeypatch, pd.DataFrame(rows), X=X.astype(float), var=genes, table=[
        ("c1", "path_order", "ds", "column=st; path=S0>S1>S2", ""),
        ("c2", "path_order", "ds", "column=st; path=S0>S2>S1", ""),
        ("c3", "path_trend", "ds", "column=st; path=S0>S1>S2; genes_up=UP1; genes_down=DN1", ""),
        ("c4", "path_gene_order", "ds", "column=st; path=S0>S1>S2; sets=DN1|UP1; timing=peak", "")])
    assert designs.design_test(ctx("c1"), "ds")[0]["outcome"] == "reproduced"
    assert designs.design_test(ctx("c2"), "ds")[0]["outcome"] in ("contradicted", "not_reproduced")
    r = designs.design_test(ctx("c3"), "ds")[0]
    assert r["outcome"] == "reproduced" and r["effect"] > 0.5
    assert designs.design_test(ctx("c4"), "ds")[0]["outcome"] == "reproduced"


def test_designs_use_their_own_random_stream(tmp_path, monkeypatch):
    obs = composition_obs()
    setup(tmp_path, monkeypatch, obs, table=[
        ("c1", "share", "ds", "column=niche; labels=N1; group_column=grade; case=hi; ref=lo", "")])
    state = retest.RNG.bit_generator.state
    a = designs.design_test(ctx("c1"), "ds")[0]
    b = designs.design_test(ctx("c1"), "ds")[0]
    assert retest.RNG.bit_generator.state == state and a["p"] == b["p"]


def test_rating_orients_designs_for_claims_without_direction():
    c = pd.Series({"claim_id": "c1", "paper": "p", "source_dataset": "ds", "direction": "NA", "null_claim": False,
                   "regions": "R", "cell_state": "", "organisms": "human", "unit_of_analysis": "donor"})
    t = pd.DataFrame([{"claim_id": "c1", "dataset": f"ds{i}", "role": "replication", "region_match": "same",
                       "variant": "", "template_used": "design_path_trend", "outcome": "contradicted", "z": -4.0,
                       "p": 1e-4, "effect": -0.5, "n_case": 20, "n_ref": 0, "n_tests": 1, "regions_tested": "R"}
                      for i in range(3)])
    out, _ = rating.rate_claim(c, t, {f"ds{i}": f"ds{i}" for i in range(3)}, pd.Series(dtype=object))
    assert out["verdict"] == "Contradicted"  # z oriented to the claim: negative is against it, not "an effect"
    t2 = t.assign(template_used="de_genes")
    out2, _ = rating.rate_claim(c, t2, {f"ds{i}": f"ds{i}" for i in range(3)}, pd.Series(dtype=object))
    assert out2["verdict"] == "Supported"  # other templates keep the rule for claims without a direction


def test_majority_within_one_group(tmp_path, monkeypatch):
    rows = []
    for d in range(10):
        ctrl = d < 6
        for j in range(100):
            st = "A" if j < (70 if ctrl else 20) else ("B" if j % 2 else "C")
            rows.append({"donor": f"d{d}", "region": "R", "disease": "control" if ctrl else "X", "cell_class": "M",
                         "st": st})
    setup(tmp_path, monkeypatch, pd.DataFrame(rows), table=[
        ("c1", "majority", "ds", "column=st; state=A; among=A,B,C; contrast=c; side=ref", ""),
        ("c2", "majority", "ds", "column=st; state=A; among=A,B,C; contrast=c; side=case", "")])
    r = designs.design_test(ctx("c1"), "ds")[0]
    assert r["outcome"] == "reproduced" and r["n_case"] == 6 and r["prop_ref"] == pytest.approx(0.7)
    # in cases A is the minority, but 4 donors cannot reach p < 0.05 with a signed-rank test
    assert designs.design_test(ctx("c2"), "ds")[0]["outcome"] == "not_reproduced"
