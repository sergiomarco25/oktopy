"""Perturbations of the data (phase 7c): does a claim test's outcome hang on one donor, and how does it behave with
fewer donors? Report only: results/perturbation/, nothing enters the rating.

  oktopy perturb DATASET... [--lodo-max-donors 150] [--fractions 0.25,0.5,0.75] [--reps 20] [--seed 1]
      leave-one-donor-out (datasets with at most --lodo-max-donors donors) and donor downsampling (every dataset)
  oktopy perturb summary
      one row per dataset (results/perturbation/summary.tsv) and per dataset x fraction (downsample_summary.tsv)

How: the dataset's internal and cross re-tests are run once (results unchanged, nothing written to results/tests)
while recording, for every test row, the per-donor statistics it pools: the donor score of each region x class
(retest.donor_score_test) and the CLR composition of each class (retest.composition_test). Each perturbation keeps a
subset of donors, recomputes those statistics on the kept units only (Mann-Whitney, or Spearman along the stage), pools
them as the re-test does (Stouffer weighted by units) and classifies the outcome with the same rule, including the
equivalence-style rule of no-difference claims. Gene z-scores and CLR shares are computed once on all units, so a
perturbation changes which donors are compared, not how each is scored.

Rows perturbed: donor-score and CLR-composition rows from the plain re-test path. Not perturbed (reported as such):
single-gene rows and anything else read from the DE cache (a donor drop needs a DE refit), state existence, author
labels, sex-split and genetic tests. A replay with every donor kept must reproduce each perturbed row's z and outcome;
rows that do not are reported in check.tsv and left out.

Outputs per dataset (results/perturbation/<dataset>/):
  lodo.tsv        per test row: outcome on all donors, drops tried, drops that change the outcome, the z range, the
                  most influential donor; `fragile` = reproduced on all donors but lost by dropping a single donor
  downsample.tsv  per test row x fraction of donors kept: share of draws reproducing and keeping the outcome
  check.tsv       replay with all donors against the re-test, per perturbed row
"""
import argparse
import sys
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy import stats

from oktopy import config as cfg

OUT = cfg.RESULTS / "perturbation"
TESTS = cfg.RESULTS / "tests"
KEY = ["claim_id", "dataset", "contrast", "variant", "template_used"]
SCORE_TESTS = ("donor signature score (Mann-Whitney)",)  # plus the stage label, set in _labels()
PERTURBED_TEMPLATES = {"composition_clr", "geneset_shift", "state_genes_shift", "de_genes", "trajectory_genes",
                       "communication_genes"}

REC = []      # one record per summarise() call of the recording run
PENDING = []  # statistics recorded since the last summarise()


def _labels(rt):
    return {"donor signature score (Mann-Whitney)", f"donor score ~ {rt.STAGE_LABEL} (Spearman)"}


# ------------------------------------------------------------------------------------------------ recording run

def record(ds):
    """Run the internal and cross re-tests of `ds` with recording wrappers; return the rows (with `rec_id`, the index of
    each row's record in REC). Slow parts that no perturbed row needs are stubbed (state existence, genetic tests,
    the random-gene set test's permutations)."""
    from oktopy import retest as rt
    import tempfile
    REC.clear()
    PENDING.clear()
    orig_score, orig_comp, orig_sum, orig_claim = rt.donor_score_test, rt.composition_test, rt.summarise, rt.test_claim

    def score(dataset, region, cls, contrast, genes_dir, ut=None):
        res = orig_score(dataset, region, cls, contrast, genes_dir, ut=ut)
        if res is not None:
            PENDING.append({"kind": "score", "region": region, "cls": cls, "contrast": contrast,
                            "genes": dict(genes_dir), "plain": ut is None, "z": res["z"], "p": res["p"]})
        return res

    def comp(dataset, regions, classes, contrast, expected, units=None, meta=None):
        df = orig_comp(dataset, regions, classes, contrast, expected, units=units, meta=meta)
        PENDING.append({"kind": "comp", "regions": list(regions), "classes": list(classes), "contrast": contrast,
                        "plain": units is None and meta is None, "n_rows": len(df)})
        return df

    def summ(df, expected, label, extra=None):
        out = orig_sum(df, expected, label, extra)
        REC.append({"entries": list(PENDING), "expected": expected, "label": label,
                    "tests": list(df["test"]) if df is not None and "test" in df else [],
                    "n_df": 0 if df is None else len(df)})
        PENDING.clear()
        out["rec_id"] = len(REC) - 1
        return out

    def claim(ctx, dataset, sigs, claim=None):
        PENDING.clear()
        return orig_claim(ctx, dataset, sigs, claim)

    def cheap_set_test(t, genes_dir):  # only whether any gene is in the table matters for donor-score rows
        g = [x for x in genes_dir if x in t.index]
        if not g:
            return None
        return {"n_genes": len(g), "z": np.nan, "p": np.nan, "concordance": np.nan, "frac_sig_concordant": np.nan,
                "effect": np.nan, "test": "single gene (FDR)" if len(g) == 1 else "not replayed"}

    saved = {k: getattr(rt, k) for k in ("donor_score_test", "composition_test", "summarise", "test_claim",
                                         "state_existence_test", "genetic_test", "gene_set_test")}
    rt.donor_score_test, rt.composition_test, rt.summarise, rt.test_claim = score, comp, summ, claim
    rt.state_existence_test, rt.genetic_test, rt.gene_set_test = (lambda *a, **k: None), (lambda *a, **k: []), \
        cheap_set_test
    try:
        with tempfile.TemporaryDirectory() as tmp:
            parts = [rt.run(mode, ds, out_dir=tmp).assign(mode=mode) for mode in ("internal", "cross")]
    finally:
        for k, v in saved.items():
            setattr(rt, k, v)
    return pd.concat(parts, ignore_index=True)


def perturbable(rec, labels):
    """A record is replayed only if every pooled statistic is a plain donor-score or composition call."""
    e = rec["entries"]
    if rec["label"] not in PERTURBED_TEMPLATES or not e or not all(x["plain"] for x in e):
        return False
    kinds = {x["kind"] for x in e}
    if kinds == {"score"}:
        return len(e) == rec["n_df"] and all(t in labels for t in rec["tests"])
    if kinds == {"comp"}:
        return sum(x["n_rows"] for x in e) == rec["n_df"]
    return False


# ------------------------------------------------------------------------------------------------ replay

class Data:
    """Per-dataset inputs of the replay: unit tables, donor of each unit, donor scores and CLR shares."""

    def __init__(self, ds):
        from oktopy import retest as rt
        self.rt, self.ds = rt, ds
        self.ut = rt.unit_table(ds)
        self._meta = None
        units = self.ut.index if self.ut is not None else pd.Index([])
        self.donor_of = (self.ut["donor"] if self.ut is not None and "donor" in self.ut
                         else pd.Series(units.str.split("|").str[0], index=units)).astype(str)

    @property
    def meta(self):
        if self._meta is None:
            self._meta = self.rt.unit_meta(self.ds)
            o = self.rt.cell_obs(self.ds)
            o = o.assign(unit=o.donor.astype(str) + "|" + o.region.astype(str))
            counts = pd.crosstab(o.unit, o.cell_class.astype(str))
            self.prop = (counts + 0.5).div((counts + 0.5).sum(1), axis=0)
            self.clr = np.log(self.prop).sub(np.log(self.prop).mean(1), axis=0)
            meta_donor = self._meta.donor.astype(str) if "donor" in self._meta else \
                pd.Series(self._meta.index.str.split("|").str[0], index=self._meta.index)
            self.donor_of = pd.concat([self.donor_of, meta_donor[~meta_donor.index.isin(self.donor_of.index)]])
        return self._meta

    @lru_cache(maxsize=None)
    def score(self, region, cls, genes):
        """retest.donor_score_test's per-unit score (None if too few genes map)."""
        rt = self.rt
        zt = rt.unit_logcpm_z(self.ds, region, cls)
        if zt is None:
            return None
        hit, up = {}, rt.gene_index(zt.index)
        for g, sgn in genes:
            m = rt.map_gene(g, up)
            if m is not None:
                hit[m] = sgn if sgn != 0 else 1
        if len(hit) < rt.MIN_SCORE_GENES:
            return None
        return zt.loc[list(hit)].mul(pd.Series(hit), axis=0).mean(0)

    def score_stat(self, e, keep):
        """(z, p, n) of one donor-score statistic on the kept units, as retest.donor_score_test computes it."""
        rt = self.rt
        from oktopy.contrasts import stage_value
        s = self.score(e["region"], e["cls"], tuple(sorted(e["genes"].items())))
        if s is None:
            return None
        s = s[s.index.isin(keep)]
        if e["contrast"] == rt.STAGE_CONTRAST:
            b = stage_value(self.ut.loc[s.index]).dropna()
            if len(b) < 6 or b.nunique() < 3:
                return None
            rho, p = stats.spearmanr(s.loc[b.index], b)
            return np.sign(rho) * stats.norm.isf(max(p, 1e-300) / 2), p, len(b)
        if e["contrast"] not in self.ut:
            return None
        g = self.ut.loc[s.index, e["contrast"]].fillna("")
        a, r = s[g.eq("case").values], s[g.eq("ref").values]
        if len(a) < 3 or len(r) < 3:
            return None
        p = stats.mannwhitneyu(a, r, alternative="two-sided").pvalue
        return np.sign(a.mean() - r.mean()) * stats.norm.isf(max(p, 1e-300) / 2), p, len(a) + len(r)

    def comp_stats(self, e, keep):
        """[(z, p, n)] of one composition call on the kept units, as retest.composition_test computes them."""
        rt = self.rt
        from oktopy.contrasts import stage_value
        meta, clr, out = self.meta[self.meta.index.isin(keep)], self.clr, []
        for reg in e["regions"]:
            for cls in e["classes"]:
                if cls not in clr:
                    continue
                u = meta.index[meta.region.astype(str).eq(reg)]
                if e["contrast"] == rt.STAGE_CONTRAST:
                    b = stage_value(meta.loc[u]).dropna()
                    if len(b) < 6 or b.nunique() < 3:
                        continue
                    rho, p = stats.spearmanr(clr.loc[b.index, cls], b)
                    out.append((np.sign(rho) * stats.norm.isf(p / 2), p, len(b)))
                    continue
                g = meta.loc[u, e["contrast"]] if e["contrast"] in meta else pd.Series("", index=u)
                a, r = clr.loc[g.index[g.eq("case")], cls], clr.loc[g.index[g.eq("ref")], cls]
                if len(a) < 3 or len(r) < 3:
                    continue
                p = stats.mannwhitneyu(a, r, alternative="two-sided").pvalue
                out.append((np.sign(a.mean() - r.mean()) * stats.norm.isf(p / 2), p, len(a) + len(r)))
        return out

    def replay(self, rec, keep, null_claim):
        """z, p and outcome of one test row on the kept units."""
        rt = self.rt
        zs = []
        for e in rec["entries"]:
            if e["kind"] == "score":
                r = self.score_stat(e, keep)
                zs += [r] if r is not None else []
            else:
                zs += self.comp_stats(e, keep)
        if not zs:
            return np.nan, np.nan, "not_testable"
        z, p = (zs[0][0], zs[0][1]) if len(zs) == 1 else rt.stouffer([x[0] for x in zs], [x[2] for x in zs])
        out = rt.classify_outcome(z, p, rec["expected"])
        if null_claim and out != "not_testable" and np.isfinite(p):
            out = "reproduced" if p >= 0.05 else "contradicted"
        return float(z), float(p), out


# ------------------------------------------------------------------------------------------------ per dataset

def run_dataset(ds, lodo_max_donors=150, fractions=(0.25, 0.5, 0.75), reps=20, seed=1):
    from oktopy import retest as rt
    rows = record(ds)
    labels = _labels(rt)
    d = OUT / ds
    d.mkdir(parents=True, exist_ok=True)
    if rows.empty or "rec_id" not in rows:
        print(ds, "no test rows to perturb")
        for f in ("lodo.tsv", "downsample.tsv", "check.tsv"):
            pd.DataFrame().to_csv(d / f, sep="\t", index=False)
        return 0
    data = Data(ds)
    if data.ut is None:
        print(ds, "no DE-cache unit table: nothing to perturb")
        return 0
    ctx = pd.read_csv(cfg.REPO / "claims" / "contexts.tsv", sep="\t", dtype=str).fillna("")
    null = set(ctx.claim_id[ctx.get("null_claim", pd.Series("", index=ctx.index)).str.lower().eq("true")])
    for c in KEY:
        if c not in rows:
            rows[c] = ""
    if "z" not in rows:
        rows["z"] = np.nan
    rows[KEY] = rows[KEY].fillna("").astype(str)
    rows["k_order"] = rows.groupby(["mode"] + KEY).cumcount()
    rows["perturbed"] = [pd.notna(i) and perturbable(REC[int(i)], labels) for i in rows["rec_id"]]
    todo = rows[rows.perturbed & rows.outcome.ne("not_testable")].copy()
    if any(REC[int(i)]["entries"][0]["kind"] == "comp" for i in todo["rec_id"]):
        _ = data.meta  # CLR shares, once
    all_units = set(data.donor_of.index)
    ident = ["mode"] + KEY + ["k_order"]
    # the recording run must give the stored re-tests (results/tests) for every perturbed row
    stored = []
    for mode in ("internal", "cross"):
        f = TESTS / mode / f"{ds}.tsv"
        if f.is_file() and f.stat().st_size > 1:
            t = pd.read_csv(f, sep="\t", dtype={"variant": str})
            if len(t):
                for c in KEY:
                    if c not in t:
                        t[c] = ""
                for c in ("z", "outcome"):  # a dataset without DE fits has only not_testable rows, without z
                    if c not in t:
                        t[c] = np.nan
                t[KEY] = t[KEY].fillna("").astype(str)
                t["k_order"] = t.groupby(KEY).cumcount()
                stored.append(t.assign(mode=mode)[ident + ["z", "outcome"]])
    stored = pd.concat(stored, ignore_index=True) if stored else pd.DataFrame(columns=ident + ["z", "outcome"])
    todo = todo.merge(stored.rename(columns={"z": "z_stored", "outcome": "outcome_stored"}), on=ident, how="left")
    # check: the replay with every donor kept must give the re-test's z and outcome
    chk = []
    for r in todo.itertuples():
        z, p, o = data.replay(REC[int(r.rec_id)], all_units, r.claim_id in null)
        stored_ok = pd.notna(r.z_stored) and np.isclose(float(r.z_stored), float(r.z), rtol=1e-9, atol=1e-9) \
            and r.outcome_stored == r.outcome
        chk.append({**{k: getattr(r, k) for k in ident}, "z_test": r.z, "z_stored": r.z_stored, "z_replay": z,
                    "outcome_test": r.outcome, "outcome_replay": o, "stored_ok": bool(stored_ok),
                    "ok": bool(np.isclose(z, float(r.z), rtol=1e-9, atol=1e-9) and o == r.outcome)})
    chk = pd.DataFrame(chk)
    chk.to_csv(d / "check.tsv", sep="\t", index=False)
    good = todo[chk.ok.values] if len(chk) else todo
    print(ds, f"{len(rows)} test rows, {len(todo)} perturbable, replay check passed for {len(good)}", flush=True)
    donors = sorted(data.donor_of.unique())
    units_of = data.donor_of.groupby(data.donor_of).groups
    recs = [(r, REC[int(r.rec_id)], r.claim_id in null) for r in good.itertuples()]
    # leave one donor out
    lodo = []
    if len(donors) <= lodo_max_donors:
        res = {i: [] for i in range(len(recs))}
        for dn in donors:
            keep = all_units - set(units_of[dn])
            for i, (r, rec, nl) in enumerate(recs):
                res[i].append((dn,) + data.replay(rec, keep, nl))
        for i, (r, rec, nl) in enumerate(recs):
            t = pd.DataFrame(res[i], columns=["donor", "z", "p", "outcome"])
            dz = (t.z - float(r.z)).abs()
            changed = t.outcome.ne(r.outcome)
            lodo.append({**{k: getattr(r, k) for k in ident}, "outcome_all": r.outcome, "z_all": float(r.z),
                         "n_donors": len(donors), "drops": len(t), "drops_changed": int(changed.sum()),
                         "drops_not_testable": int(t.outcome.eq("not_testable").sum()),
                         "z_min": float(t.z.min()), "z_max": float(t.z.max()),
                         "influential_donor": t.donor[dz.idxmax()] if dz.notna().any() else "",
                         "fragile": bool(r.outcome == "reproduced" and changed.any())})
    pd.DataFrame(lodo).to_csv(d / "lodo.tsv", sep="\t", index=False)
    # donor downsampling
    rng = np.random.default_rng(seed)
    down = []
    for frac in fractions:
        k = max(2, int(round(frac * len(donors))))
        draws = [set().union(*(set(units_of[x]) for x in rng.choice(donors, k, replace=False))) for _ in range(reps)]
        for r, rec, nl in recs:
            t = [data.replay(rec, keep, nl) for keep in draws]
            o = pd.Series([x[2] for x in t])
            down.append({**{kk: getattr(r, kk) for kk in ident}, "outcome_all": r.outcome, "fraction": frac,
                         "donors_kept": k, "draws": reps, "share_reproduced": float(o.eq("reproduced").mean()),
                         "share_same_outcome": float(o.eq(r.outcome).mean()),
                         "share_not_testable": float(o.eq("not_testable").mean()),
                         "median_z": _median([x[0] for x in t])})
    pd.DataFrame(down).to_csv(d / "downsample.tsv", sep="\t", index=False)
    print(ds, f"lodo rows {len(lodo)} ({len(donors)} donors"
              f"{', above --lodo-max-donors' if len(donors) > lodo_max_donors else ''}),",
          f"downsample rows {len(down)}", flush=True)
    return 0


def _median(x):
    x = np.asarray(x, float)
    return float(np.median(x[np.isfinite(x)])) if np.isfinite(x).any() else np.nan


def _read(f):
    return pd.read_csv(f, sep="\t") if f.is_file() and f.stat().st_size > 1 else pd.DataFrame()


def summary():
    rows, curves = [], []
    for d in sorted(p for p in OUT.iterdir() if p.is_dir()) if OUT.is_dir() else []:
        lodo, down, chk = _read(d / "lodo.tsv"), _read(d / "downsample.tsv"), _read(d / "check.tsv")
        rep = lodo[lodo.outcome_all.eq("reproduced")] if len(lodo) else lodo
        rows.append({"dataset": d.name, "rows_perturbed": len(chk), "replay_mismatch": int((~chk.ok).sum()) if len(chk) else 0,
                     "stored_mismatch": int((~chk.stored_ok).sum()) if len(chk) else 0,
                     "lodo_rows": len(lodo), "n_donors": int(lodo.n_donors.iloc[0]) if len(lodo) else np.nan,
                     "reproduced": len(rep), "fragile": int(rep.fragile.sum()) if len(rep) else 0,
                     "share_fragile": float(rep.fragile.mean()) if len(rep) else np.nan,
                     "changed_any_drop": int((lodo.drops_changed > 0).sum()) if len(lodo) else 0})
        if len(down):
            r = down[down.outcome_all.eq("reproduced")]
            for frac, g in r.groupby("fraction"):
                curves.append({"dataset": d.name, "fraction": frac, "donors_kept": int(g.donors_kept.iloc[0]),
                               "reproduced_rows": len(g), "mean_share_reproduced": float(g.share_reproduced.mean()),
                               "rows_reproduced_in_most_draws": int((g.share_reproduced >= 0.8).sum())})
    OUT.mkdir(parents=True, exist_ok=True)
    s, c = pd.DataFrame(rows), pd.DataFrame(curves)
    s.round(4).to_csv(OUT / "summary.tsv", sep="\t", index=False)
    c.round(4).to_csv(OUT / "downsample_summary.tsv", sep="\t", index=False)
    if len(s):
        print(s.round(3).to_string(index=False))
    if len(c):
        print(c.round(3).to_string(index=False))
    print("wrote", OUT / "summary.tsv", OUT / "downsample_summary.tsv")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(prog="oktopy perturb", description=__doc__.split("\n\n")[0])
    ap.add_argument("datasets", nargs="+", help="DATASET... or `summary`")
    ap.add_argument("--lodo-max-donors", type=int, default=150)
    ap.add_argument("--fractions", default="0.25,0.5,0.75")
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args(argv)
    if a.datasets == ["summary"]:
        return summary()
    fr = tuple(float(x) for x in a.fractions.split(",") if x)
    return max(run_dataset(ds, a.lodo_max_donors, fr, a.reps, a.seed) for ds in a.datasets)


if __name__ == "__main__":
    sys.exit(main())
