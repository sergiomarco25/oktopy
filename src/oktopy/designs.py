"""Curated test designs (oktopy engine, opt-in): re-tests for claims whose design the usual templates do not cover -
spatial niches and neighbourhoods, gradients along a pathology measure or the authors' pseudotime, the order of states
and the trend of genes along a path between labelled states, gene-gene correlation, ranking between cell classes,
co-expression in single cells, presence of a state within one group and a composition classifier.

Nothing here runs unless config/project.toml has `[tests] designs = true` and claims/design_tests.tsv lists the claim:

  claim_id   the claim
  design     one of DESIGNS below
  dataset    the dataset the row runs in, or "all" (every dataset the claim is tested in)
  params     ';'-separated key=value pairs; list values are ','-separated; e.g.
             "column=CNiche; labels=C8; contrast=ILD_vs_control; expect=-1"
  note       why this design tests the claim (and what part of it is left out)

Several rows of one claim in one dataset are parts that must all hold (an intersection-union test): the claim's row
is the part with the weakest support (the smallest oriented z), and any part that cannot be tested makes the claim not
testable there. Every design reports z oriented to the claim (positive = as claimed, `expect` gives the claimed sign of
the raw statistic; default +1), so a claim's own direction never flips a design's sign; template_used is
"design_<design>" (register each in [rating] effect_templates or pattern_templates of the project config).

Units are donors (animals) throughout. Spatial sections (cores, fields of view) are pooled per donor or, where a design
compares grades of sections, kept as donor x grade units with a permutation that respects donors (swap the grades
within donors that have both, shuffle them among donors that have one). Designs draw from their own random stream,
seeded from the claim, dataset and parameters, so they never shift the draws of other tests.

Designs (params; * = required):
  share              share of `labels`* (obs `column`, default author_cell_type) among cells whose `within_column`
                     (default `column`) is in `within` (empty: all cells), log odds per unit. Either a `contrast` code
                     (units donor x region, Mann-Whitney case vs reference) or `group_column` with `case`* and `ref`*
                     values (units donor x group value, donor-respecting permutation).
  composition_distance  per donor x group unit, the CLR composition of `column`*; each `query`* unit's distance to the
                     centroid of the `far`* units minus its distance to the centroid of the `near`* units (the donor's
                     own units left out); Wilcoxon signed-rank across query donors (positive: closer to `near`).
  neighbours         per spatial section, the `k` (default 10) nearest neighbours of each `from`* cell; observed count
                     of `to`* cells against the count expected if labels were placed at random within the section
                     (`reference=random`, default) or at the rate `to` cells occur among the neighbours of the
                     section's other cells (`reference=others`: neither from, to nor vs; robust to `to` cells
                     clustering with each other), log2((O+0.5)/(E+0.5)) per donor (sections pooled); with `vs`, the
                     difference to the same ratio for `vs` cells. Optional `within_column` / `within`: only cells in those labels (e.g. one niche).
                     Wilcoxon signed-rank across donors. Needs results/spatial/<dataset>.parquet (x, y; obs names).
  measure_association  Spearman across donors between the donor mean of the per-cell numeric obs `measure`* and the
                     share of `labels` among `within` (as `share`) or, with `gene`, the gene's log CPM in the cells of
                     `cells` (labels of `cells_column`, default cell_class).
  pseudotime_trend   per donor, Spearman across the donor's ranked units (spatial columns `unit`* and `rank`*, e.g. the
                     authors' airspaces and their pseudotime) of the share of `labels`* among `within` (or all cells of
                     the unit); `segment` = early / late keeps units below / above the median rank. Wilcoxon signed-rank
                     of the donors' correlations.
  pseudotime_order   per donor, mean rank of `then`* cells minus mean rank of `first`* cells; Wilcoxon signed-rank.
  path_order         cells of the states of `path`* ("A>B>C"; state labels of oktopy.states, or obs `column`) ordered
                     by a diffusion pseudotime rooted in A (genes the claim names are left out of its features); per
                     donor, the smaller of median(B) - median(A) and median(C) - median(B); Wilcoxon signed-rank.
                     Every path design needs the pseudotime to separate the path's end state from its start (AUROC >=
                     PATH_MIN_SEP); otherwise there is no path to test along (e.g. on a targeted panel).
  path_trend         along the same pseudotime, per donor the mean over genes of sign x Spearman(gene, pseudotime)
                     (`genes_up`, `genes_down`); Wilcoxon signed-rank.
  path_gene_order    along the same pseudotime, per donor the peak (`timing=peak`) or half-maximum rise
                     (`timing=rise`) position of each gene set in `sets`* ("G1,G2|G3|G4": earliest first); the smallest
                     gap between consecutive sets; Wilcoxon signed-rank.
  donor_gene_correlation  Spearman across donors of the log CPM of `x`* and `y`* in the pseudobulk of `states`* (state
                     labels, summed) or of the cells of obs `column` in `labels`.
  cell_gene_correlation   within the cells of `classes`* of each donor, Spearman across cells of `x`* with each gene
                     of `y`* after removing library-size dependence, averaged over `y`; Wilcoxon signed-rank.
  class_ranking      per donor, log CPM of `gene`* in each cell class (pseudobulk of the DE inputs): the lowest of the
                     `targets`* minus the highest other class (`top` too: the first target above the other targets);
                     Wilcoxon signed-rank.
  coexpression       within the cells of `classes`* of each donor, cells detecting any of `a`* and any of `b`*: observed
                     against expected under independence within library-size deciles, log2((O+0.5)/(E+0.5));
                     Wilcoxon signed-rank (`expect=-1`: mutually exclusive).
  state_versus       oktopy.states.versus_test of `state`* against `ref`* on `genes_up` / `genes_down`.
  existence_in_group oktopy.retest.state_existence_test on the cells of `classes`* from units on one side
                     (`side`, default ref) of `contrast`*; genes `genes`* (pattern family).
  majority           per donor on the `side` (default ref) of `contrast`*, log odds of `state`* among the cells of
                     the states `among`* (state labels, or obs `column`); Wilcoxon signed-rank against 0.
  classifier         donor-level CLR cell-class composition; leave-one-out L2 logistic regression of `contrast`*;
                     AUC, permutation p (pattern family).
"""
import hashlib
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy import stats

from oktopy import config as cfg

ROOT = cfg.REPO
H = cfg.HARMONISED
RES = cfg.RESULTS
TESTS = cfg.CONFIG.get("tests", {})
ON = bool(TESTS.get("designs", False))
DESIGN_FILE = ROOT / "claims" / "design_tests.tsv"
COLUMNS = ["claim_id", "design", "dataset", "params", "note"]
PREFIX = "design_"
MIN_UNITS = 3          # donors needed for any test
MIN_CELLS = 10         # cells of a label a donor needs to enter a neighbour or order statistic
N_PERM = 4999
PATH_CAP = 300         # cells per state and donor read for a path's pseudotime
PATH_MAX = 4000        # cells per state in all
PATH_MIN_SEP = 0.8     # a path is tested only if its pseudotime separates its end state from its start (AUROC)


class Missing(Exception):
    """The data cannot test this part (reason in the message)."""


# ---------------------------------------------------------------------------------------------------- table and params

@lru_cache(maxsize=1)
def table():
    if not DESIGN_FILE.exists():
        return pd.DataFrame(columns=COLUMNS, dtype=str)
    t = pd.read_csv(DESIGN_FILE, sep="\t", dtype=str, comment="#").fillna("")
    t = t.reindex(columns=COLUMNS, fill_value="")
    for c in COLUMNS:
        t[c] = t[c].astype(str).str.strip()
    return t


def rows_for(claim_id, ds):
    t = table()
    return t[t.claim_id.eq(str(claim_id)) & (t.dataset.eq(ds) | t.dataset.eq("all"))]


def claims_for(ds):
    """Claims with a design row for dataset ds (they are tested even when their context has no usual test)."""
    t = table()
    return set(t.claim_id[t.dataset.eq(ds) | t.dataset.eq("all")]) if ON else set()


def parse(params):
    out = {}
    for part in str(params).split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def lst(p, key, default=()):
    v = p.get(key, "")
    return [x.strip() for x in v.split(",") if x.strip()] if v else list(default)


def seed(*parts):
    return int(hashlib.md5("|".join(map(str, parts)).encode()).hexdigest()[:8], 16)


# ---------------------------------------------------------------------------------------------------- statistics

def _z(sign, p):
    return float(np.sign(sign) * stats.norm.isf(max(float(p), 1e-300) / 2))


def one_sample(values, expect, test, extra=None):
    """Wilcoxon signed-rank of per-donor values against 0 (two-sided); z oriented by `expect`."""
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    if len(v) < MIN_UNITS:
        raise Missing(f"{len(v)} donors with enough cells (need {MIN_UNITS})")
    if np.allclose(v, 0):
        raise Missing("no variation across donors")
    p = float(stats.wilcoxon(v, alternative="two-sided").pvalue)
    s = np.median(v) if np.median(v) != 0 else v.mean()
    sd = v.std(ddof=1)
    d = float(v.mean() / sd) if sd > 0 else np.nan
    n = len(v)
    out = {"z": _z(s, p) * expect, "p": p, "effect": float(v.mean()) * expect, "n_case": n, "n_ref": 0,
           "test": test}
    if np.isfinite(d):
        out["d_native"], out["se_native"] = d * expect, float(np.sqrt(1 / n + d ** 2 / (2 * n)))
    return {**out, **(extra or {})}


def two_group(a, r, expect, test, extra=None):
    a, r = np.asarray(a, float), np.asarray(r, float)
    a, r = a[np.isfinite(a)], r[np.isfinite(r)]
    if len(a) < MIN_UNITS or len(r) < MIN_UNITS:
        raise Missing(f"{len(a)} case and {len(r)} reference units (need {MIN_UNITS} each)")
    p = float(stats.mannwhitneyu(a, r, alternative="two-sided").pvalue)
    d = a.mean() - r.mean()
    return {"z": _z(d, p) * expect, "p": p, "effect": float(d) * expect, "n_case": len(a), "n_ref": len(r),
            "test": test, **(extra or {})}


def correlation(x, y, expect, test, extra=None):
    x, y = pd.Series(x, dtype=float), pd.Series(y, dtype=float)
    ok = x.notna() & y.notna()
    x, y = x[ok], y[ok]
    if len(x) < 6 or x.nunique() < 3 or y.nunique() < 3:
        raise Missing(f"{len(x)} donors with both values (need 6 and 3 distinct)")
    rho, p = stats.spearmanr(x, y)
    if not np.isfinite(p):
        raise Missing("correlation undefined")
    return {"z": _z(rho, p) * expect, "p": float(p), "effect": float(rho) * expect, "n_case": len(x), "n_ref": 0,
            "test": test, **(extra or {})}


def donor_permutation(values, donors, groups, case, ref, expect, rng, test, extra=None):
    """Difference in mean between `case` and `ref` units (donor x group); null from permutations that swap the two
    labels within donors having both and shuffle them among donors having one (donors stay the unit of exchange)."""
    v = pd.DataFrame({"v": np.asarray(values, float), "donor": donors, "g": groups})
    v = v[v.g.isin([case, ref]) & np.isfinite(v.v)]
    a, r = v.g.eq(case).values, v.g.eq(ref).values
    if a.sum() < MIN_UNITS or r.sum() < MIN_UNITS:
        raise Missing(f"{a.sum()} {case} and {r.sum()} {ref} units (need {MIN_UNITS} each)")
    obs = v.v[a].mean() - v.v[r].mean()
    both = v.groupby("donor").g.nunique()
    paired = v.donor.isin(both.index[both.eq(2)]).values
    single = np.where(~paired)[0]
    pidx = {d: np.where(v.donor.values == d)[0] for d in both.index[both.eq(2)]}
    lab = v.g.eq(case).values.copy()
    null = np.empty(N_PERM)
    for i in range(N_PERM):
        x = lab.copy()
        for d, ix in pidx.items():
            if rng.random() < 0.5:
                x[ix] = ~x[ix]
        x[single] = rng.permutation(x[single])
        null[i] = v.v.values[x].mean() - v.v.values[~x].mean()
    p = float((np.sum(np.abs(null) >= abs(obs) - 1e-12) + 1) / (N_PERM + 1))
    return {"z": _z(obs, p) * expect, "p": p, "effect": float(obs) * expect, "n_case": int(a.sum()),
            "n_ref": int(r.sum()), "test": test, "n_donors_both": int(both.eq(2).sum()), **(extra or {})}


def logit(k, n):
    return np.log((k + 0.5) / (n - k + 0.5))


# ---------------------------------------------------------------------------------------------------- data access

@lru_cache(maxsize=4)
def obs_table(ds):
    from oktopy.h5io import read_df
    o = read_df(H / f"{ds}.h5ad")
    o.index = o.index.astype(str)
    if "enrichment" in o:  # as the pseudobulk: sorted cells count for the sorted classes, unsorted cells for the rest
        from oktopy.states import keep_mask
        o = o[keep_mask(o)]
    return o


@lru_cache(maxsize=4)
def spatial(ds):
    f = RES / "spatial" / f"{ds}.parquet"
    if not f.exists():
        raise Missing(f"no cell coordinates for {ds} (results/spatial/{ds}.parquet)")
    s = pd.read_parquet(f)
    s.index = s.index.astype(str)
    return s


def col(o, name):
    if name not in o:
        raise Missing(f"no obs column '{name}' in this dataset")
    return o[name].astype(str)


def regions_of(ctx, o):
    r = [x for x in str(getattr(ctx, "regions", "")).split(";") if x]
    have = set(o.region.astype(str).unique())
    r = [x for x in r if x in have]
    return r or sorted(have)


def gene_cols(ds, genes):
    """Column index of each gene (symbol, alias or renamed form) in the dataset, or None."""
    from oktopy.retest import gene_index, map_gene
    from oktopy.h5io import read_df
    names = np.asarray(read_df(H / f"{ds}.h5ad", "var").index.astype(str))
    up = gene_index(names)
    pos = {g: i for i, g in enumerate(names)}
    out = {}
    for g in genes:
        m = map_gene(g, up)
        if m is not None:
            out[g] = pos[m]
    return out, names


def read_cells(ds, obs_names, cols=None):
    """Counts of the given cells (CSR, rows in the order of `obs_names` sorted by file position)."""
    from oktopy.h5io import read_csr
    full = obs_table_all(ds)
    pos = pd.Series(np.arange(len(full)), index=full)
    rows = np.sort(pos.loc[list(obs_names)].values)
    X = read_csr(H / f"{ds}.h5ad", rows=rows, cols=cols, check_int=False)
    return X, full[rows]


@lru_cache(maxsize=4)
def obs_table_all(ds):
    from oktopy.h5io import read_df
    return pd.Index(read_df(H / f"{ds}.h5ad").index.astype(str))


def lib_size(ds, names):
    o = obs_table(ds)
    if "total_counts" in o:
        return o.loc[names, "total_counts"].astype(float).values
    X, _ = read_cells(ds, names)
    return np.asarray(X.sum(1)).ravel()


# ---------------------------------------------------------------------------------------------------- spatial designs

def d_share(ds, p, ctx, rng):
    o = obs_table(ds)
    c = p.get("column", "author_cell_type")
    labels = lst(p, "labels")
    within = lst(p, "within")
    wcol = p.get("within_column", c)
    if not labels:
        raise Missing("no labels")
    sel = col(o, wcol).isin(within).values if within else np.ones(len(o), bool)
    sub = o[sel]
    hit = col(sub, c).isin(labels).values
    expect = int(p.get("expect", 1))
    what = f"{','.join(labels)} among {','.join(within) or 'all cells'}"
    if "group_column" in p:
        g = col(sub, p["group_column"])
        t = pd.DataFrame({"donor": sub.donor.astype(str).values, "g": g.values, "hit": hit})
        u = t.groupby(["donor", "g"], observed=True).hit.agg(["sum", "size"]).reset_index()
        u = u[u["size"] >= MIN_CELLS]
        return donor_permutation(logit(u["sum"], u["size"]), u.donor.values, u.g.values, p["case"], p["ref"], expect,
                                 rng, f"share of {what}, {p['case']} vs {p['ref']} (donor x {p['group_column']} units,"
                                      " donor-respecting permutation)",
                                 {"prop_case": float((u["sum"] / u["size"])[u.g.eq(p["case"])].mean()),
                                  "prop_ref": float((u["sum"] / u["size"])[u.g.eq(p["ref"])].mean())})
    from oktopy.contrasts import unit_groups
    from oktopy.retest import UNIT_COLUMNS
    regs = regions_of(ctx, sub)
    unit = (sub.donor.astype(str) + "|" + sub.region.astype(str)).values
    t = pd.DataFrame({"unit": unit, "hit": hit, "region": sub.region.astype(str).values})
    t = t[t.region.isin(regs)]
    k = t.groupby("unit").hit.agg(["sum", "size"])
    k = k[k["size"] >= MIN_CELLS]
    meta = sub.assign(unit=unit)[[x for x in UNIT_COLUMNS if x in sub and x != "cell_class"] + ["unit"]] \
        .groupby("unit", observed=True).first().loc[k.index]
    con = p.get("contrast") or str(getattr(ctx, "contrast", ""))
    grp = unit_groups(meta)
    if con not in grp:
        raise Missing(f"contrast '{con}' unknown")
    s = logit(k["sum"], k["size"])
    a, r = s[grp[con].eq("case").values], s[grp[con].eq("ref").values]
    prop = k["sum"] / k["size"]
    return two_group(a, r, expect, f"share of {what}, {con} (donor units, Mann-Whitney)",
                     {"prop_case": float(prop[a.index].mean()) if len(a) else np.nan,
                      "prop_ref": float(prop[r.index].mean()) if len(r) else np.nan,
                      "regions_tested": ";".join(regs)})


def d_composition_distance(ds, p, ctx, rng):
    o = obs_table(ds)
    c, gcol = p.get("column"), p.get("group_column")
    if not c or not gcol:
        raise Missing("column and group_column needed")
    t = pd.crosstab([o.donor.astype(str).values, col(o, gcol).values], col(o, c).values)
    t = t[t.sum(1) >= MIN_CELLS * 10]
    pr = (t + 0.5).div((t + 0.5).sum(1), axis=0)
    clr = np.log(pr).sub(np.log(pr).mean(1), axis=0)
    donors, grades = clr.index.get_level_values(0), clr.index.get_level_values(1)
    q, near, far = p["query"], p["near"], p["far"]
    vals = []
    for i in np.where(grades == q)[0]:
        d = donors[i]
        nm = (grades == near) & (donors != d)
        fm = (grades == far) & (donors != d)
        if nm.sum() < MIN_UNITS or fm.sum() < MIN_UNITS:
            continue
        x = clr.values[i]
        vals.append(np.linalg.norm(x - clr.values[fm].mean(0)) - np.linalg.norm(x - clr.values[nm].mean(0)))
    return one_sample(vals, int(p.get("expect", 1)),
                      f"{c} composition of {q} units: distance to {far} centroid minus distance to {near} centroid "
                      "(CLR, own donor left out; Wilcoxon signed-rank across donors)",
                      {"n_ref": int((grades == far).sum())})


def d_neighbours(ds, p, ctx, rng):
    from scipy.spatial import cKDTree
    o = obs_table(ds)
    sp = spatial(ds).reindex(o.index)
    c = p.get("column", "author_cell_type")
    frm, to, vs = lst(p, "from"), lst(p, "to"), lst(p, "vs")
    k = int(p.get("k", 10))
    if not frm or not to:
        raise Missing("from and to needed")
    m = sp.x.notna().values
    if p.get("within"):
        m &= col(o, p.get("within_column", c)).isin(lst(p, "within")).values
    sub = o[m]
    xy = sp.loc[m, ["x", "y"]].values
    lab = col(sub, c).values
    A, B = np.isin(lab, frm), np.isin(lab, to)
    V = np.isin(lab, vs) if vs else None
    sec = col(sub, p.get("section", "sample")).values
    donor = sub.donor.astype(str).values
    ref = p.get("reference", "random")
    acc = {}
    for s in np.unique(sec[A]):
        ix = np.where(sec == s)[0]
        a = A[ix]
        n = len(ix)
        if a.sum() == 0 or n <= k + 1:
            continue
        tree = cKDTree(xy[ix])
        d = donor[ix[0]]
        r = acc.setdefault(d, np.zeros(5))
        b = B[ix]
        v = V[ix] if V is not None else np.zeros(n, bool)
        if ref == "others":  # the rate among the neighbours of the section's other cells (neither from, to nor vs)
            oth = ~a & ~b & ~v
            if oth.sum() < MIN_CELLS:
                continue
            _, nn_all = tree.query(xy[ix], k=k + 1)
            nn_all = nn_all[:, 1:]
            nn = nn_all[a]
            rate_b = b[nn_all[oth]].mean()
            rate_v = v[nn_all[oth]].mean()
            r[1] += rate_b * k * a.sum()
            r[3] += rate_v * k * a.sum()
        else:  # labels placed at random among the section's cells
            _, nn = tree.query(xy[ix][a], k=k + 1)
            nn = nn[:, 1:]
            r[1] += (k * (b.sum() - b[a]) / (n - 1)).sum()
            r[3] += (k * (v.sum() - v[a]) / (n - 1)).sum()
        r[0] += b[nn].sum()
        r[2] += v[nn].sum()
        r[4] += a.sum()
    vals = []
    for d, r in acc.items():
        if r[4] < int(p.get("min_cells", MIN_CELLS)):
            continue
        lr = np.log2((r[0] + 0.5) / (r[1] + 0.5))
        if V is not None:
            lr -= np.log2((r[2] + 0.5) / (r[3] + 0.5))
        vals.append(lr)
    where = f" within {','.join(lst(p, 'within'))}" if p.get("within") else ""
    what = f"{','.join(to)}" + (f" relative to {','.join(vs)}" if vs else "")
    null = ("the neighbours of the section's other cells" if ref == "others" else "random labels within each section")
    return one_sample(vals, int(p.get("expect", 1)),
                      f"{k} nearest neighbours of {','.join(frm)}{where}: {what}, observed vs {null}, log2 ratio per "
                      "donor (Wilcoxon signed-rank)",
                      {"classes_tested": ",".join(frm)})


def unit_measure(o, measure):
    m = pd.to_numeric(o[measure], errors="coerce") if measure in o else None
    if m is None:
        raise Missing(f"no obs column '{measure}'")
    return m.groupby(o.donor.astype(str).values).mean()


def d_measure_association(ds, p, ctx, rng):
    o = obs_table(ds)
    meas = unit_measure(o, p["measure"])
    expect = int(p.get("expect", 1))
    if p.get("gene"):
        cells_col = p.get("cells_column", "cell_class")
        sel = o.index[col(o, cells_col).isin(lst(p, "cells")).values]
        gc, _ = gene_cols(ds, [p["gene"]])
        if not gc:
            raise Missing(f"{p['gene']} not measured")
        X, names = read_cells(ds, sel, cols=[gc[p["gene"]]])
        lib = lib_size(ds, names)
        don = o.loc[names, "donor"].astype(str).values
        g = pd.DataFrame({"x": np.asarray(X.sum(1)).ravel(), "lib": lib, "d": don}).groupby("d").sum()
        g = g[g.lib > 0]
        q = np.log2(g.x / g.lib * 1e6 + 1)
        what = f"{p['gene']} log CPM in {','.join(lst(p, 'cells'))}"
    else:
        c = p.get("column", "author_cell_type")
        within = lst(p, "within")
        sub = o[col(o, p.get("within_column", c)).isin(within).values] if within else o
        hit = col(sub, c).isin(lst(p, "labels")).values
        k = pd.Series(hit).groupby(sub.donor.astype(str).values).agg(["sum", "size"])
        k = k[k["size"] >= MIN_CELLS]
        q = logit(k["sum"], k["size"])
        what = f"share of {','.join(lst(p, 'labels'))} among {','.join(within) or 'all cells'}"
    return correlation(meas.reindex(q.index), q, expect,
                       f"{what} ~ donor mean {p['measure']} (Spearman across donors; sections pooled)")


def _ranked_units(ds, p):
    o = obs_table(ds)
    sp = spatial(ds).reindex(o.index)
    u, r = p.get("unit", "lumen_id"), p.get("rank", "lumen_rank")
    if u not in sp or r not in sp:
        raise Missing(f"no spatial columns {u}, {r}")
    m = sp[r].notna().values
    t = pd.DataFrame({"unit": sp[u].values[m], "rank": sp[r].values[m].astype(float),
                      "donor": o.donor.astype(str).values[m],
                      "label": col(o, p.get("column", "author_cell_type")).values[m]}, index=o.index[m])
    return t, o.loc[t.index]


def d_pseudotime_trend(ds, p, ctx, rng):
    t, o = _ranked_units(ds, p)
    within = lst(p, "within")
    if within:
        t = t[col(o, p.get("within_column", p.get("column", "author_cell_type"))).isin(within).values]
    t = t.assign(hit=t.label.isin(lst(p, "labels")))
    u = t.groupby("unit").agg(rank=("rank", "first"), donor=("donor", "first"), k=("hit", "sum"), n=("hit", "size"))
    seg = p.get("segment", "all")
    med = u["rank"].median()
    if seg == "early":
        u = u[u["rank"] <= med]
    elif seg == "late":
        u = u[u["rank"] > med]
    u["share"] = u.k / u.n
    rhos = []
    for d, g in u.groupby("donor"):
        if len(g) < int(p.get("min_units", 8)) or g.share.nunique() < 2 or g["rank"].nunique() < 3:
            continue
        rhos.append(stats.spearmanr(g["rank"], g.share)[0])
    return one_sample(rhos, int(p.get("expect", 1)),
                      f"share of {','.join(lst(p, 'labels'))} per ranked unit ~ rank ({seg} segment), Spearman per "
                      "donor (Wilcoxon signed-rank of the donors' correlations)")


def d_pseudotime_order(ds, p, ctx, rng):
    t, _ = _ranked_units(ds, p)
    first, then = lst(p, "first"), lst(p, "then")
    vals = []
    for d, g in t.groupby("donor"):
        a, b = g["rank"][g.label.isin(first)], g["rank"][g.label.isin(then)]
        if min(len(a), len(b)) < int(p.get("min_cells", MIN_CELLS)):
            continue
        vals.append(b.mean() - a.mean())
    return one_sample(vals, int(p.get("expect", 1)),
                      f"mean rank of {','.join(then)} minus {','.join(first)} cells per donor (Wilcoxon signed-rank)")


# ---------------------------------------------------------------------------------------------------- paths of states

def state_labels(ds, names, column=None):
    """obs name -> label for the given state names: oktopy.states labels (author or usable transferred) or an obs
    column. Returns (Series, source) where source is author / transferred."""
    if column:
        o = obs_table(ds)
        s = col(o, column)
        return s[s.isin(names)], "author"
    from oktopy import states
    side = states.read_side(ds)
    if side is None:
        raise Missing("no state labels for this dataset (oktopy states)")
    out, srcs = [], set()
    for n in names:
        g = states.group_of(n)
        if g is None or g not in side:
            raise Missing(f"state '{n}' has no labels here")
        src, why = states._usable(ds, n)
        if src is None:
            raise Missing(why)
        srcs.add(src)
        s = side[g].dropna()
        out.append(s[s.eq(n)])
    lab = pd.concat(out)
    lab = lab[~lab.index.duplicated(keep=False)]
    return lab, "transferred" if "transferred" in srcs else "author"


@lru_cache(maxsize=16)
def path_pseudotime(ds, path, column, exclude, sd):
    """Diffusion pseudotime of the cells of the path's states (a tuple, start first), rooted in the start state; genes
    in `exclude` are left out of the features. Returns (DataFrame obs name -> state, donor, pt, gene matrix columns),
    log-normalised expression (CSR, cells x genes), gene names, label source."""
    import anndata as ad
    import scanpy as sc
    from oktopy.states import lognorm
    rng = np.random.default_rng(sd)
    lab, source = state_labels(ds, list(path), column or None)
    o = obs_table(ds)
    lab = lab[lab.index.isin(o.index)]
    don = o.loc[lab.index, "donor"].astype(str)
    keep = []
    for n in path:
        ix = lab.index[lab.eq(n).values]
        if len(ix) == 0:
            raise Missing(f"no cells of {n}")
        dd = don[ix]
        pick = np.concatenate([rng.permutation(np.asarray(dd.index[dd.eq(d).values]))[:PATH_CAP]
                               for d in dd.unique()])
        keep.append(rng.permutation(pick)[:PATH_MAX])
    keep = np.concatenate(keep)
    X, names = read_cells(ds, keep)
    L = lognorm(X)
    from oktopy.h5io import read_df
    genes = np.asarray(read_df(H / f"{ds}.h5ad", "var").index.astype(str))
    det = np.asarray((X > 0).mean(0)).ravel()
    feat = np.where((det >= 0.01) & ~np.isin(np.char.upper(genes.astype(str)), [g.upper() for g in exclude]))[0]
    if len(feat) > 2000:
        mean = np.asarray(L[:, feat].mean(0)).ravel()
        sq = np.asarray(L[:, feat].multiply(L[:, feat]).mean(0)).ravel()
        feat = feat[np.argsort(-(sq - mean ** 2))[:2000]]
    a = ad.AnnData(L[:, feat].toarray().astype(np.float32))
    sc.pp.scale(a, max_value=10)
    sc.tl.pca(a, n_comps=min(20, len(feat) - 1, a.n_obs - 1), random_state=0)
    sc.pp.neighbors(a, n_neighbors=15, random_state=0)
    sc.tl.diffmap(a, n_comps=10)
    st = lab.loc[names].values
    dc1 = a.obsm["X_diffmap"][:, 1]
    start, end = st == path[0], st == path[-1]
    if np.median(dc1[start]) > np.median(dc1[end]):
        dc1 = -dc1
    a.uns["iroot"] = int(np.where(start)[0][np.argmin(dc1[start])])
    sc.tl.dpt(a)
    pt = a.obs["dpt_pseudotime"].values.astype(float)
    ok = np.isfinite(pt)
    rank = np.full(len(pt), np.nan)
    rank[ok] = stats.rankdata(pt[ok]) / ok.sum()
    cells = pd.DataFrame({"state": st, "donor": o.loc[names, "donor"].astype(str).values, "pt": rank}, index=names)
    a_, b_ = rank[start & ok], rank[end & ok]
    sep = float(stats.mannwhitneyu(b_, a_).statistic / (len(a_) * len(b_))) if len(a_) and len(b_) else np.nan
    return cells, L, genes, source, sep


def _path(ds, p, extra_genes=()):
    path = tuple(x.strip() for x in p["path"].split(">") if x.strip())
    if len(path) < 2:
        raise Missing("a path needs two states")
    excl = tuple(sorted({g for k in ("genes_up", "genes_down", "sets", "exclude") for g in
                         p.get(k, "").replace("|", ",").split(",") if g.strip()} | set(extra_genes)))
    excl = tuple(g.strip() for g in excl)
    cells, L, genes, source, sep = path_pseudotime(ds, path, p.get("column", ""), excl, seed(ds, path, excl))
    if not np.isfinite(sep) or sep < PATH_MIN_SEP:
        raise Missing(f"the pseudotime does not separate {path[0]} from {path[-1]} (AUROC {sep:.2f} < {PATH_MIN_SEP}): "
                      "no path to test along")
    return path, (cells, L, genes, source)


def d_path_order(ds, p, ctx, rng):
    path, (cells, _, _, source) = _path(ds, p)
    if len(path) != 3:
        raise Missing("path_order needs three states A>B>C")
    vals = []
    for d, g in cells.dropna(subset=["pt"]).groupby("donor"):
        med = [g.pt[g.state.eq(s)] for s in path]
        if min(len(m) for m in med) < int(p.get("min_cells", 5)):
            continue
        a, b, c = (np.median(m) for m in med)
        vals.append(min(b - a, c - b))
    return one_sample(vals, int(p.get("expect", 1)),
                      f"{path[1]} between {path[0]} and {path[2]} on a diffusion pseudotime rooted in {path[0]}: "
                      "smaller gap of the donor's state medians (Wilcoxon signed-rank)",
                      {"state_source": source, "classes_tested": ">".join(path)})


def _gene_matrix(ds, L, genes, wanted):
    from oktopy.retest import gene_index, map_gene
    up = gene_index(genes)
    pos = {g: i for i, g in enumerate(genes)}
    hit = {g: pos[map_gene(g, up)] for g in wanted if map_gene(g, up) is not None}
    return hit


def d_path_trend(ds, p, ctx, rng):
    path, (cells, L, genes, source) = _path(ds, p)
    signs = {**{g: 1 for g in lst(p, "genes_up")}, **{g: -1 for g in lst(p, "genes_down")}}
    hit = _gene_matrix(ds, L, genes, signs)
    if not hit:
        raise Missing("none of the genes measured")
    M = L[:, list(hit.values())].toarray()
    vals = []
    for d in cells.donor.unique():
        ix = np.where(cells.donor.values == d)[0]
        ix = ix[np.isfinite(cells.pt.values[ix])]
        if len(ix) < int(p.get("min_cells", 20)):
            continue
        st = cells.state.values[ix]
        if (st == path[0]).sum() < 3 or (st == path[-1]).sum() < 3:
            continue
        r = []
        for j, gname in enumerate(hit):
            y = M[ix, j]
            if np.ptp(y) == 0:
                continue
            r.append(signs[gname] * stats.spearmanr(cells.pt.values[ix], y)[0])
        if r:
            vals.append(np.mean(r))
    return one_sample(vals, int(p.get("expect", 1)),
                      f"genes along {'>'.join(path)} (diffusion pseudotime): mean signed Spearman per donor "
                      "(Wilcoxon signed-rank)",
                      {"state_source": source, "classes_tested": ">".join(path), "n_genes": len(hit)})


def d_path_gene_order(ds, p, ctx, rng):
    path, (cells, L, genes, source) = _path(ds, p)
    sets = [[g.strip() for g in s.split(",") if g.strip()] for s in p["sets"].split("|")]
    hits = [_gene_matrix(ds, L, genes, s) for s in sets]
    if any(not h for h in hits):
        raise Missing("a gene set has no measured gene")
    timing, nb = p.get("timing", "peak"), int(p.get("bins", 8))
    vals = []
    for d in cells.donor.unique():
        ix = np.where((cells.donor.values == d) & np.isfinite(cells.pt.values))[0]
        if len(ix) < nb * 5:
            continue
        pt = cells.pt.values[ix]
        b = np.minimum((stats.rankdata(pt) / len(pt) * nb).astype(int), nb - 1)
        centre = np.array([pt[b == i].mean() for i in range(nb)])
        times = []
        for h in hits:
            tt = []
            for j in h.values():
                y = L[ix, j].toarray().ravel()
                m = np.array([y[b == i].mean() for i in range(nb)])
                if np.ptp(m) == 0:
                    continue
                if timing == "rise":
                    tt.append(centre[np.argmax(m >= m.min() + 0.5 * np.ptp(m))])
                else:
                    tt.append(centre[np.argmax(m)])
            times.append(np.mean(tt) if tt else np.nan)
        if np.all(np.isfinite(times)):
            vals.append(min(times[i + 1] - times[i] for i in range(len(times) - 1)))
    return one_sample(vals, int(p.get("expect", 1)),
                      f"{timing} position of gene sets along {'>'.join(path)}: smallest gap between consecutive sets "
                      "per donor (Wilcoxon signed-rank)",
                      {"state_source": source, "classes_tested": ">".join(path)})


# ---------------------------------------------------------------------------------------------------- genes and classes

def d_donor_gene_correlation(ds, p, ctx, rng):
    xs, ys = lst(p, "x"), lst(p, "y")
    if p.get("states"):
        lab, source = state_labels(ds, lst(p, "states"))
    else:
        lab, source = state_labels(ds, lst(p, "labels"), p.get("column", "author_cell_type"))
    o = obs_table(ds)
    lab = lab[lab.index.isin(o.index)]
    gc, _ = gene_cols(ds, xs + ys)
    if not all(g in gc for g in xs + ys):
        raise Missing(f"not measured: {sorted(set(xs + ys) - set(gc))}")
    X, names = read_cells(ds, lab.index, cols=[gc[g] for g in xs + ys])
    don = o.loc[names, "donor"].astype(str).values
    lib = lib_size(ds, names)
    df = pd.DataFrame(X.toarray(), columns=xs + ys).assign(lib=lib, d=don).groupby("d").agg(["sum", "size"])
    n = df[("lib", "size")]
    df = df[n >= int(p.get("min_cells", 20))]
    cpm = {g: np.log2(df[(g, "sum")] / df[("lib", "sum")] * 1e6 + 1) for g in xs + ys}
    x = pd.concat([cpm[g] for g in xs], axis=1).mean(1)
    y = pd.concat([cpm[g] for g in ys], axis=1).mean(1)
    return correlation(x, y, int(p.get("expect", 1)),
                       f"donor log CPM of {','.join(xs)} vs {','.join(ys)} in {','.join(lst(p, 'states') or lst(p, 'labels'))}"
                       " (Spearman across donors)", {"state_source": source})


def d_cell_gene_correlation(ds, p, ctx, rng):
    o = obs_table(ds)
    classes = lst(p, "classes")
    xg, ys = p["x"], lst(p, "y")
    gc, _ = gene_cols(ds, [xg] + ys)
    if xg not in gc or not any(g in gc for g in ys):
        raise Missing("genes not measured")
    ys = [g for g in ys if g in gc]
    sel = o.index[col(o, p.get("column", "cell_class")).isin(classes).values]
    sel = pd.Index(sel)
    don = o.loc[sel, "donor"].astype(str)
    pick = np.concatenate([rng.permutation(np.asarray(don.index[don.eq(d).values]))[:2000] for d in don.unique()])
    X, names = read_cells(ds, pick, cols=[gc[xg]] + [gc[g] for g in ys])
    lib = lib_size(ds, names)
    L = np.log1p(X.toarray() / np.maximum(lib, 1)[:, None] * 1e4)
    dep = np.log1p(lib)
    don = o.loc[names, "donor"].astype(str).values
    vals = []
    for d in np.unique(don):
        ix = np.where(don == d)[0]
        if len(ix) < int(p.get("min_cells", 50)):
            continue
        D = np.c_[np.ones(len(ix)), dep[ix]]
        R = L[ix] - D @ np.linalg.lstsq(D, L[ix], rcond=None)[0]
        if np.ptp(L[ix, 0]) == 0:
            continue
        r = [stats.spearmanr(R[:, 0], R[:, j + 1])[0] for j in range(len(ys)) if np.ptp(L[ix, j + 1]) > 0]
        if r:
            vals.append(np.nanmean(r))
    return one_sample(vals, int(p.get("expect", 1)),
                      f"within {','.join(classes)} cells: Spearman of {xg} with {','.join(ys)} after library-size "
                      "adjustment, per donor (Wilcoxon signed-rank)", {"classes_tested": ",".join(classes)})


def d_class_ranking(ds, p, ctx, rng):
    from oktopy.retest import DE, fname, unit_table
    gene, targets = p["gene"], lst(p, "targets")
    o = obs_table(ds)
    regs = regions_of(ctx, o)
    ut = unit_table(ds)
    if ut is None:
        raise Missing("no pseudobulk inputs")
    classes = sorted({c for c in o.cell_class.astype(str).unique() if c not in ("Unknown", "nan", "ALL")})
    excl = set(lst(p, "exclude"))
    lc = {}
    for reg in regs:
        for cls in classes:
            f = DE / ds / "input" / f"{reg}__{fname(cls)}.csv.gz"
            if not f.exists() or cls in excl:
                continue
            x = pd.read_csv(f, index_col=0)
            from oktopy.retest import gene_index, map_gene
            m = map_gene(gene, gene_index(x.index))
            # a class whose pseudobulk dropped the gene (filtered as not expressed there) counts as not expressing it
            lc[cls] = np.log2(x.loc[m] / x.sum(0) * 1e6 + 1) if m is not None else pd.Series(0.0, index=x.columns)
    if not lc:
        raise Missing("no pseudobulk inputs for these regions")
    tab = pd.DataFrame(lc)
    if all((tab[c] == 0).all() for c in tab):
        raise Missing(f"{gene} not measured")
    if not set(targets) <= set(tab.columns):
        raise Missing(f"classes missing: {sorted(set(targets) - set(tab.columns))}")
    others = [c for c in tab.columns if c not in targets]
    vals, vals_top = [], []
    for u, r in tab.iterrows():
        t, ot = r[targets], r[others].dropna()
        if t.isna().any() or len(ot) < 3:
            continue
        vals.append(t.min() - ot.max())
        if p.get("top", "") == "true":
            vals_top.append(t.iloc[0] - t.iloc[1:].max())
    res = one_sample(vals, int(p.get("expect", 1)),
                     f"{gene} log CPM per donor: lowest of {','.join(targets)} minus highest other class "
                     "(Wilcoxon signed-rank)", {"classes_tested": ",".join(targets)})
    if vals_top:
        top = one_sample(vals_top, 1, f"{gene}: {targets[0]} above the other targets")
        if top["z"] < res["z"]:
            top["note"] = f"weaker part: {targets[0]} above {','.join(targets[1:])}"
            res = {**res, **{k: top[k] for k in ("z", "p", "effect", "d_native", "se_native", "note") if k in top}}
    return res


def d_coexpression(ds, p, ctx, rng):
    o = obs_table(ds)
    A, B = lst(p, "a"), lst(p, "b")
    gc, _ = gene_cols(ds, A + B)
    a_cols, b_cols = [gc[g] for g in A if g in gc], [gc[g] for g in B if g in gc]
    if not a_cols or not b_cols:
        raise Missing("genes not measured")
    sel = o.index[col(o, p.get("column", "cell_class")).isin(lst(p, "classes")).values]
    X, names = read_cells(ds, sel, cols=a_cols + b_cols)
    X = X.tocsc()
    a = np.asarray((X[:, :len(a_cols)] > 0).sum(1)).ravel() > 0
    b = np.asarray((X[:, len(a_cols):] > 0).sum(1)).ravel() > 0
    lib = lib_size(ds, names)
    don = o.loc[names, "donor"].astype(str).values
    vals = []
    for d in np.unique(don):
        ix = np.where(don == d)[0]
        if len(ix) < int(p.get("min_cells", 50)) or a[ix].sum() < 3 or b[ix].sum() < 3:
            continue
        q = pd.qcut(stats.rankdata(lib[ix]), 10, labels=False, duplicates="drop")
        O = (a[ix] & b[ix]).sum()
        E = sum(a[ix][q == i].mean() * b[ix][q == i].mean() * (q == i).sum() for i in np.unique(q))
        vals.append(np.log2((O + 0.5) / (E + 0.5)))
    return one_sample(vals, int(p.get("expect", 1)),
                      f"cells detecting {','.join(A)} and {','.join(B)}: observed vs expected under independence within "
                      "library-size deciles, log2 ratio per donor (Wilcoxon signed-rank)",
                      {"classes_tested": ",".join(lst(p, "classes"))})


def d_state_versus(ds, p, ctx, rng):
    from oktopy import states
    o = obs_table(ds)
    genes = {**{g: 1 for g in lst(p, "genes_up")}, **{g: -1 for g in lst(p, "genes_down")}}
    for s in (p["state"], p["ref"]):
        if s != "rest":
            src, why = states._usable(ds, s)
            if src is None:
                raise Missing(why)
    df = states.versus_test(ds, regions_of(ctx, o), p["state"], p["ref"], genes, int(p.get("min_cells", 5)))
    if df is None or df.empty:
        raise Missing(f"too few donors with both {p['state']} and {p['ref']}")
    r = df.iloc[0].to_dict()
    e = int(p.get("expect", 1))
    return {"z": float(r["z"]) * e, "p": float(r["p"]), "effect": float(r["effect"]) * e, "n_case": int(r["n_case"]),
            "n_ref": 0, "test": r["test"], "classes_tested": r["cell_class"], "n_genes": int(r["n_genes"])}


def d_existence_in_group(ds, p, ctx, rng):
    import scanpy as sc
    from oktopy import retest
    from oktopy.contrasts import unit_groups
    o = obs_table(ds)
    con, side = p["contrast"], p.get("side", "ref")
    regs = regions_of(ctx, o)
    unit = (o.donor.astype(str) + "|" + o.region.astype(str))
    meta = o.assign(unit=unit.values)[[c for c in retest.UNIT_COLUMNS if c in o and c != "cell_class"] + ["unit"]] \
        .groupby("unit", observed=True).first()
    g = unit_groups(meta)
    if con not in g:
        raise Missing(f"contrast '{con}' unknown")
    units = set(g.index[g[con].eq(side)])
    sel = o.index[unit.isin(units).values & o.cell_class.astype(str).isin(lst(p, "classes")).values
                  & o.region.astype(str).isin(regs).values]
    if len(sel) > retest.MAX_STATE_CELLS:
        sel = pd.Index(np.sort(rng.choice(np.asarray(sel), retest.MAX_STATE_CELLS, replace=False)))
    if len(sel) < 200:
        raise Missing(f"{len(sel)} cells of {','.join(lst(p, 'classes'))} on the {side} side")
    import anndata as ad
    X, names = read_cells(ds, sel)
    from oktopy.h5io import read_df
    b = ad.AnnData(X, obs=o.loc[names, ["donor"]].copy(),
                   var=pd.DataFrame(index=read_df(H / f"{ds}.h5ad", "var").index.astype(str)))
    b.obs["total_counts"] = lib_size(ds, names)
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    r = retest.state_existence_test(ds, regs, lst(p, "classes"), lst(p, "genes"), cells=b, rng=rng)
    if r is None:
        raise Missing("too few marker genes detected")
    out = {k: r[k] for k in ("z", "p", "effect", "n_case", "n_ref", "test", "donor_spread", "tail_ratio")}
    out["test"] = f"{r['test']}; {side} side of {con} only"
    out["classes_tested"] = ",".join(lst(p, "classes"))
    # as the state_existence template: a coherent programme without a distinct, widespread subpopulation is partial
    if out["p"] < 0.05 and out["z"] > 0 and (r["tail_ratio"] < 2 or r["donor_spread"] < 0.5):
        out["partial"] = ("coherent programme, no distinct subpopulation" if r["tail_ratio"] < 2
                          else "distinct but concentrated in few donors")
    return out


def d_majority(ds, p, ctx, rng):
    """Per donor on one side of a contrast, the log odds of `state`* among the cells of the states `among`*;
    Wilcoxon signed-rank against 0 (positive: the state is the majority)."""
    from oktopy import retest
    from oktopy.contrasts import unit_groups
    among = lst(p, "among")
    lab, source = state_labels(ds, among, p.get("column") or None)
    o = obs_table(ds)
    lab = lab[lab.index.isin(o.index)]
    sub = o.loc[lab.index]
    regs = regions_of(ctx, o)
    unit = (sub.donor.astype(str) + "|" + sub.region.astype(str)).values
    meta = sub.assign(unit=unit)[[c for c in retest.UNIT_COLUMNS if c in sub and c != "cell_class"] + ["unit"]] \
        .groupby("unit", observed=True).first()
    g = unit_groups(meta)
    con, side = p["contrast"], p.get("side", "ref")
    if con not in g:
        raise Missing(f"contrast '{con}' unknown")
    keep = set(g.index[g[con].eq(side)]) & {u for u in meta.index if u.split("|")[1] in regs}
    t = pd.DataFrame({"unit": unit, "hit": lab.eq(p["state"]).values})
    t = t[t.unit.isin(keep)]
    k = t.groupby("unit").hit.agg(["sum", "size"])
    k = k[k["size"] >= MIN_CELLS]
    return one_sample(logit(k["sum"], k["size"]), int(p.get("expect", 1)),
                      f"log odds of {p['state']} among {','.join(among)} per donor, {side} side of {con} "
                      "(Wilcoxon signed-rank against an even split)",
                      {"state_source": source, "prop_ref": float((k["sum"] / k["size"]).mean())})


def d_classifier(ds, p, ctx, rng):
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    from oktopy import retest
    con = p["contrast"]
    o = retest.cell_obs(ds)
    regs = regions_of(ctx, o)
    o = o[o.region.astype(str).isin(regs)]
    unit = (o.donor.astype(str) + "|" + o.region.astype(str)).values
    counts = pd.crosstab(unit, o.cell_class.astype(str))
    counts = counts.drop(columns=[c for c in ("Unknown",) if c in counts])
    counts = counts[counts.sum(1) >= 100]
    prop = (counts + 0.5).div((counts + 0.5).sum(1), axis=0)
    clr = np.log(prop).sub(np.log(prop).mean(1), axis=0)
    meta = retest.unit_meta(ds).reindex(clr.index)
    g = meta[con] if con in meta else pd.Series("", index=meta.index)
    keep = g.isin(["case", "ref"]).values
    Xc, y = clr.values[keep], g.values[keep] == "case"
    if y.sum() < 4 or (~y).sum() < 4:
        raise Missing(f"{y.sum()} case and {(~y).sum()} reference donors (need 4 each)")
    Xc = (Xc - Xc.mean(0)) / (Xc.std(0) + 1e-9)

    def loo_auc(yy):
        s = np.empty(len(yy))
        for i in range(len(yy)):
            m = np.arange(len(yy)) != i
            s[i] = LogisticRegression(C=1.0, max_iter=2000).fit(Xc[m], yy[m]).decision_function(Xc[i:i + 1])[0]
        return roc_auc_score(yy, s)

    auc = loo_auc(y)
    n_perm = int(p.get("n_perm", 200))
    null = np.array([loo_auc(rng.permutation(y)) for _ in range(n_perm)])
    p1 = float((np.sum(null >= auc) + 1) / (n_perm + 1))  # one-sided: better than chance
    p2 = min(1.0, 2 * p1)
    return {"z": float(stats.norm.isf(p1)), "p": p2, "effect": float(auc), "n_case": int(y.sum()),
            "n_ref": int((~y).sum()), "test": f"leave-one-out logistic regression on donor CLR composition, {con}: AUC "
                                              f"{auc:.2f} vs {n_perm} label permutations"}


DESIGNS = {"share": d_share, "composition_distance": d_composition_distance, "neighbours": d_neighbours,
           "measure_association": d_measure_association, "pseudotime_trend": d_pseudotime_trend,
           "pseudotime_order": d_pseudotime_order, "path_order": d_path_order, "path_trend": d_path_trend,
           "path_gene_order": d_path_gene_order, "donor_gene_correlation": d_donor_gene_correlation,
           "cell_gene_correlation": d_cell_gene_correlation, "class_ranking": d_class_ranking,
           "coexpression": d_coexpression, "state_versus": d_state_versus,
           "existence_in_group": d_existence_in_group, "classifier": d_classifier, "majority": d_majority}
# designs whose z comes from a structure or a classifier, not a donor contrast (rating: pattern family)
PATTERN_DESIGNS = {"existence_in_group", "classifier"}
TEMPLATES = {PREFIX + d for d in DESIGNS}


# ---------------------------------------------------------------------------------------------------- entry point

def run_part(ds, row, ctx):
    fn = DESIGNS.get(row.design)
    if fn is None:
        return {"outcome": "not_testable", "note": f"unknown design '{row.design}'"}
    p = parse(row.params)
    rng = np.random.default_rng(seed(row.claim_id, ds, row.design, row.params))
    try:
        r = fn(ds, p, ctx, rng)
    except Missing as e:
        return {"outcome": "not_testable", "note": str(e)}
    from oktopy.retest import classify_outcome
    r["outcome"] = classify_outcome(r["z"], r["p"], 1)
    if r.get("partial") and r["outcome"] == "reproduced":
        r["outcome"], r["note"] = "direction_only", r["partial"]
    return r


def design_test(ctx, ds, sigs=None):
    """Result rows for a claim listed in claims/design_tests.tsv for dataset ds, or None (the usual test runs)."""
    if not ON:
        return None
    rows = rows_for(getattr(ctx, "claim_id", ""), ds)
    if rows.empty:
        return None
    parts = [(r, run_part(ds, r, ctx)) for r in rows.itertuples()]
    label = PREFIX + rows.design.iloc[0]
    desc = "; ".join(f"[{r.design}] " + (f"z {x['z']:.2f}, p {x['p']:.2g}, n {x.get('n_case', 0)}"
                                          + (f"+{x['n_ref']}" if x.get("n_ref") else "")
                                          if x["outcome"] != "not_testable" else f"not testable: {x['note']}")
                     for r, x in parts)
    bad = [x for _, x in parts if x["outcome"] == "not_testable"]
    if bad:
        return [{"template_used": label, "outcome": "not_testable",
                 "note": ("part not testable: " if len(parts) > 1 else "") + bad[0]["note"],
                 "set_test": desc[:900]}]
    _, w = min(parts, key=lambda t: t[1]["z"])  # the weakest part (all parts must hold)
    out = {"template_used": label, "z": w["z"], "p": w["p"], "effect": w["effect"], "n_case": w["n_case"],
           "n_ref": w.get("n_ref", 0), "n_tests": 1, "outcome": w["outcome"],
           "regions_tested": w.get("regions_tested", ";".join(regions_of(ctx, obs_table(ds))) if ds else ""),
           "classes_tested": w.get("classes_tested", str(getattr(ctx, "cell_classes", ""))),
           "set_test": (desc if len(parts) > 1 else w.get("test", ""))[:900],
           "note": ("; ".join(str(x) for x in (w.get("note"), f"{len(parts)} parts, weakest shown" if len(parts) > 1
                                                else None) if x))}
    for k in ("d_native", "se_native", "state_source", "prop_case", "prop_ref", "n_genes", "donor_spread",
              "tail_ratio"):
        if k in w and w[k] is not None and not (isinstance(w[k], float) and np.isnan(w[k])):
            out[k] = w[k]
    return [no_narrower(out)]


def no_narrower(out):
    """Widen se_native to |d_native| / |z| when that is larger.

    The rating builds its interval from d_native and se_native. With few donors the analytic standard error of a
    standardised mean is far narrower than the rank test allows (4 donors with similar values give d = 26, se = 9,
    while a Wilcoxon test of 4 donors cannot reach p < 0.05); so the interval excludes 0 only when the design's own
    test does."""
    d, se, z = out.get("d_native"), out.get("se_native"), out.get("z", np.nan)
    if d is not None and se is not None and np.isfinite(z) and abs(z) > 0:
        out["se_native"] = max(float(se), abs(float(d)) / abs(float(z)))
    return out
