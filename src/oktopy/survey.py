"""The survey: basic analyses across the harmonised datasets that need no claim (composition, consensus DEGs, recurring
gene modules), each result reported as a data-derived finding with a verdict and certainty of its own.

Usage: oktopy survey [--out DIR] [--datasets DS ...] [--contrasts C ...] [--no-modules] [--jobs N]
  (analysis environment; reads results/de_cache and harmonised/pseudobulk; documentation in docs/survey.md)

Datasets are grouped by species, model (each mouse model on its own; human datasets pooled), region and comparison,
and pooled only inside a group, so mouse models are never pooled and human comes first everywhere. In each group:
  composition   per dataset, the logit share of each cell class per donor unit (sorted nuclei and the datasets of
                [rating] enriched_sort left out), case minus reference with a Welch SE; pooled by DerSimonian-Laird
                random effects, with I2
  DEGs          the edgeR fits of the DE cache per class and dataset, combined per gene by a weighted Stouffer z
                (weights sqrt(n_case + n_ref); meta p, BH FDR per group x class) and an inverse-variance log fold
                change (SE from each fit's |logFC| / |z|) with Cochran's Q / I2; a consensus DEG has meta FDR < fdr
                and the same direction in >= max(min_datasets, dir_share x k) datasets
  modules       per class and dataset, co-expression modules of the most variable genes across donor units
                (log2 CPM, Pearson correlation, average-linkage clustering cut at 1 - min_corr), matched across
                datasets by Jaccard overlap (average linkage, at most one module per dataset); kept when found in
                >= min_datasets datasets. Each consensus module is scored per unit (mean z of its genes) in every
                dataset of its group and tested against each comparison (Hedges' g), sex (male vs female, Hedges'
                g), age and stage (Spearman rho as Fisher z); datasets pooled by DerSimonian-Laird.
Every pooled result is rated by one deterministic rule (rate(); docs/survey.md), with the claims' verdict words. The
ratings are never written into the claim ratings: the findings sit in their own table and atlas tab.

Writes (DIR, default results/survey): findings.tsv (the data contract: finding_id, kind, species, model, cell_class,
region, feature, direction, k_datasets, k_same_direction, effect, se, fdr, i2, genes, verdict, certainty, then
contrast, label), composition.tsv (per dataset and pooled rows), de_consensus.tsv (rated DEGs), modules.tsv
(module_id, gene, weight, kme), module_info.tsv, module_recurrence.tsv, module_assoc.tsv (per dataset), module_meta.tsv
(pooled), groups.tsv, params.json. When [release] private_datasets is set, the same analysis without them goes to
DIR/public/ (what `oktopy atlas --public` shows).

config/project.toml [survey], all optional:
  contrasts        comparisons to survey (default: every contrast of config/contrasts.toml whose reference side is
                   only the control group, e.g. {disease = "control"})
  split_models     species whose datasets are grouped by model (inventory/datasets.tsv column `model`); default
                   every species except human
  min_datasets 2, fdr 0.05, dir_share 0.75, i2_high 0.5      the rating rule
  min_lfc 0.5                       smallest pooled |log2 fold change| of a DEG finding or consensus DEG
  de_all false                      also pool the "ALL" pseudobulk (mixes composition into expression)
  min_units 3                       units per side in a dataset
  exclude_classes ["Unknown"]       never reported
  de_keep 60                        DEGs per group x class x direction kept for the page (by FDR)
  module_genes 1500, module_min_units 10, module_min_size 20, module_min_corr 0.3, module_jaccard 0.15,
  module_min_dataset_genes 3000, module_max 12                 the module step
  dir                               the folder the atlas reads (default results/survey); also $OKTOPY_SURVEY_DIR or
                                    $<PREFIX>_SURVEY_DIR (e.g. for a check build from a survey written elsewhere)
"""
import argparse
import json
import math
import os
import sys
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from oktopy import config as cfg
from oktopy.meta import bh, dersimonian_laird

OPTS = cfg.CONFIG.get("survey", {})
DEFAULTS = {"contrasts": None, "split_models": None, "min_datasets": 2, "fdr": 0.05, "dir_share": 0.75,
            "i2_high": 0.5, "min_units": 3, "exclude_classes": ["Unknown"], "de_keep": 60, "module_genes": 1500,
            "module_min_units": 10, "module_min_size": 20, "module_min_corr": 0.3, "module_jaccard": 0.15,
            "module_min_dataset_genes": 3000, "module_max": 12, "enriched_sort": None,
            "min_lfc": 0.5, "de_all": False, "findings_top": 20, "findings_min_k": 3}
FINDING_COLUMNS = ["finding_id", "kind", "species", "model", "cell_class", "region", "feature", "direction",
                   "k_datasets", "k_same_direction", "effect", "se", "fdr", "i2", "genes", "verdict", "certainty",
                   "contrast", "label"]
LEVELS = ["Very low", "Low", "Moderate", "High"]
SPECIES_ALIASES = {"homo sapiens": "human", "hs": "human", "mus musculus": "mouse", "mm": "mouse",
                   "rattus norvegicus": "rat", "macaca mulatta": "macaque", "macaca fascicularis": "macaque"}


def opts(over=None):
    o = dict(DEFAULTS)
    o.update({k: v for k, v in OPTS.items() if k in DEFAULTS})
    o.update(over or {})
    return o


# ------------------------------------------------------------------ the rating rule (docs/survey.md)
def rate(k, k_same, fdr, i2, o=None):
    """Verdict and certainty of a pooled result (claims' verdict words; never a claim rating).
    Supported: FDR < fdr, >= 2 datasets in the pooled direction and a share in that direction >= dir_share.
    Partly supported: FDR < fdr with a smaller share, or FDR < 0.25 with the share met.
    Inconclusive: otherwise. Certainty starts High for >= 3 datasets, Moderate for 2; one level down for I2 > i2_high,
    one more for I2 > 0.75, one down when the share is below dir_share, one down for Partly supported; Inconclusive
    is at most Low."""
    o = o or opts()
    if not k or k < o["min_datasets"]:
        return "Untested", "Very low"
    share = k_same / k
    fdr = 1.0 if fdr is None or not np.isfinite(fdr) else fdr
    i2 = 0.0 if i2 is None or not np.isfinite(i2) else i2
    dir_ok = share >= o["dir_share"] and k_same >= 2
    if fdr < o["fdr"] and dir_ok:
        v = "Supported"
    elif fdr < o["fdr"] or (fdr < 0.25 and dir_ok):
        v = "Partly supported"
    else:
        v = "Inconclusive"
    lvl = 3 if k >= 3 else 2
    lvl -= (i2 > o["i2_high"]) + (i2 > 0.75) + (share < o["dir_share"]) + (v == "Partly supported")
    if v == "Inconclusive":
        lvl = min(lvl, 1)
    return v, LEVELS[max(0, lvl)]


# ------------------------------------------------------------------ inputs
def survey_dir():
    """Where the atlas reads the survey: $OKTOPY_SURVEY_DIR, $<PREFIX>_SURVEY_DIR, [survey] dir, results/survey."""
    d = os.environ.get("OKTOPY_SURVEY_DIR") or cfg.env("SURVEY_DIR") or OPTS.get("dir")
    if not d:
        return cfg.RESULTS / "survey"
    p = Path(os.path.expanduser(str(d)))
    return p if p.is_absolute() else cfg.REPO / p


def species_name(v):
    s = str(v or "").strip().lower()
    return SPECIES_ALIASES.get(s, s)


def dataset_table(repo=None):
    """inventory/datasets.tsv -> DataFrame indexed by dataset with species and model (strings, may be empty)."""
    f = Path(repo or cfg.REPO) / "inventory" / "datasets.tsv"
    if not f.exists():
        return pd.DataFrame(columns=["species", "model"])
    t = pd.read_csv(f, sep="\t", dtype=str, comment="#").fillna("")
    key = next((k for k in ("dataset", "cohort") if k in t.columns), t.columns[0])
    t = t.drop_duplicates(key).set_index(key)
    out = pd.DataFrame(index=t.index)
    out["species"] = t["species"].map(species_name) if "species" in t else ""
    out["model"] = t["model"].str.strip() if "model" in t else ""
    return out


def survey_contrasts(path=None, explicit=None):
    """The comparisons to survey and the stage spec, from config/contrasts.toml."""
    path = Path(path or cfg.REPO / "config" / "contrasts.toml")
    spec = {}
    if path.exists():
        with open(path, "rb") as fh:
            spec = tomllib.load(fh)
    stage = spec.get("stage", {})
    names = list(spec.get("contrasts", {}))
    if explicit:
        return [c for c in explicit if c in names or not names], stage
    zero = str(stage.get("zero_group", "control"))
    gcol = stage.get("group_column", "group")
    out = []
    for n, c in spec.get("contrasts", {}).items():
        ref = c.get("ref", {})
        if len(ref) == 1 and str(ref.get(gcol, ref.get("disease", ""))).lower() in (zero.lower(), "control"):
            out.append(n)
    return out, stage


def units_table(de_root, ds):
    f = Path(de_root) / ds / "input" / "units.tsv"
    if not f.exists():
        return None
    return pd.read_csv(f, sep="\t", dtype=str, index_col=0).fillna("")


def group_of(ds, info, units, split_models):
    """(species, model) of a dataset: model only for species in split_models."""
    sp = info.at[ds, "species"] if ds in info.index else ""
    if not sp and units is not None and "species" in units:
        vals = {species_name(v) for v in units["species"] if v}
        sp = vals.pop() if len(vals) == 1 else ""
    sp = sp or "unknown"
    split = split_models if split_models is not None else None
    use_model = (sp != "human") if split is None else (sp in split)
    model = info.at[ds, "model"] if use_model and ds in info.index else ""
    return sp, model


def model_slug(species, model):
    m = model.split(":", 1)[-1].strip() if model else ""
    m = "".join(ch if ch.isalnum() else "-" for ch in m.lower()).strip("-")
    while "--" in m:
        m = m.replace("--", "-")
    return species + (f"-{m}" if m else "")


# ------------------------------------------------------------------ composition
def composition_counts(pb_file):
    """Pseudobulk obs (harmonised/pseudobulk/<ds>.h5ad) -> unit x class nuclei counts (sorted nuclei left out)."""
    import anndata as ad
    obs = ad.read_h5ad(pb_file, backed="r").obs
    if "enrichment" in obs:
        obs = obs[~obs.enrichment.astype(str).str.lower().eq("sorted")]
    unit = obs.donor.astype(str) + "|" + obs.region.astype(str)
    return pd.crosstab(unit, obs.cell_class.astype(str), values=obs.n_cells, aggfunc="sum").fillna(0)


def welch(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    d = a.mean() - b.mean()
    se = math.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))
    return d, (se if se > 0 else np.nan)


def composition_dataset(ds, counts, units, contrasts, o):
    """Per region x contrast x class: logit share difference (case - ref) with Welch SE."""
    rows = []
    tot = counts.sum(1)
    for con in contrasts:
        if con not in units:
            continue
        for reg in sorted(set(units.region)):
            u = units.index[units.region.eq(reg)].intersection(counts.index)
            g = units.loc[u, con]
            a_u, r_u = g.index[g.eq("case")], g.index[g.eq("ref")]
            if len(a_u) < o["min_units"] or len(r_u) < o["min_units"]:
                continue
            for cls in counts.columns:
                if cls in o["exclude_classes"]:
                    continue
                share = (counts[cls] + 0.5) / (tot + 1.0)
                lg = np.log(share / (1 - share))
                if counts.loc[u, cls].sum() < 20:
                    continue
                d, se = welch(lg[a_u], lg[r_u])
                p = 2 * stats.norm.sf(abs(d / se)) if se and np.isfinite(se) else np.nan
                rows.append({"dataset": ds, "region": reg, "contrast": con, "cell_class": cls, "est": d, "se": se,
                             "p": p, "n_case": len(a_u), "n_ref": len(r_u),
                             "prop_case": float((counts.loc[a_u, cls] / tot[a_u]).mean()),
                             "prop_ref": float((counts.loc[r_u, cls] / tot[r_u]).mean())})
    return rows


def pool_rows(per, keys, o):
    """DerSimonian-Laird over datasets for each key; columns k, k_same, est, se, p, i2, tau2."""
    out = []
    for key, g in per.groupby(keys, sort=False):
        g = g[np.isfinite(g.est) & np.isfinite(g.se) & (g.se > 0)]
        if len(g) < o["min_datasets"]:
            continue
        m = dersimonian_laird(g.est.values, g.se.values)
        k_same = int((np.sign(g.est) == np.sign(m["est"])).sum())
        out.append({**dict(zip(keys, key)), "k": m["k"], "k_same": k_same, "est": m["est"], "se": m["se"],
                    "p": m["p"], "i2": m["I2"], "tau2": m["tau2"], "datasets": ";".join(g.dataset)})
    return pd.DataFrame(out)


# ------------------------------------------------------------------ DEGs
def fname(cls):
    return cls.replace(" ", "_").replace("(", "").replace(")", "")


def de_dataset(de_root, ds, contrasts, o):
    """The DE cache of one dataset for the surveyed contrasts: gene, logFC, p, padj, region, cell_class, w."""
    log = Path(de_root) / ds / "de_log.tsv"
    if not log.exists() or log.stat().st_size == 0:
        return pd.DataFrame()
    try:
        lg = pd.read_csv(log, sep="\t")
    except pd.errors.EmptyDataError:
        return pd.DataFrame()
    parts = []
    for r in lg[lg.contrast.isin(contrasts)].itertuples():
        cls = str(r.cell_class)
        if cls in o["exclude_classes"] or cls.startswith("state_") or (cls == "ALL" and not o["de_all"]):
            continue
        f = Path(de_root) / ds / "de" / f"{r.region}__{fname(cls)}__{r.contrast}.tsv.gz"
        if not f.exists():
            continue
        t = pd.read_csv(f, sep="\t", usecols=lambda c: c in ("gene", "logFC", "p", "padj")).dropna(subset=["logFC", "p"])
        t = t.groupby("gene", as_index=False).first()
        t["region"], t["cell_class"], t["contrast"], t["dataset"] = r.region, cls, r.contrast, ds
        t["w"] = math.sqrt(float(r.n_case) + float(r.n_ref))
        parts.append(t)
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()


def de_meta(t, o):
    """Per group x class x gene: weighted Stouffer (p, FDR) and inverse-variance logFC (est, se, I2)."""
    keys = ["species", "model", "region", "contrast", "cell_class"]
    t = t.copy()
    t["z"] = np.sign(t.logFC) * stats.norm.isf(np.clip(t.p.values, 1e-300, 1) / 2)
    t["se_l"] = np.where(np.abs(t.z) > 1e-8, np.abs(t.logFC) / np.abs(t.z).clip(1e-8), np.nan)
    t["iv"] = 1 / t.se_l ** 2
    t.loc[~np.isfinite(t.iv), "iv"] = np.nan
    t["wz"], t["w2"], t["ivl"] = t.w * t.z, t.w ** 2, t.iv * t.logFC
    t["sig"] = (t.get("padj", pd.Series(1.0, index=t.index)).fillna(1) < 0.05).astype(int)
    g = t.groupby(keys + ["gene"], sort=False).agg(
        k=("dataset", "size"), wz=("wz", "sum"), w2=("w2", "sum"), ivs=("iv", "sum"), ivl=("ivl", "sum")).reset_index()
    g = g[g.k >= o["min_datasets"]].copy()
    if g.empty:
        return g
    g["zs"] = g.wz / np.sqrt(g.w2)
    g["p"] = 2 * stats.norm.sf(np.abs(g.zs))
    g["est"] = g.ivl / g.ivs
    g["se"] = 1 / np.sqrt(g.ivs)
    m = t.merge(g[keys + ["gene", "est"]], on=keys + ["gene"])
    m["q"] = m.iv * (m.logFC - m.est) ** 2
    m["same"] = np.sign(m.logFC) == np.sign(m.est)
    m["same_sig"] = m.same & (m.sig == 1)
    extra = m.groupby(keys + ["gene"], sort=False).agg(Q=("q", "sum"), k_same=("same", "sum"),
                                                       k_sig=("same_sig", "sum")).reset_index()
    g = g.drop(columns=["wz", "w2", "ivs", "ivl"]).merge(extra, on=keys + ["gene"])
    g["i2"] = np.where(g.Q > 0, np.clip((g.Q - (g.k - 1)) / g.Q, 0, 1), 0.0)
    # the Stouffer sign gives the direction when the two disagree (rare: a large, imprecise fold change)
    g["fdr"] = g.groupby(keys).p.transform(lambda x: bh(x.values))
    return g


# ------------------------------------------------------------------ modules
def logcpm(counts):
    lib = counts.sum(0).replace(0, np.nan)
    return np.log2(counts.div(lib, axis=1) * 1e6 + 1)


def find_modules(counts, o):
    """Co-expression modules of one class in one dataset: lists of genes (largest first)."""
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    lg = logcpm(counts)
    lg = lg[(lg.mean(1) >= 1.0) & np.isfinite(lg).all(1)]
    if lg.shape[1] < o["module_min_units"] or len(lg) < 3 * o["module_min_size"]:
        return []
    top = lg.var(1).sort_values(ascending=False).index[:o["module_genes"]]
    x = lg.loc[top].values
    x = (x - x.mean(1, keepdims=True)) / x.std(1, keepdims=True).clip(1e-9)
    c = np.corrcoef(x)
    d = np.clip(1 - c, 0, 2)
    np.fill_diagonal(d, 0)
    z = linkage(squareform(d, checks=False), "average")
    lab = fcluster(z, t=1 - o["module_min_corr"], criterion="distance")
    mods = [list(top[lab == L]) for L in np.unique(lab)]
    mods = [m for m in mods if len(m) >= o["module_min_size"]]
    return sorted(mods, key=len, reverse=True)[:o["module_max"]]


def match_modules(mods, o):
    """mods: [(dataset, genes)] -> clusters of indices (at most one module per dataset), by average-linkage Jaccard."""
    n = len(mods)
    sets = [set(g) for _, g in mods]
    J = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            if mods[i][0] != mods[j][0]:
                J[i, j] = J[j, i] = len(sets[i] & sets[j]) / len(sets[i] | sets[j])
    cl = [[i] for i in range(n)]
    while True:
        best, pair = o["module_jaccard"], None
        for a in range(len(cl)):
            da = {mods[i][0] for i in cl[a]}
            for b in range(a + 1, len(cl)):
                if da & {mods[i][0] for i in cl[b]}:
                    continue
                s = J[np.ix_(cl[a], cl[b])].mean()
                if s >= best:
                    best, pair = s, (a, b)
        if pair is None:
            return cl
        a, b = pair
        cl[a] = cl[a] + cl[b]
        del cl[b]


def unit_score(counts, genes):
    lg = logcpm(counts)
    g = [x for x in genes if x in lg.index]
    if len(g) < max(5, len(genes) // 2):
        return None, len(g)
    z = lg.loc[g]
    z = z.sub(z.mean(1), axis=0).div(z.std(1).replace(0, np.nan), axis=0)
    return z.mean(0), len(g)


def hedges(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    n1, n2 = len(a), len(b)
    sp = math.sqrt(((n1 - 1) * a.var(ddof=1) + (n2 - 1) * b.var(ddof=1)) / (n1 + n2 - 2))
    if not sp > 0:
        return np.nan, np.nan
    g = (a.mean() - b.mean()) / sp * (1 - 3 / (4 * (n1 + n2) - 9))
    return g, math.sqrt((n1 + n2) / (n1 * n2) + g ** 2 / (2 * (n1 + n2)))


def fisher(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 6 or len(np.unique(y)) < 3:
        return np.nan, np.nan, len(x)
    rho = stats.spearmanr(x, y)[0]
    if not np.isfinite(rho):
        return np.nan, np.nan, len(x)
    return float(np.arctanh(np.clip(rho, -0.999, 0.999))), 1 / math.sqrt(len(x) - 3), len(x)


def stage_values(units, stage):
    """The stage per unit ([stage] columns, the zero group as 0), or None."""
    for c in stage.get("columns", []):
        if c in units:
            v = pd.to_numeric(units[c], errors="coerce")
            if v.notna().any():
                zg = stage.get("zero_group")
                if zg is not None:
                    gc = stage.get("group_column", "group")
                    if gc in units:
                        v = v.where(~(v.isna() & units[gc].astype(str).eq(str(zg))), 0.0)
                return v
    return None


def factor_effects(score, units, contrasts, stage, o):
    """One module score (Series over units) -> {factor: (est, se, n)}."""
    out = {}
    u = units.loc[units.index.intersection(score.index)]
    s = score.loc[u.index]
    for con in contrasts:
        if con not in u:
            continue
        a, r = s[u[con].eq("case")].dropna(), s[u[con].eq("ref")].dropna()
        if len(a) >= o["min_units"] and len(r) >= o["min_units"]:
            out[con] = (*hedges(a, r), len(a) + len(r))
    if "sex" in u:
        sx = u.sex.astype(str).str.lower().str[0]
        a, r = s[sx.eq("m")].dropna(), s[sx.eq("f")].dropna()
        if len(a) >= o["min_units"] and len(r) >= o["min_units"]:
            out["sex"] = (*hedges(a, r), len(a) + len(r))
    if "age" in u:
        out["age"] = fisher(s.values, pd.to_numeric(u.age, errors="coerce").values)
    st = stage_values(u, stage) if stage else None
    if st is not None:
        out["stage"] = fisher(s.values, st.values.astype(float))
    return {k: v for k, v in out.items() if np.isfinite(v[0]) and np.isfinite(v[1])}


# ------------------------------------------------------------------ the run
def run(datasets=None, out=None, contrasts=None, modules=True, jobs=1, exclude=(), de_root=None, pb_root=None,
        repo=None, over=None, log=print):
    """Run the survey; returns {table name: DataFrame}. Paths default to the project's (results/de_cache,
    harmonised/pseudobulk, inventory, config/contrasts.toml)."""
    o = opts(over)
    repo = Path(repo or cfg.REPO)
    de_root = Path(de_root or cfg.RESULTS / "de_cache")
    pb_root = Path(pb_root or cfg.HARMONISED / "pseudobulk")
    out = Path(out or cfg.RESULTS / "survey")
    if datasets is None:
        datasets = list(cfg.DATASETS) or sorted(p.name for p in de_root.iterdir() if (p / "input").is_dir())
    datasets = [d for d in datasets if d not in set(exclude)]
    cons, stage = survey_contrasts(repo / "config" / "contrasts.toml", contrasts or o["contrasts"])
    info = dataset_table(repo)
    enriched = set(cfg.RATING.get("enriched_sort", []) if o["enriched_sort"] is None else o["enriched_sort"])
    split = o["split_models"]
    log(f"survey: {len(datasets)} datasets, contrasts {', '.join(cons)}")

    units, grp = {}, {}
    for ds in datasets:
        units[ds] = units_table(de_root, ds)
        grp[ds] = group_of(ds, info, units[ds], split)

    # composition
    comp = []
    for ds in datasets:
        f = pb_root / f"{ds}.h5ad"
        if ds in enriched or units[ds] is None or not f.exists():
            continue
        comp += composition_dataset(ds, composition_counts(f), units[ds], cons, o)
    comp = pd.DataFrame(comp)
    if len(comp):
        comp["species"] = comp.dataset.map(lambda d: grp[d][0])
        comp["model"] = comp.dataset.map(lambda d: grp[d][1])
    keys = ["species", "model", "region", "contrast", "cell_class"]
    comp_meta = pool_rows(comp, keys, o) if len(comp) else pd.DataFrame()
    if len(comp_meta):
        comp_meta["fdr"] = comp_meta.groupby(["species", "model", "region", "contrast"]).p.transform(lambda x: bh(x.values))
    log(f"survey: composition {len(comp)} dataset rows, {len(comp_meta)} pooled")

    # DEGs, one comparison at a time (memory)
    des = []
    for con in cons:
        parts = []
        for ds in datasets:
            t = de_dataset(de_root, ds, [con], o)
            if len(t):
                t["species"], t["model"] = grp[ds]
                parts.append(t)
        if parts:
            t = pd.concat(parts, ignore_index=True)
            for c in ("species", "model", "region", "contrast", "cell_class", "dataset"):
                t[c] = t[c].astype(str)
            des.append(de_meta(t, o))
    de = pd.concat(des, ignore_index=True) if des else pd.DataFrame()
    log(f"survey: DE {len(de)} gene x class x group rows pooled")

    # modules
    mod_tabs = modules_step(datasets, de_root, units, grp, cons, stage, o, jobs, log) if modules else {}

    tabs = assemble(comp, comp_meta, de, mod_tabs, o)
    tabs["groups"] = pd.DataFrame([{"dataset": d, "species": grp[d][0], "model": grp[d][1],
                                    "composition": d not in enriched} for d in datasets])
    write(tabs, out, {**o, "contrasts": cons, "datasets": datasets, "stage": stage.get("contrast", "stage")})
    log(f"survey: wrote {out}")
    return tabs


def _modules_of_input(args):
    path, o = args
    counts = pd.read_csv(path, index_col=0)
    return find_modules(counts, o), counts.shape


def modules_step(datasets, de_root, units, grp, cons, stage, o, jobs, log):
    """Per (species, model, region, class): modules per dataset, matched, scored and tested."""
    inputs = {}  # (species, model, region, class) -> [(dataset, path)]
    for ds in datasets:
        man = Path(de_root) / ds / "input" / "manifest.tsv"
        if units[ds] is None or not man.exists():
            continue
        m = pd.read_csv(man, sep="\t").drop_duplicates(["region", "cell_class"])
        for r in m.itertuples():
            cls = str(r.cell_class)
            if cls == "ALL" or cls.startswith("state_") or cls in o["exclude_classes"]:
                continue
            p = Path(de_root) / ds / "input" / r.file
            if p.exists():
                inputs.setdefault((*grp[ds], r.region, cls), []).append((ds, p))
    todo = [(k, ds, p) for k, v in inputs.items() if len({d for d, _ in v}) >= o["min_datasets"] for ds, p in v]
    log(f"survey: modules from {len(todo)} pseudobulk tables")
    if jobs > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(jobs) as ex:
            res = list(ex.map(_modules_of_input, [(p, o) for _, _, p in todo], chunksize=2))
    else:
        res = [_modules_of_input((p, o)) for _, _, p in todo]
    found = {}
    for (k, ds, p), (mods, shape) in zip(todo, res):
        if shape[0] >= o["module_min_dataset_genes"]:
            found.setdefault(k, []).extend((ds, m) for m in mods)
    info, genes, recur, assoc = [], [], [], []
    for k in sorted(found, key=lambda k: (k[0] != "human", k[0], k[1], k[2], k[3])):
        sp, model, reg, cls = k
        mods = found[k]
        n = 0
        cands = []
        for c in match_modules(mods, o):
            dsets = sorted({mods[i][0] for i in c})
            if len(dsets) < o["min_datasets"]:
                continue
            cnt = pd.Series([g for i in c for g in mods[i][1]]).value_counts()
            need = max(2, math.ceil(len(c) / 2))
            core = cnt[cnt >= need]
            if len(core) < max(5, o["module_min_size"] // 2):
                continue
            cands.append((len(dsets), len(core), c, core, dsets))
        tables = {ds: pd.read_csv(p, index_col=0) for ds, p in inputs[k]} if cands else {}
        for kd, ng, c, core, dsets in sorted(cands, key=lambda x: (-x[0], -x[1])):
            n += 1
            mid = f"{model_slug(sp, model)}.{reg}.{fname(cls)}.M{n}"
            core_genes = list(core.index)
            # scores in every dataset of the group with this class
            kme = {}
            for ds, counts in tables.items():
                sc, n_present = unit_score(counts, core_genes)
                member = [i for i in c if mods[i][0] == ds]
                jac = (len(set(mods[member[0]][1]) & set(core_genes)) / len(set(mods[member[0]][1]) | set(core_genes))
                       if member else 0.0)
                recur.append({"module_id": mid, "dataset": ds, "member": bool(member), "jaccard": round(jac, 3),
                              "genes_present": n_present})
                if sc is None:
                    continue
                if member:
                    lg = logcpm(counts.loc[[g for g in core_genes if g in counts.index]])
                    for g, r in lg.T.corrwith(sc).items():
                        kme.setdefault(g, []).append(r)
                for fac, (e, s, nn) in factor_effects(sc, units[ds], cons, stage, o).items():
                    assoc.append({"module_id": mid, "dataset": ds, "factor": fac, "est": e, "se": s, "n": nn})
            w = (core / len(c)).round(3)
            kmes = pd.Series({g: float(np.nanmean(v)) for g, v in kme.items()})
            order = sorted(core_genes, key=lambda g: (-w[g], -kmes.get(g, 0)))
            for g in order:
                genes.append({"module_id": mid, "gene": g, "weight": float(w[g]), "kme": round(kmes.get(g, np.nan), 3)})
            info.append({"module_id": mid, "species": sp, "model": model, "region": reg, "cell_class": cls,
                         "n_genes": len(core_genes), "k_datasets": kd, "datasets": ";".join(dsets),
                         "n_datasets_with_class": len({d for d, _ in inputs[k]}), "top_genes": ";".join(order[:8]),
                         "label": f"{cls} M{n} ({', '.join(order[:3])})"})
    log(f"survey: {len(info)} recurring modules")
    return {"module_info": pd.DataFrame(info), "modules": pd.DataFrame(genes),
            "module_recurrence": pd.DataFrame(recur), "module_assoc": pd.DataFrame(assoc)}


def cap_de_findings(f, o):
    """The gene findings that go to findings.tsv (and on to translation and repurpose): Supported only, in at least
    findings_min_k datasets (or every dataset of a smaller group), and per species x model x region x comparison x
    class x direction the findings_top genes with the largest |effect / se|. Every consensus gene stays in
    de_consensus.tsv; without this cap a genome-wide meta-analysis turns tens of thousands of genes into findings."""
    if not len(f) or not (f.kind == "de_gene").any():
        return f
    de, rest = f[f.kind == "de_gene"].copy(), f[f.kind != "de_gene"]
    keys = ["species", "model", "region", "contrast", "cell_class"]
    kmax = de.groupby(keys, dropna=False).k_datasets.transform("max")
    de = de[(de.verdict == "Supported") & (de.k_datasets >= np.minimum(int(o["findings_min_k"]), kmax))]
    de = de.assign(_z=(de.effect / de.se.replace(0, np.nan)).abs().fillna(0))
    de = de.sort_values("_z", ascending=False).groupby(keys + ["direction"], dropna=False).head(int(o["findings_top"]))
    return pd.concat([rest, de.drop(columns="_z")], ignore_index=True)


def assemble(comp, comp_meta, de, mod_tabs, o):
    """The output tables, with findings rated by rate()."""
    tabs = {}
    find = []

    def direction(e):
        return "up" if e > 0 else "down"

    def sp_token(sp, model):
        return model_slug(sp, model)

    # composition
    if len(comp_meta):
        vc = comp_meta.apply(lambda r: rate(r.k, r.k_same, r.fdr, r.i2, o), axis=1)
        comp_meta["verdict"], comp_meta["certainty"] = [v for v, _ in vc], [c for _, c in vc]
        for r in comp_meta.itertuples():
            find.append({"finding_id": f"SV:comp:{r.contrast}:{sp_token(r.species, r.model)}:{r.region}:{r.cell_class}",
                         "kind": "composition", "species": r.species, "model": r.model, "cell_class": r.cell_class,
                         "region": r.region, "feature": r.cell_class, "direction": direction(r.est), "k_datasets": r.k,
                         "k_same_direction": r.k_same, "effect": r.est, "se": r.se, "fdr": r.fdr, "i2": r.i2,
                         "genes": "", "verdict": r.verdict, "certainty": r.certainty, "contrast": r.contrast,
                         "label": f"{r.cell_class} share {'higher' if r.est > 0 else 'lower'}"})
    tabs["composition"] = pd.concat([comp.assign(level="dataset"), comp_meta.assign(level="pooled")],
                                    ignore_index=True) if len(comp) else pd.DataFrame()
    # DEGs
    if len(de):
        need = np.maximum(o["min_datasets"], np.ceil(o["dir_share"] * de.k))
        big = de.est.abs() >= o["min_lfc"]
        de["consensus"] = (de.fdr < o["fdr"]) & (de.k_same >= need) & big
        cand = de[(de.fdr < 0.25) & big].copy()
        vc = [rate(k, ks, f, i, o) for k, ks, f, i in zip(cand.k, cand.k_same, cand.fdr, cand.i2)]
        cand["verdict"], cand["certainty"] = [v for v, _ in vc], [c for _, c in vc]
        cand = cand[cand.verdict.isin(["Supported", "Partly supported"])]
        cand["direction"] = np.where(cand.est > 0, "up", "down")
        tabs["de_consensus"] = cand.sort_values(["species", "model", "region", "contrast", "cell_class", "fdr"])
        de["c_up"], de["c_down"] = de.consensus & (de.est > 0), de.consensus & (de.est < 0)
        summ = de.groupby(["species", "model", "region", "contrast", "cell_class"]).agg(
            n_genes=("gene", "size"), k_max=("k", "max"), n_up=("c_up", "sum"), n_down=("c_down", "sum")).reset_index()
        tabs["de_summary"] = summ
        for r in cand.itertuples():
            find.append({"finding_id": f"SV:de:{r.contrast}:{sp_token(r.species, r.model)}:{r.region}:{r.cell_class}:{r.gene}",
                         "kind": "de_gene", "species": r.species, "model": r.model, "cell_class": r.cell_class,
                         "region": r.region, "feature": r.gene, "direction": r.direction, "k_datasets": r.k,
                         "k_same_direction": r.k_same, "effect": r.est, "se": r.se, "fdr": r.fdr, "i2": r.i2,
                         "genes": r.gene, "verdict": r.verdict, "certainty": r.certainty, "contrast": r.contrast,
                         "label": f"{r.gene} {r.direction} in {r.cell_class}"})
    # modules
    tabs.update(mod_tabs)
    ma = mod_tabs.get("module_assoc", pd.DataFrame())
    if len(ma):
        mm = pool_rows(ma, ["module_id", "factor"], o)
        if len(mm):
            mm["fdr"] = mm.groupby("factor").p.transform(lambda x: bh(x.values))
            vc = mm.apply(lambda r: rate(r.k, r.k_same, r.fdr, r.i2, o), axis=1)
            mm["verdict"], mm["certainty"] = [v for v, _ in vc], [c for _, c in vc]
        tabs["module_meta"] = mm
        mi = mod_tabs["module_info"].set_index("module_id")
        gl = mod_tabs["modules"].groupby("module_id").gene.apply(";".join)
        for r in mm[~mm.factor.isin(["sex", "age"])].itertuples() if len(mm) else []:
            i = mi.loc[r.module_id]
            find.append({"finding_id": f"SV:mod:{r.factor}:{r.module_id}", "kind": "module", "species": i.species,
                         "model": i.model, "cell_class": i.cell_class, "region": i.region, "feature": r.module_id,
                         "direction": direction(r.est), "k_datasets": r.k, "k_same_direction": r.k_same,
                         "effect": r.est, "se": r.se, "fdr": r.fdr, "i2": r.i2, "genes": gl.get(r.module_id, ""),
                         "verdict": r.verdict, "certainty": r.certainty, "contrast": r.factor,
                         "label": f"{i.label} {'higher' if r.est > 0 else 'lower'}"})
    f = cap_de_findings(pd.DataFrame(find, columns=FINDING_COLUMNS), o)
    if len(f):
        f["k_datasets"], f["k_same_direction"] = f.k_datasets.astype(int), f.k_same_direction.astype(int)
        f["_sp"] = f.species.ne("human")
        f = f.sort_values(["_sp", "species", "model", "kind", "contrast", "region", "fdr"]).drop(columns="_sp")
    tabs["findings"] = f
    return tabs


def write(tabs, out, params):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for name, t in tabs.items():
        if t is None:
            continue
        t = t.copy()
        for c in t.select_dtypes("float").columns:
            t[c] = t[c].map(lambda v: float(f"{v:.4g}") if np.isfinite(v) else v)
        t.to_csv(out / f"{name}.tsv", sep="\t", index=False)
    (out / "params.json").write_text(json.dumps(params, indent=1, default=str))


# ------------------------------------------------------------------ the atlas
def _read(d, name):
    f = d / f"{name}.tsv"
    if not f.exists() or f.stat().st_size == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(f, sep="\t", dtype={"model": str}, keep_default_na=True)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def _cols(df, cols, digits=3):
    """Columnar lists for the page (smaller than records)."""
    df = df[[c for c in cols if c in df]].copy()
    for c in df.select_dtypes("number"):
        df[c] = df[c].map(lambda v: None if not np.isfinite(v) else float(f"{v:.{digits}g}"))
    df = df.astype(object).where(df.notna(), None)
    return {c: df[c].tolist() for c in df.columns}


def atlas_data(db=None, public=False, d=None):
    """{"survey": ...} for the "Across datasets" tab, or {} when the survey was not run. Reads survey_dir() (override:
    $OKTOPY_SURVEY_DIR); a public page with private datasets reads its public/ subfolder only (written without them)."""
    d = Path(d) if d else survey_dir()
    if public and cfg.PRIVATE_DATASETS:
        d = d / "public"
    f = _read(d, "findings")
    if f.empty:
        return {}
    params = json.loads((d / "params.json").read_text()) if (d / "params.json").exists() else {}
    keep_ds = (lambda x: x not in cfg.PRIVATE_DATASETS) if public else (lambda x: True)
    for t in (f,):
        t["model"] = t.model.fillna("")
    comp = _read(d, "composition")
    if len(comp):
        comp["model"] = comp.model.fillna("")
        comp = comp[comp.level.eq("pooled") | comp.dataset.map(lambda x: keep_ds(str(x)))]
    de = _read(d, "de_consensus")
    o = opts()
    if len(de):
        de["model"] = de.model.fillna("")
        de = (de.sort_values("fdr").groupby(["species", "model", "region", "contrast", "cell_class", "direction"])
              .head(int(params.get("de_keep", o["de_keep"]))))
    summ = _read(d, "de_summary")
    if len(summ):
        summ["model"] = summ.model.fillna("")
    mi, mg, mr, mm = (_read(d, n) for n in ("module_info", "modules", "module_recurrence", "module_meta"))
    if len(mi):
        mi["model"] = mi.model.fillna("")
    if len(mr):
        mr = mr[mr.dataset.map(lambda x: keep_ds(str(x)))]
    groups = {}
    for t in (comp[comp.level.eq("pooled")] if len(comp) else comp, summ):
        if len(t):
            for r in t[["species", "model", "region", "contrast"]].drop_duplicates().itertuples(index=False):
                groups[tuple(r)] = True
    corder = {c: i for i, c in enumerate(params.get("contrasts") or [])}
    nds = comp[comp.level.eq("dataset")].groupby("region").dataset.nunique().to_dict() if len(comp) else {}
    glist = sorted(groups, key=lambda g: (g[0] != "human", g[0], g[1], corder.get(g[3], 99), g[3], -nds.get(g[2], 0), g[2]))
    # per species and model: the page's tiles must never add a mouse model's results to the human ones
    counts = f.groupby(["kind", "verdict", "species", "model"], dropna=False).size().reset_index(name="n")
    out = {"params": {k: params.get(k, o.get(k)) for k in ("min_datasets", "fdr", "dir_share", "i2_high", "stage",
                                                            "contrasts")},
           "groups": [dict(zip(["species", "model", "region", "contrast"], g)) for g in glist],
           "counts": counts.to_dict("records"),
           "comp": _cols(comp, ["level", "species", "model", "region", "contrast", "cell_class", "dataset", "est",
                                "se", "p", "fdr", "k", "k_same", "i2", "n_case", "n_ref", "prop_case", "prop_ref",
                                "verdict", "certainty"]) if len(comp) else {},
           "de": _cols(de, ["species", "model", "region", "contrast", "cell_class", "gene", "est", "fdr", "k",
                            "k_same", "k_sig", "i2", "verdict", "certainty"]) if len(de) else {},
           "de_summary": _cols(summ, ["species", "model", "region", "contrast", "cell_class", "n_genes", "k_max",
                                      "n_up", "n_down"]) if len(summ) else {},
           "modules": mi.astype(object).where(mi.notna(), None).to_dict("records") if len(mi) else [],
           "module_genes": {m: g.gene.head(40).tolist() for m, g in mg.groupby("module_id", sort=False)} if len(mg) else {},
           "recurrence": _cols(mr, ["module_id", "dataset", "member", "jaccard"]) if len(mr) else {},
           "module_meta": _cols(mm, ["module_id", "factor", "k", "k_same", "est", "se", "fdr", "i2", "verdict",
                                     "certainty"]) if len(mm) else {}}
    return {"survey": out}


def main(argv=None):
    ap = argparse.ArgumentParser(prog="oktopy survey", description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", help="output folder (default results/survey)")
    ap.add_argument("--datasets", nargs="+", help="datasets (default [pipeline] datasets or every DE cache)")
    ap.add_argument("--contrasts", nargs="+", help="comparisons (default [survey] contrasts or every X_vs_control)")
    ap.add_argument("--no-modules", action="store_true", help="skip the module step")
    ap.add_argument("--jobs", type=int, default=1, help="processes for the module step")
    a = ap.parse_args(sys.argv[1:] if argv is None else argv)
    out = Path(a.out) if a.out else cfg.RESULTS / "survey"
    run(a.datasets, out, a.contrasts, not a.no_modules, a.jobs)
    if cfg.PRIVATE_DATASETS:
        run(a.datasets, out / "public", a.contrasts, not a.no_modules, a.jobs, exclude=cfg.PRIVATE_DATASETS)
    return 0


if __name__ == "__main__":
    sys.exit(main())
