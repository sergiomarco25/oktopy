"""Claim re-tests (oktopy engine). One entry point, `test_claim(ctx, dataset, sigs)`, used for internal
replication (dataset = the claim's own) and for cross-dataset replication; `run(mode, dataset)` tests every claim of
claims/contexts.tsv in one dataset.

Inputs: a row of claims/contexts.tsv, a harmonised dataset, and that claim's rows of claims/signatures_all.tsv.gz.
Evidence comes from (a) the edgeR DE cache (results/de_cache/<dataset>/de/<region>__<class>__<contrast>.tsv.gz) for
gene-level claims, (b) cell metadata for composition, (c) pseudobulk signature scores for states and pathology.
Every result row carries an `outcome` from `classify_outcome`:
  reproduced      significant in the claimed direction (FDR < 0.05 for single genes / set p < 0.05)
  direction_only  claimed direction, not significant
  contradicted    significant in the opposite direction
  not_reproduced  opposite direction, not significant (or no expected direction and not significant)
  not_testable    data, groups or genes missing (reason in `note`)
Units of analysis are donor x region throughout. Multiple regions / classes are tested separately and combined
with a weighted Stouffer z (weights = sqrt(n units)).

Facts about the field come from the project's config: the stage ([stage] in config/contrasts.toml: its contrast code
for a continuous association and its label), and [tests] in config/project.toml:
  gene_aliases   gene symbols renamed since publication (MARCH*/SEPT* -> MARCHF*/SEPTIN* is built in)
  concordance    contrast codes that compare two contrasts' fold changes: code = {contrasts = [a, b], template = ".."}
  genetic_test   "module:function" testing genetic_enrichment claims (the field's genetics; none: not testable)
  unit_columns   cell metadata the composition test reads (default: the harmonised schema's donor columns)
  sex            {column = "sex", contrast = CODE}: claims with the contrast "sex" are tested within each sex as
                 claims/sex_claims.tsv says (none: such claims are not testable)
  match_species  true: a claim is tested only in datasets of its species (claims/claim_species.tsv, else the paper's
                 species in inventory/papers.tsv; datasets: species in inventory/datasets.tsv); default false
  cross_species  {contrasts = {CLAIM_CONTRAST = OTHER_SPECIES_CONTRAST, ...}}: with match_species, `tests species`
                 tests each claim in the datasets of the other species, on the counterpart contrast (claims with
                 the contrast "within" keep it; claims whose contrast is not in the table are not testable). Gene
                 symbols match case-insensitively (SPP1 -> Spp1: one-to-one orthologues with the same symbol).
                 With `orthology` and `states` (oktopy.orthology) genes go by one-to-one orthologue and states
                 by their curated counterparts. These tests are context only: they go to results/tests/species/, the store's
                 claim_dataset_species table and the group comparisons (oktopy.groups), never to the rating
  states         true: claims about subpopulations are tested on state labels (oktopy.states, config/states.toml,
                 claims/state_claims.tsv); default false
  designs        true: claims listed in claims/design_tests.tsv are tested by the curated design named there
                 (oktopy.designs), before any other test; default false
Two curated tables switch on tests for single claims (absent: no such tests):
  claims/state_labels.tsv  claims about the share of author-defined states (supertypes, subclusters), tested on the
                           authors' labels in the datasets that carry them (`label_composition_test`)
  claims/sex_claims.tsv    which sex a "sex" claim is about and what it measures (`sex_test`)

Command line (analysis environment):
  oktopy tests internal DATASET   claims whose source dataset is DATASET
  oktopy tests cross DATASET      all other papers' claims, in DATASET
  oktopy tests species DATASET    the other species' claims, in DATASET ([tests] cross_species)
  add "gwas" to run only genetic_enrichment claims (written to <mode>_gwas/; "nogwas": all others)
Writes results/tests/<mode>/<dataset>.tsv.
"""
import importlib
import sys
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy import stats

from oktopy.survival import SURVIVAL_MIN_DONORS, SURVIVAL_MIN_EVENTS, cox_score_test, survival_values

from oktopy import config as cfg
from oktopy.contrasts import STAGE, stage_value, unit_groups

ROOT = cfg.REPO
H = cfg.HARMONISED
RES = cfg.RESULTS
DE = RES / "de_cache"
UP = {"up", "enriched", "associated_pos", "exists"}
DOWN = {"down", "depleted", "associated_neg"}
TESTS = cfg.CONFIG.get("tests", {})
ALIASES = {str(k).upper(): str(v) for k, v in TESTS.get("gene_aliases", {}).items()}
CONCORDANCE = {code: (tuple(v["contrasts"]), v["template"]) for code, v in TESTS.get("concordance", {}).items()}
# [tests] signatures_per_class = true: a signature whose rows name cell classes is applied per class (each class gets
# the rows naming it, and rows naming none or "All"). Off by default: one gene->sign map for all of a claim's classes.
PER_CLASS = bool(TESTS.get("signatures_per_class", False))
# [tests] states = true: claims about subpopulations (states, config/states.toml) are tested on state labels
# (oktopy.states: share of the group, expression within the state, state against state). Off by default.
STATES_ON = bool(TESTS.get("states", False))
# [tests] designs = true: claims listed in claims/design_tests.tsv are tested by the curated design named there
# (oktopy.designs: spatial niches and neighbourhoods, pseudotime, paths between states, ...). Off by default.
DESIGNS_ON = bool(TESTS.get("designs", False))
# 0.8.0, each off by default:
# [tests] communication = true (or a table with `resource`): communication_liana claims get the donor-level
#   ligand-receptor test (oktopy.communication) instead of the expression proxy on their named genes
# [tests] landscape = true: claims listed in claims/landscape.tsv are tested on the shape of the DE result
#   (oktopy.landscape: DEG specificity, the class with most DEGs, share of DEGs down, overlap of two contrasts)
# [tests] share_along_stage = true: pathology_correlation claims about a class's share along the stage (no genes,
#   no subpopulation) go to the CLR composition test along the stage instead of stopping at "no signature genes"
# [tests] genesets (oktopy.genesets) adds named gene sets to claims without genes; it acts in signatures()
COMM_ON = bool(TESTS.get("communication", False))
LANDSCAPE_ON = bool(TESTS.get("landscape", False))
SHARE_STAGE_ON = bool(TESTS.get("share_along_stage", False))
STAGE_CONTRAST = str(STAGE.get("contrast", "stage"))
STAGE_LABEL = str(STAGE.get("label", "stage"))
# [tests] survival = true, with a [survival] block naming the unit-table columns: claims whose contrast is the
# survival code are tested with the Cox score test (oktopy.survival) instead of a group comparison or a
# correlation along the stage. Off by default, and with it off nothing below changes: the contrast code is
# None, so no claim can match it. Survival is time-to-event with censoring, so a correlation against
# follow-up time would be wrong rather than merely weak; see oktopy/survival.py.
SURVIVAL_SPEC = cfg.CONFIG.get("survival", {}) if bool(TESTS.get("survival", False)) else {}
SURVIVAL_CONTRAST = str(SURVIVAL_SPEC.get("contrast", "survival")) if SURVIVAL_SPEC else None
SURVIVAL_LABEL = str(SURVIVAL_SPEC.get("label", "overall survival")) if SURVIVAL_SPEC else "overall survival"
N_PERM = 2000
RNG = np.random.default_rng(0)


def _schema_unit_columns():
    try:
        import tomllib
        with open(cfg.REPO / "config" / "harmonise.toml", "rb") as fh:
            spec = tomllib.load(fh)
    except OSError:
        spec = {}
    obs = spec.get("obs", [])
    donor = [c for c in obs if c not in ("dataset", "sample", "author_cell_type")]
    return list(dict.fromkeys(donor + ["enrichment"] + list(spec.get("donor_extras", []))))


UNIT_COLUMNS = list(TESTS.get("unit_columns", []) or _schema_unit_columns())


def sign_of(direction):
    return 1 if direction in UP else -1 if direction in DOWN else 0


def fname(cls):
    return cls.replace(" ", "_").replace("(", "").replace(")", "")


def classify_outcome(z, p, expected, alpha=0.05):
    if not np.isfinite(z) or not np.isfinite(p):
        return "not_testable"
    if expected == 0:
        return "reproduced" if p < alpha else "not_reproduced"
    s = np.sign(z) * expected
    if p < alpha:
        return "reproduced" if s > 0 else "contradicted"
    return "direction_only" if s > 0 else "not_reproduced"


def stouffer(zs, ns):
    zs, w = np.asarray(zs, float), np.sqrt(np.asarray(ns, float))
    ok = np.isfinite(zs)
    if not ok.any():
        return np.nan, np.nan
    z = (w[ok] * zs[ok]).sum() / np.sqrt((w[ok] ** 2).sum())
    return z, 2 * stats.norm.sf(abs(z))


def gene_index(universe):
    """Upper-case symbol -> symbol, built once per gene universe for map_gene."""
    return {g.upper(): g for g in universe}


def map_gene(g, up):
    """One symbol (or its alias / renamed form) to its spelling in the universe `up` (gene_index), else None."""
    g0 = str(g).strip()
    for cand in (g0, ALIASES.get(g0.upper(), g0), g0.replace("MARCH", "MARCHF") if g0.startswith("MARCH") else g0,
                 g0.replace("SEPT", "SEPTIN") if g0.startswith("SEPT") and not g0.startswith("SEPTIN") else g0):
        if cand.upper() in up:
            return up[cand.upper()]
    return None


def map_genes(genes, universe):
    up = gene_index(universe)
    out = [m for m in (map_gene(g, up) for g in genes) if m is not None]
    return list(dict.fromkeys(out))


@lru_cache(maxsize=256)
def de_table(dataset, region, cls, contrast):
    f = DE / dataset / "de" / f"{region}__{fname(cls)}__{contrast}.tsv.gz"
    if not f.exists():
        return None
    t = pd.read_csv(f, sep="\t").set_index("gene")
    t["z"] = np.sign(t.logFC) * stats.norm.isf(np.clip(t.p, 1e-300, 1) / 2)
    return t


@lru_cache(maxsize=64)
def de_log(dataset):
    f = DE / dataset / "de_log.tsv"
    return pd.read_csv(f, sep="\t") if f.exists() and f.stat().st_size > 0 else pd.DataFrame()  # empty: no fits


def gene_set_test(t, genes_dir):
    """genes_dir: dict gene -> expected sign (+1/-1/0). Returns dict of statistics on one DE table."""
    g = [x for x in genes_dir if x in t.index]
    if not g:
        return None
    e = np.array([genes_dir[x] for x in g], float)
    e_eff = np.where(e == 0, 1.0, e)  # no expected direction: test for up
    z = t.loc[g, "z"].values * e_eff
    obs = z.mean()
    if len(g) == 1:
        zz = t.loc[g[0], "z"] * e_eff[0]
        return {"n_genes": 1, "z": zz, "p": float(t.loc[g[0], "padj"]), "concordance": float(zz > 0),
                "frac_sig_concordant": float((t.loc[g[0], "padj"] < 0.05) and zz > 0),
                "effect": float(t.loc[g[0], "logFC"] * e_eff[0]), "test": "single gene (FDR)"}
    allz = t.z.values
    null = np.array([allz[RNG.choice(len(allz), len(g), replace=False)].mean() for _ in range(N_PERM)])
    # random sets ignore the signs, so compare |set mean| with a sign-symmetric null
    zz = (obs - null.mean()) / null.std(ddof=1)
    p = 2 * stats.norm.sf(abs(zz))
    sig = t.loc[g, "padj"].values < 0.05
    return {"n_genes": len(g), "z": zz, "p": p, "concordance": float((z > 0).mean()),
            "frac_sig_concordant": float((sig & (z > 0)).mean()), "effect": float(np.median(t.loc[g, "logFC"].values * e_eff)),
            "test": "competitive set test (random sets)"}


@lru_cache(maxsize=32)
def cell_obs(dataset):
    import anndata as ad
    obs = ad.read_h5ad(H / f"{dataset}.h5ad", backed="r").obs
    cols = [c for c in UNIT_COLUMNS if c in obs]
    o = obs[cols].copy()
    if "enrichment" in o:
        o = o[~o.enrichment.astype(str).str.lower().eq("sorted")]
    return o


def unit_meta(dataset):
    o = cell_obs(dataset)
    o = o.assign(unit=o.donor.astype(str) + "|" + o.region.astype(str))
    meta = o.drop(columns=["cell_class"]).groupby("unit", observed=True).first()
    return meta.join(unit_groups(meta))


def composition_test(dataset, regions, classes, contrast, expected, units=None, meta=None):
    """CLR of each class per unit, case vs reference (Mann-Whitney) or with the stage (Spearman); `units`: only these;
    `meta`: a unit table to use instead of the dataset's (the shuffled-label calibration passes one)."""
    o = cell_obs(dataset)
    o = o.assign(unit=o.donor.astype(str) + "|" + o.region.astype(str))
    meta = unit_meta(dataset) if meta is None else meta
    if units is not None:
        meta = meta[meta.index.isin(units)]
    counts = pd.crosstab(o.unit, o.cell_class.astype(str))
    prop = (counts + 0.5).div((counts + 0.5).sum(1), axis=0)
    clr = np.log(prop).sub(np.log(prop).mean(1), axis=0)
    rows = []
    for reg in regions:
        for cls in classes:
            if cls not in clr:
                continue
            u = meta.index[meta.region.astype(str).eq(reg)]
            if SURVIVAL_CONTRAST and contrast == SURVIVAL_CONTRAST:
                sv = survival_values(meta.loc[u], SURVIVAL_SPEC)
                if sv is None or len(sv) < SURVIVAL_MIN_DONORS or sv.event.sum() < SURVIVAL_MIN_EVENTS:
                    continue
                z, p, n_ev, n = cox_score_test(sv.time, sv.event, clr.loc[sv.index, cls])
                if not np.isfinite(z):
                    continue
                rows.append({"region": reg, "cell_class": cls, "z": z, "p": p, "effect": z,
                             "n_case": n, "n_ref": 0})
                continue
            if contrast == STAGE_CONTRAST:
                b = stage_value(meta.loc[u]).dropna()
                if len(b) < 6 or b.nunique() < 3:
                    continue
                rho, p = stats.spearmanr(clr.loc[b.index, cls], b)
                rows.append({"region": reg, "cell_class": cls, "z": np.sign(rho) * stats.norm.isf(p / 2), "p": p,
                             "effect": rho, "n_case": len(b), "n_ref": 0})
                continue
            g = meta.loc[u, contrast] if contrast in meta else pd.Series("", index=u)
            a, r = clr.loc[g.index[g.eq("case")], cls], clr.loc[g.index[g.eq("ref")], cls]
            if len(a) < 3 or len(r) < 3:
                continue
            p = stats.mannwhitneyu(a, r, alternative="two-sided").pvalue
            d = a.mean() - r.mean()
            rows.append({"region": reg, "cell_class": cls, "z": np.sign(d) * stats.norm.isf(p / 2), "p": p,
                         "effect": d, "n_case": len(a), "n_ref": len(r),
                         "prop_case": float(prop.loc[a.index, cls].mean()), "prop_ref": float(prop.loc[r.index, cls].mean())})
    return pd.DataFrame(rows)


# claims/state_labels.tsv, one row per claim x dataset whose nuclei carry the claim's state as an author label (0.9.0:
# dataset "*" applies the row to every dataset whose label column has any of the labels, e.g. label_column cell_class
# and labels "Endothelial;Pericytes" for a claim about a merged class; a dataset's own row wins over "*"):
#   claim_id, dataset, label_column (obs column), labels (";"-separated; their nuclei are pooled), within (";"-separated
#   cell classes forming the denominator; empty: all nuclei of the unit), measure (numeric unit column for a continuous
#   contrast; empty: the stage), other_datasets (empty: datasets without the labels keep their usual test; "none": they
#   cannot test the claim, e.g. a share said unchanged while the state's genes change), note
STATE_LABELS_FILE = ROOT / "claims" / "state_labels.tsv"
STATE_LABEL_COLUMNS = ["claim_id", "dataset", "label_column", "labels", "within", "measure", "other_datasets", "note"]
MIN_LABEL_CELLS = 20


@lru_cache(maxsize=1)
def state_labels():
    if not STATE_LABELS_FILE.exists():
        return pd.DataFrame(columns=STATE_LABEL_COLUMNS, dtype=str)
    t = pd.read_csv(STATE_LABELS_FILE, sep="\t", dtype=str, comment="#").fillna("")
    return t.reindex(columns=STATE_LABEL_COLUMNS, fill_value="")


@lru_cache(maxsize=16)
def label_obs(dataset, column):
    """Unit columns, cell class and one author-label column per nucleus. As in the pseudobulk, sorted nuclei count for
    the sorted classes ([harmonise] sorted_classes) and unsorted nuclei for every other class."""
    import anndata as ad
    from oktopy.harmonise import SORTED_CLASSES
    obs = ad.read_h5ad(H / f"{dataset}.h5ad", backed="r").obs
    o = obs[[c for c in UNIT_COLUMNS if c in obs and c != column] + [column]].copy()
    if "enrichment" in o:
        srt = o.enrichment.astype(str).str.lower().eq("sorted").values
        o = o[np.where(o.cell_class.astype(str).isin(SORTED_CLASSES).values, srt, ~srt)]
    return o


def labels_present(dataset, column, labels):
    """Whether the dataset's nuclei carry any of the labels in `column` (for claims/state_labels.tsv rows with dataset
    "*"; e.g. column cell_class and labels "Endothelial;Pericytes" for a merged class)."""
    want = [x.strip() for x in str(labels).split(";") if x.strip()]
    try:
        o = label_obs(dataset, column)
    except (KeyError, FileNotFoundError, OSError):
        return False
    return bool(column in o and o[column].astype(str).isin(want).any())


def label_composition_test(dataset, regions, spec, contrast):
    """Share of the claim's author labels among the nuclei of `within`, per unit (log odds, 0.5 added to both counts;
    units with >= MIN_LABEL_CELLS nuclei): case vs reference (Mann-Whitney) or with the stage or `measure` (Spearman).
    Raw sign, like composition_clr."""
    o = label_obs(dataset, spec.label_column)
    within = [c.strip() for c in str(spec.within).split(";") if c.strip()]
    labels = [x.strip() for x in str(spec.labels).split(";") if x.strip()]
    return share_from_labels(o, spec.label_column, labels, within, spec.measure, regions, contrast)


def share_from_labels(o, column, labels, within, measure, regions, contrast,
                      names=("author-label share ~ {m} (Spearman)", "author-label share (Mann-Whitney)")):
    """The share test of `label_composition_test` on a cell table `o` (unit columns, cell_class and `column`): share of
    `labels` among the cells of the classes `within` (empty: all cells). Also used for subpopulation states
    (oktopy.states). `names`: the test descriptions (Spearman, with {m} for the measure; Mann-Whitney)."""
    if within:
        o = o[o.cell_class.astype(str).isin(within)]
    unit = (o.donor.astype(str) + "|" + o.region.astype(str)).values
    hit = pd.Series(o[column].astype(str).isin(labels).values, index=unit)
    n, k = hit.groupby(level=0).size(), hit.groupby(level=0).sum()
    n = n[n >= MIN_LABEL_CELLS]
    k = k[n.index]
    share = np.log((k + 0.5) / (n - k + 0.5))
    meta = o.drop(columns=["cell_class", column]).assign(unit=unit).groupby("unit", observed=True).first()
    meta = meta.loc[n.index]
    meta = meta.join(unit_groups(meta))
    cls = ";".join(within) or "ALL"
    rows = []
    for reg in regions:
        u = meta.index[meta.region.astype(str).eq(reg)]
        if contrast == STAGE_CONTRAST:
            if measure and measure not in meta:  # the dataset lacks the measure
                continue
            b = (pd.to_numeric(meta.loc[u, measure], errors="coerce") if measure else
                 stage_value(meta.loc[u])).dropna()
            if len(b) < 6 or b.nunique() < 3:
                continue
            rho, p = stats.spearmanr(share[b.index], b)
            if not np.isfinite(p):
                continue
            rows.append({"region": reg, "cell_class": cls, "z": np.sign(rho) * stats.norm.isf(max(p, 1e-300) / 2),
                         "p": p, "effect": rho, "n_case": len(b), "n_ref": 0,
                         "test": names[0].format(m=measure or STAGE_LABEL)})
            continue
        g = meta.loc[u, contrast] if contrast in meta else pd.Series("", index=u)
        a, r = share[g.index[g.eq("case")]], share[g.index[g.eq("ref")]]
        if len(a) < 3 or len(r) < 3:
            continue
        p = stats.mannwhitneyu(a, r, alternative="two-sided").pvalue
        d = a.mean() - r.mean()
        rows.append({"region": reg, "cell_class": cls, "z": np.sign(d) * stats.norm.isf(max(p, 1e-300) / 2), "p": p,
                     "effect": d, "n_case": len(a), "n_ref": len(r), "test": names[1],
                     "prop_case": float((k / n)[a.index].mean()), "prop_ref": float((k / n)[r.index].mean())})
    return pd.DataFrame(rows)


# [tests] min_score_genes: the smallest gene set tested with the donor score (self-contained, donors as units); sets
# smaller than this but of 2+ genes use the competitive random-gene test. Default 2 since phase 7a (2026-11-19): under
# shuffled case/control labels the competitive test gave p < 0.05 in 10-16% of 2-4-gene tests (23 datasets, two fields),
# the donor score about 5%. Releases before then used 5.
MIN_SCORE_GENES = int(TESTS.get("min_score_genes", 2))


@lru_cache(maxsize=64)
def unit_table(dataset):
    f = DE / dataset / "input" / "units.tsv"
    return pd.read_csv(f, sep="\t", dtype=str).set_index("unit") if f.exists() else None


@lru_cache(maxsize=32)
def unit_logcpm_z(dataset, region, cls):
    """Pseudobulk log2(CPM+1) of one region x class, z-scored per gene across units (genes x units)."""
    f = DE / dataset / "input" / f"{region}__{fname(cls)}.csv.gz"
    if not f.exists():
        return None
    x = pd.read_csv(f, index_col=0)
    lc = np.log2(x.div(x.sum(0), axis=1) * 1e6 + 1)
    return lc.sub(lc.mean(1), axis=0).div(lc.std(1).replace(0, np.nan), axis=0).dropna()


@lru_cache(maxsize=32)
def unit_logcpm(dataset, region, cls):
    """Pseudobulk log2(CPM+1) of one region x class (genes x units), or None."""
    f = DE / dataset / "input" / f"{region}__{fname(cls)}.csv.gz"
    if not f.exists():
        return None
    x = pd.read_csv(f, index_col=0)
    return np.log2(x.div(x.sum(0), axis=1) * 1e6 + 1)


def input_classes(dataset, region):
    """Cell classes with a pseudobulk input file in one region (file names, as fname writes them)."""
    pre = f"{region}__"
    return sorted(f.name[len(pre):-len(".csv.gz")] for f in (DE / dataset / "input").glob(f"{pre}*.csv.gz"))


def _units_of(dataset, regions, contrast):
    """(n_case, n_ref) of a contrast from the DE log: the largest over the regions' classes (for weights)."""
    lg = de_log(dataset)
    n = lg[lg.region.isin(regions) & lg.contrast.eq(contrast)]
    if not len(n):
        return np.nan, np.nan
    return float(n.n_case.max()), float(pd.to_numeric(n.n_ref, errors="coerce").max())


def donor_score_test(dataset, region, cls, contrast, genes_dir, ut=None):
    """Self-contained set test with donors as the unit: per-unit score = mean over the set's genes of
    (expected sign x z-scored log CPM); case vs reference by Mann-Whitney (or Spearman with the stage).
    Positive z = as claimed. Respects between-gene correlation, unlike gene-permutation set tests.
    `ut`: a unit table to use instead of the dataset's (the shuffled-label calibration passes one)."""
    zt, ut = unit_logcpm_z(dataset, region, cls), (unit_table(dataset) if ut is None else ut)
    if zt is None or ut is None:
        return None
    hit, up = {}, gene_index(zt.index)
    for g, sgn in genes_dir.items():
        m = map_gene(g, up)
        if m is not None:
            hit[m] = sgn if sgn != 0 else 1
    survival = bool(SURVIVAL_CONTRAST) and contrast == SURVIVAL_CONTRAST
    # one gene is enough for survival: a Cox test on one gene's expression is well calibrated, and survival has no
    # competitive single-gene fallback (the MIN_SCORE_GENES floor exists because that fallback was liberal)
    if len(hit) < (1 if survival else MIN_SCORE_GENES):
        return None
    score = zt.loc[list(hit)].mul(pd.Series(hit), axis=0).mean(0)
    if survival:
        sv = survival_values(ut.loc[score.index], SURVIVAL_SPEC)
        if sv is None or len(sv) < SURVIVAL_MIN_DONORS or sv.event.sum() < SURVIVAL_MIN_EVENTS:
            return None
        z, p, n_ev, n = cox_score_test(sv.time, sv.event, score.loc[sv.index])
        if not np.isfinite(z):
            return None
        return {"z": z, "p": p, "effect": z, "n_case": n, "n_ref": 0, "n_genes": len(hit),
                "test": f"donor score ~ {SURVIVAL_LABEL} (Cox score test, {n_ev} events; + = longer survival)"}
    if contrast == STAGE_CONTRAST:
        b = stage_value(ut.loc[score.index]).dropna()
        if len(b) < 6 or b.nunique() < 3:
            return None
        rho, p = stats.spearmanr(score.loc[b.index], b)
        return {"z": np.sign(rho) * stats.norm.isf(max(p, 1e-300) / 2), "p": p, "effect": rho, "n_case": len(b),
                "n_ref": 0, "n_genes": len(hit), "test": f"donor score ~ {STAGE_LABEL} (Spearman)"}
    if contrast not in ut:
        return None
    g = ut.loc[score.index, contrast].fillna("")
    a, r = score[g.eq("case").values], score[g.eq("ref").values]
    if len(a) < 3 or len(r) < 3:
        return None
    p = stats.mannwhitneyu(a, r, alternative="two-sided").pvalue
    d = a.mean() - r.mean()
    return {"z": np.sign(d) * stats.norm.isf(max(p, 1e-300) / 2), "p": p, "effect": d, "n_case": len(a),
            "n_ref": len(r), "n_genes": len(hit), "test": "donor signature score (Mann-Whitney)"}


def gene_level_test(dataset, regions, classes, contrast, genes_dir):
    """Per region x class: donor-level signature-score test for sets of >= MIN_SCORE_GENES genes (primary);
    edgeR FDR for single genes; the gene-permutation set test only for sets below MIN_SCORE_GENES (none by default).
    Concordance and share of genes significant in the claimed direction are always reported from the edgeR table.

    Survival ([tests] survival, 0.13.0): no edgeR fit exists for it (it is not a group contrast), so the claim goes
    straight to the donor score's Cox test. Before 0.13.0 the missing fit skipped every gene-based survival claim."""
    if SURVIVAL_CONTRAST and contrast == SURVIVAL_CONTRAST:
        return _survival_gene_test(dataset, regions, classes, contrast, genes_dir)
    rows = []
    for reg in regions:
        for cls in classes:
            t = de_table(dataset, reg, cls, contrast)
            if t is None:
                continue
            mapped, up = {}, gene_index(t.index)
            for g, sgn in genes_dir.items():  # map gene by gene so each keeps its own expected sign
                m = map_gene(g, up)
                if m is not None:
                    mapped[m] = sgn
            r = gene_set_test(t, mapped)
            if r is None:
                continue
            ds = donor_score_test(dataset, reg, cls, contrast, mapped) if len(mapped) >= MIN_SCORE_GENES else None
            if ds is not None:
                r.update({k: ds[k] for k in ["z", "p", "effect", "test"]})
                r.update({k: ds[k] for k in ("d_native", "se_native") if k in ds})  # a test with its own effect size
                r["n_case"], r["n_ref"] = ds["n_case"], ds["n_ref"]
            else:
                lg = de_log(dataset)
                n = lg[(lg.region == reg) & (lg.cell_class == cls) & (lg.contrast == contrast)]
                r["n_case"] = int(n.n_case.iloc[0]) if len(n) else np.nan
                r["n_ref"] = int(n.n_ref.iloc[0]) if len(n) and pd.notna(n.n_ref.iloc[0]) else 0
            r.update({"region": reg, "cell_class": cls})
            rows.append(r)
    return pd.DataFrame(rows)


def gene_level_by_class(dataset, regions, classes, contrast, sig, claim_sign, per_class=None):
    """gene_level_test with one gene -> sign map for every class, or (per_class, default PER_CLASS) one map per class
    from the signature rows that name it; rows naming no class (or "All") go to every class."""
    per_class = PER_CLASS if per_class is None else per_class
    named = sig.get("cell_type", pd.Series("", index=sig.index)).fillna("").astype(str).str.split(";").map(
        lambda xs: {x.strip() for x in xs if x.strip() and x.strip() != "All"})
    if not per_class or "ALL" in classes or not named.map(bool).any():
        return gene_level_test(dataset, regions, classes, contrast, expected_signs(sig, claim_sign))
    parts = []
    for cls in classes:
        rows = sig[named.map(lambda c: not c or cls in c)]
        if len(rows):
            parts.append(gene_level_test(dataset, regions, [cls], contrast, expected_signs(rows, claim_sign)))
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()


def _survival_gene_test(dataset, regions, classes, contrast, genes_dir):
    """gene_level_test for the survival contrast: the donor score's Cox test per region x class (no edgeR table)."""
    rows = []
    for reg in regions:
        for cls in classes:
            ds = donor_score_test(dataset, reg, cls, contrast, genes_dir)
            if ds is not None:
                rows.append({**{k: ds[k] for k in ("z", "p", "effect", "test", "n_case", "n_ref", "n_genes")},
                             "region": reg, "cell_class": cls})
    return pd.DataFrame(rows)


def expected_signs(sig, claim_sign):
    out = {}
    for g, k in zip(sig.gene, sig.kind):
        out[g] = 1 if k == "de_up" else -1 if k == "de_down" else claim_sign
    return out


def summarise(df, expected, label, extra=None):
    base = {"template_used": label, **(extra or {})}
    if df is None or df.empty:
        return {**base, "outcome": "not_testable", "note": "no region/class/contrast with enough units or genes"}
    n = df.n_case.fillna(0) + df.n_ref.fillna(0)
    if len(df) == 1:
        z, p = float(df.z.iloc[0]), float(df.p.iloc[0])
    else:
        z, p = stouffer(df.z, n)
    out = {**base, "z": z, "p": p, "effect": float(np.nanmedian(df.effect)), "n_tests": len(df),
           "set_test": ";".join(sorted(df.test.dropna().unique())) if "test" in df else "",
           "regions_tested": ";".join(sorted(df.region.astype(str).unique())),
           "classes_tested": ";".join(sorted(df.cell_class.astype(str).unique())),
           "n_case": int(df.n_case.max()) if df.n_case.notna().any() else 0,
           "n_ref": int(df.n_ref.max()) if df.n_ref.notna().any() else 0}
    for c in ["n_genes", "concordance", "frac_sig_concordant", "prop_case", "prop_ref"]:
        if c in df:
            out[c] = float(np.nanmean(df[c]))
    if "d_native" in df and df.d_native.notna().any():
        # a test with its own effect size: unit-weighted means across regions and classes. The standard error is not
        # pooled, because the regions and classes share donors (as rating.to_smd treats combined tests)
        ok = df.d_native.notna() & df.se_native.notna()
        w = n[ok].clip(lower=1)
        out["d_native"] = float(np.average(df.d_native[ok], weights=w))
        out["se_native"] = float(np.average(df.se_native[ok], weights=w))
    out["outcome"] = classify_outcome(z, p, expected)
    return out


MAX_STATE_CELLS = 30_000
N_RANDOM_SETS = 200


@lru_cache(maxsize=8)
def class_cells(dataset, regions, classes):
    """Log-normalised expression of up to MAX_STATE_CELLS unsorted nuclei of the given classes/regions (tuples)."""
    import anndata as ad
    import scanpy as sc
    a = ad.read_h5ad(H / f"{dataset}.h5ad", backed="r")
    obs = a.obs
    m = obs.region.astype(str).isin(regions).values
    if "ALL" not in classes:
        m &= obs.cell_class.astype(str).isin(classes).values
    if "enrichment" in obs:
        m &= ~obs.enrichment.astype(str).str.lower().eq("sorted").values
    idx = np.where(m)[0]
    if len(idx) > MAX_STATE_CELLS:
        idx = np.sort(RNG.choice(idx, MAX_STATE_CELLS, replace=False))
    if len(idx) < 200:
        return None
    b = a[idx].to_memory()
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    return b


@lru_cache(maxsize=32)
def class_specificity(dataset):
    f = RES / "gwas" / "sets" / f"{dataset}.spec.tsv.gz"
    return pd.read_csv(f, sep="\t", index_col=0) if f.exists() else None


def state_existence_test(dataset, regions, classes, genes, max_genes=50, cells=None, rng=None):
    """Do the state's markers co-vary within the cell class beyond random genes matched for mean expression AND
    specificity to the parent class, after removing each gene's dependence on nuclear library size? And do the
    high-scoring nuclei come from many donors? (Depth and lineage genes alone cannot make a state pass.)
    `cells`: log-normalised cells to use instead of class_cells (oktopy.designs passes one group's cells); `rng`: a
    random stream instead of the shared one (so such a test does not shift the draws of the tests after it)."""
    rng = RNG if rng is None else rng
    b = class_cells(dataset, tuple(regions), tuple(classes)) if cells is None else cells
    if b is None:
        return None
    X = b.X.tocsc() if hasattr(b.X, "tocsc") else b.X
    names = np.asarray(b.var_names)
    pos = {g: i for i, g in enumerate(names)}
    mean = np.asarray(X.mean(0)).ravel()
    det = np.asarray((X > 0).mean(0)).ravel()
    sel = [g for g in map_genes(genes, names) if det[pos[g]] >= 0.01][:max_genes]
    gi = [pos[g] for g in sel]
    if len(gi) < 3:
        return None
    depth = np.log1p(np.asarray(b.obs["total_counts"] if "total_counts" in b.obs else X.sum(1)).ravel().astype(float))
    depth = (depth - depth.mean()) / (depth.std() + 1e-9)

    def resid(ix):
        M = X[:, ix].toarray() if hasattr(X, "toarray") else np.asarray(X[:, ix])
        M = M - M.mean(0)
        return M - np.outer(depth, depth @ M / len(depth))

    def coherence(ix):
        C = np.corrcoef(resid(ix), rowvar=False)
        return np.nanmean(C[np.triu_indices(len(ix), 1)])

    spec = class_specificity(dataset)
    cls = [c for c in classes if c != "ALL"]
    sp = np.zeros(len(names))
    if spec is not None and cls and all(c in spec.columns for c in cls):
        sp = spec.reindex(names)[cls].max(1).fillna(0).values
    eb = pd.qcut(pd.Series(mean).rank(method="first"), 10, labels=False).values
    sb = pd.qcut(pd.Series(sp).rank(method="first"), 5, labels=False).values if sp.any() else np.zeros(len(names), int)
    key = eb * 10 + sb
    ok = det >= 0.01
    pools = {k: np.where((key == k) & ok)[0] for k in np.unique(key)}
    obs_c = coherence(gi)
    null = np.array([coherence([int(rng.choice(pools[key[i]])) if len(pools[key[i]]) else i for i in gi])
                     for _ in range(N_RANDOM_SETS)])
    z = (obs_c - null.mean()) / null.std(ddof=1)
    p = (np.sum(null >= obs_c) + 1) / (len(null) + 1)
    R = resid(gi)
    score = (R / (R.std(0) + 1e-9)).mean(1)
    # discreteness: share of nuclei above the 99th percentile of scores from random matched sets (expected 1%)
    null_scores = []
    for _ in range(20):
        Rn = resid([int(rng.choice(pools[key[i]])) if len(pools[key[i]]) else i for i in gi])
        null_scores.append((Rn / (Rn.std(0) + 1e-9)).mean(1))
    thr = np.quantile(np.concatenate(null_scores), 0.99)
    tail_ratio = float((score > thr).mean() / 0.01)
    top = score >= np.quantile(score, 0.9)
    share = pd.Series(top).groupby(b.obs.donor.astype(str).values).mean()
    spread = float((share >= 0.02).mean())
    return {"region": ";".join(regions), "cell_class": ";".join(classes), "z": z, "p": p, "effect": obs_c - null.mean(),
            "n_genes": len(gi), "donor_spread": spread, "tail_ratio": tail_ratio, "n_case": int(len(share)), "n_ref": 0,
            "test": "state co-expression and high-score tail vs expression+specificity-matched random genes, depth-adjusted"}


def concordance_test(dataset, regions, classes, c1, c2):
    """Spearman correlation of the fold changes of two contrasts, per region x class (a [tests] concordance code)."""
    rows = []
    for reg in regions:
        for cls in classes:
            t1, t2 = de_table(dataset, reg, cls, c1), de_table(dataset, reg, cls, c2)
            if t1 is None or t2 is None:
                continue
            g = t1.index.intersection(t2.index)
            if len(g) < 100:
                continue
            rho, p = stats.spearmanr(t1.loc[g, "logFC"], t2.loc[g, "logFC"])
            rows.append({"region": reg, "cell_class": cls, "z": np.sign(rho) * stats.norm.isf(max(p, 1e-300) / 2),
                         "p": p, "effect": rho, "n_case": len(g), "n_ref": 0})
    return pd.DataFrame(rows)


def genetic_hook():
    """The field's test of genetic_enrichment claims ([tests] genetic_test = "module:function"), or None."""
    spec = str(TESTS.get("genetic_test", "")).strip()
    if not spec:
        return None
    mod, fn = spec.split(":")
    sys.path.insert(0, str(cfg.REPO / "src"))
    return getattr(importlib.import_module(mod), fn)


def genetic_test(ctx, dataset, statement, modality, cell_state):
    fn = genetic_hook()
    if fn is None:
        return [{"template_used": "genetic_enrichment", "outcome": "not_testable",
                 "note": "no genetic test for this field ([tests] genetic_test in config/project.toml)"}]
    return fn(ctx, dataset, statement, modality, cell_state)


# claims/sex_claims.tsv, one row per claim with the contrast "sex" ([tests] sex in config/project.toml):
#   claim_id, sex (female / male: the sex the claim says shows the effect; both: tested in each sex, reported as the
#   sex that tests the claim hardest, `both_sexes`),
#   measure (composition: cell-class share, [tests] sex contrast, within each sex; pathology_shift: the mean correlation
#   of genes with a pathology measure, within the sex; not_testable: `note` says why), column (numeric unit column of
#   the pathology measure; empty: the stage), note
SEX = TESTS.get("sex", {})
SEX_CLAIMS_FILE = ROOT / "claims" / "sex_claims.tsv"
SEX_CLAIM_COLUMNS = ["claim_id", "sex", "measure", "column", "note"]
N_SHIFT_PERM = 500


@lru_cache(maxsize=1)
def sex_claims():
    if not SEX_CLAIMS_FILE.exists():
        return pd.DataFrame(columns=SEX_CLAIM_COLUMNS, dtype=str)
    t = pd.read_csv(SEX_CLAIMS_FILE, sep="\t", dtype=str, comment="#").fillna("")
    return t.reindex(columns=SEX_CLAIM_COLUMNS, fill_value="").set_index("claim_id")


def sex_of(values):
    """female / male from the dataset's coding (first letter: f / m; anything else: missing)."""
    return pd.Series(values).astype(str).str.strip().str.lower().str[0].map({"f": "female", "m": "male"}).values


def pathology_shift_test(dataset, regions, classes, units, column):
    """Global shift of gene-trait correlations: per region x class, the Spearman correlation of every gene's log CPM
    with the pathology measure across `units`, averaged over genes; null from N_SHIFT_PERM permutations of the measure
    across units (donors stay the unit, gene-gene correlation is kept). Raw sign: positive = genes go up with
    pathology."""
    ut = unit_table(dataset)
    if ut is None or (column and column not in ut):  # the dataset lacks the measure
        return pd.DataFrame()
    rng = np.random.default_rng(0)  # own stream: other tests keep their random draws
    rows = []
    for reg in regions:
        for cls in classes:
            zt = unit_logcpm_z(dataset, reg, cls)
            if zt is None or ut is None:
                continue
            u = [x for x in zt.columns if x in set(units) and x in ut.index]
            b = (pd.to_numeric(ut.loc[u, column], errors="coerce") if column else stage_value(ut.loc[u])).dropna()
            if len(b) < 8 or b.nunique() < 3:
                continue
            X = zt[b.index].rank(axis=1).values
            X = X - X.mean(1, keepdims=True)
            X = X / (np.linalg.norm(X, axis=1, keepdims=True) + 1e-12)

            def mean_rho(v):
                r = stats.rankdata(v)
                r = r - r.mean()
                return float((X @ (r / np.linalg.norm(r))).mean())

            obs = mean_rho(b.values)
            null = np.array([mean_rho(rng.permutation(b.values)) for _ in range(N_SHIFT_PERM)])
            z = (obs - null.mean()) / null.std(ddof=1)
            p = (np.sum(np.abs(null - null.mean()) >= abs(obs - null.mean())) + 1) / (N_SHIFT_PERM + 1)
            rows.append({"region": reg, "cell_class": cls, "z": z, "p": p, "effect": obs, "n_case": len(b), "n_ref": 0,
                         "n_genes": X.shape[0], "test": "mean gene-trait Spearman correlation vs permuted units"})
    return pd.DataFrame(rows)


def sex_test(ctx, dataset, regions, classes, exp):
    """A claim with the contrast "sex": its test within the sex it names (the other sex reported alongside), or within
    each sex for `both`, reported as one result (`both_sexes`)."""
    cid = str(getattr(ctx, "claim_id", ""))
    if cid not in sex_claims().index:
        return [{"template_used": ctx.test_template, "outcome": "not_testable",
                 "note": "sex claim without a curated test (claims/sex_claims.tsv)"}]
    spec = sex_claims().loc[cid]
    if spec.measure == "not_testable":
        return [{"template_used": ctx.test_template, "outcome": "not_testable", "note": spec.note}]
    meta = unit_meta(dataset) if spec.measure == "composition" else unit_table(dataset)
    col = str(SEX.get("column", "sex"))
    if meta is None or col not in meta:
        return [{"template_used": ctx.test_template, "outcome": "not_testable", "note": "no sex in the unit metadata"}]
    sexes = pd.Series(sex_of(meta[col].values), index=meta.index)
    classes = [c for c in classes if c != "ALL"] or classes

    def one(sex):
        units = sexes.index[sexes.eq(sex)]
        if spec.measure == "composition":
            df = composition_test(dataset, regions, classes, str(SEX.get("contrast", "")), exp, units=units)
            return summarise(df, exp, "composition_clr_sex", {"variant": sex})
        df = pathology_shift_test(dataset, regions, classes, units, spec.column)
        return summarise(df, exp, "sex_pathology_shift",
                         {"variant": sex, "measure": spec.column or STAGE_LABEL})

    if spec.sex == "both":
        null = str(getattr(ctx, "null_claim", False)).lower() == "true"
        return [both_sexes({s: one(s) for s in ("female", "male")}, null)]
    res, other = one(spec.sex), one("male" if spec.sex == "female" else "female")
    res["other_sex_z"], res["other_sex_p"] = other.get("z", np.nan), other.get("p", np.nan)
    return [res]


def both_sexes(rows, null):
    """One result for a claim about both sexes (the rating keeps one row per claim x dataset): the claim must hold in
    each sex, so the row is the sex that tests it hardest. A no-difference claim: the sex with the larger change, its p
    doubled for the two tests; other claims: the sex with the weaker support. The other sex is reported alongside."""
    ok = [s for s, r in rows.items() if r.get("outcome") != "not_testable" and pd.notna(r.get("p"))]
    if not ok:
        return {**rows["female"], "variant": "both"}
    rank = {"contradicted": 0, "not_reproduced": 1, "direction_only": 2, "reproduced": 3}
    pick = (min(ok, key=lambda s: rows[s]["p"]) if null
            else min(ok, key=lambda s: (rank.get(rows[s]["outcome"], 1), -rows[s]["p"])))
    other = "male" if pick == "female" else "female"
    res = {**rows[pick], "variant": "both", "other_sex_z": rows[other].get("z", np.nan),
           "other_sex_p": rows[other].get("p", np.nan)}
    note = f"both sexes: {pick} shown"
    if null and len(ok) == 2:
        res["p"] = min(1.0, 2 * float(res["p"]))
        res["z"] = float(np.sign(res["z"]) * stats.norm.isf(res["p"] / 2))
        note += ", p doubled for two tests"
    prev = res.get("note")
    res["note"] = note + (f"; {prev}" if isinstance(prev, str) and prev else "")
    return res


def test_claim(ctx, dataset, sigs, claim=None):
    """Returns a list of result dicts (one per signature variant). `claim`: the claims.yaml row (for GWAS claims).

    "No difference" claims (contexts.null_claim): reproduced if the test is not significant (p >= 0.05), contradicted
    if it is (equivalence-style rule; lenient where data are underpowered, as reported)."""
    if cfg.is_bulk(dataset):
        res = _bulk_test_claim(ctx, dataset, sigs, claim)
    else:
        res = _test_claim(ctx, dataset, sigs, claim)
    if str(getattr(ctx, "null_claim", False)).lower() == "true":
        for r in res:
            if r.get("outcome") not in (None, "not_testable") and pd.notna(r.get("p")):
                r["outcome"] = "reproduced" if r["p"] >= 0.05 else "contradicted"
                r["note"] = (str(r.get("note") or "") + " null claim: equivalence-style rule").strip()
    return res


# [pipeline] bulk: datasets of whole-sample RNA (oktopy.config.is_bulk). A sample holds every cell type of the biopsy,
# so what needs cells is not testable there: shares of cell types, comparisons of cells inside one biopsy, subpopulation
# labels, which cell type changes most, communication between cell types. Gene-based claims are tested on the whole
# sample (class "ALL"); for a claim about named cell types that is a proxy, marked bulk_proxy = "cell type" so the
# rating counts it as indirect evidence. Survival claims reach the Cox score test as in single-cell data.
BULK_NOT_TESTABLE = {
    "composition_donor": "bulk sample: no cell-type composition (one sample per biopsy, no cells to count)",
    "within": "bulk sample: no cells inside the biopsy to compare",
    "labels": "bulk sample: no cells carry the subpopulation labels",
    "landscape": "bulk sample: no per-cell-type DE to rank",
    "communication": "bulk sample: no cell types to pair as sender and receiver",
}


def _bulk_test_claim(ctx, dataset, sigs, claim=None):
    """_test_claim for a bulk dataset: the cell-level tests are not testable, the rest run on the whole sample."""
    cid = str(getattr(ctx, "claim_id", ""))
    tmpl, con = str(ctx.test_template), str(ctx.contrast)

    def nt(key):
        return [{"template_used": tmpl, "outcome": "not_testable", "note": BULK_NOT_TESTABLE[key]}]
    if con == "within":
        return nt("within")
    if tmpl == "composition_donor" and (sigs is None or sigs.empty or not str(ctx.cell_state).strip()):
        return nt("composition_donor")
    if state_labels().claim_id.eq(cid).any():
        return nt("labels")
    if LANDSCAPE_ON:
        from oktopy import landscape
        if cid in landscape.specs():
            return nt("landscape")
    if tmpl == "communication_liana" and (sigs is None or sigs.empty):
        return nt("communication")
    named = [c for c in str(ctx.cell_classes).split(";") if c and c not in ("ALL", "All")]
    if hasattr(ctx, "_replace"):  # a row of contexts.tsv (itertuples)
        whole = ctx._replace(cell_classes="ALL")
    else:
        import copy
        whole = copy.copy(ctx)
        whole.cell_classes = "ALL"
    res = _test_claim(whole, dataset, sigs, claim, cell_level=False)
    if named:
        for r in res:
            if r.get("outcome") not in (None, "not_testable"):
                r["bulk_proxy"] = "cell type"
                r["note"] = (f"bulk sample stands in for {', '.join(named)}"
                             + (f"; {r['note']}" if r.get("note") else ""))
    return res


def _test_claim(ctx, dataset, sigs, claim=None, cell_level=True):
    """cell_level False (bulk datasets): skip the cell-level modules (designs, states), whose tests need cells."""
    if DESIGNS_ON and cell_level:  # [tests] designs: claims listed in claims/design_tests.tsv for this dataset (oktopy.designs)
        from oktopy import designs
        res = designs.design_test(ctx, dataset, sigs)
        if res is not None:
            return res
    regions = [r for r in str(ctx.regions).split(";") if r]
    classes = [c for c in str(ctx.cell_classes).split(";") if c]
    exp = sign_of(ctx.direction)
    con = ctx.contrast
    mine = state_labels()
    mine = mine[mine.claim_id.eq(str(getattr(ctx, "claim_id", "")))]
    lab = mine[mine.dataset.eq(dataset)]
    if not len(lab) and mine.dataset.eq("*").any():  # 0.9.0: "*" = every dataset whose label column has the labels
        star = mine[mine.dataset.eq("*")]
        lab = star[[labels_present(dataset, r.label_column, r.labels) for r in star.itertuples()]]
    if len(lab) and con not in ("within", "sex", "not_available", ""):
        spec = lab.iloc[0]
        df = pd.concat([label_composition_test(dataset, regions, spec, c) for c in con.split("+")], ignore_index=True)
        return [summarise(df, exp, "composition_labels", {"labels": str(spec.labels)[:300]})]
    if len(mine) and not len(lab) and mine.other_datasets.str.strip().eq("none").any():
        return [{"template_used": "composition_labels", "outcome": "not_testable",
                 "note": f"the state's labels exist only in {';'.join(mine.dataset)} (claims/state_labels.tsv)"}]
    if STATES_ON and cell_level:  # [tests] states: claims about a subpopulation (oktopy.states); None = no state, the usual test
        from oktopy import states
        res = states.state_test(ctx, dataset, sigs)
        if res is not None:
            return res
    if LANDSCAPE_ON:
        from oktopy import landscape
        if str(getattr(ctx, "claim_id", "")) in landscape.specs():
            df, lexp = landscape.landscape_test(ctx, dataset, regions, [fname(x) for x in classes], de_table,
                                                lambda d: DE / d / "de", np.random.default_rng(0))
            if df is not None and len(df):
                nc, nr = _units_of(dataset, regions, str(con).split("+")[0])
                df["n_case"], df["n_ref"] = nc, nr
            res = summarise(df, lexp, "de_landscape")
            spec = landscape.specs()[str(ctx.claim_id)]
            res["note"] = (f"metric {spec['metric']}" + (f", claimed {spec['value']}" if spec.get("value") else "")
                           + (f"; {res['note']}" if res.get("note") else ""))
            if (spec["metric"] == "top_class" and res.get("outcome") == "reproduced" and df is not None
                    and "is_top" in df and not bool(df.is_top.any())):
                res["outcome"], res["note"] = "direction_only", res["note"] + "; more DEGs than average, not the most"
            return [res]
    if COMM_ON and con == "within":  # 0.9.0: communication inside one group, claims/communication_within.tsv
        from oktopy import communication
        if str(getattr(ctx, "claim_id", "")) in communication.within_specs():
            stmt = str(getattr(claim, "statement", "")) if claim is not None else ""
            df, how = communication.within_test(ctx, dataset, regions, stmt, unit_logcpm, unit_table,
                                                input_classes, fname)
            if df is None:
                return [{"template_used": "communication_within", "outcome": "not_testable", "note": how}]
            res = summarise(df, exp if exp else 1, "communication_within")
            res["note"] = (how + (f"; {res['note']}" if res.get("note") else "")).strip("; ")
            return [res]
    # a communication claim that names genes keeps its gene test (communication_genes, below)
    if (COMM_ON and ctx.test_template == "communication_liana" and (sigs is None or sigs.empty)
            and con not in ("within", "sex", "not_available", "")):
        from oktopy import communication
        stmt = str(getattr(claim, "statement", "")) if claim is not None else ""
        parts, how = [], ""
        for c in con.split("+"):
            df, how = communication.communication_test(ctx, dataset, regions, [fname(x) for x in classes], c, stmt, unit_logcpm, unit_table,
                                                       STAGE_CONTRAST, stage_value,
                                                       lambda d, r: input_classes(d, r))
            if df is None:
                return [{"template_used": "communication_lr", "outcome": "not_testable", "note": how}]
            parts.append(df)
        res = summarise(pd.concat(parts, ignore_index=True), exp, "communication_lr")
        res["note"] = (how + (f"; {res['note']}" if res.get("note") else "")).strip("; ")
        return [res]
    if con == "sex" and SEX:
        return sex_test(ctx, dataset, regions, classes, exp)
    if ctx.test_template == "genetic_enrichment" and claim is not None:
        return genetic_test(ctx, dataset, str(claim.statement), claim.modality, ctx.cell_state)
    if con in CONCORDANCE:
        (c1, c2), label = CONCORDANCE[con]
        df = concordance_test(dataset, regions, [c for c in classes if c != "ALL"] or ["ALL"], c1, c2)
        return [summarise(df, exp if exp else 1, label)]
    if con == "within" and ctx.test_template in ("state_signature", "geneset_shift", "de_pseudobulk", "composition_donor"):
        if sigs is None or sigs.empty:
            return [{"template_used": "state_existence", "outcome": "not_testable", "note": "no signature genes"}]
        out = []
        for variant, sv in sigs.groupby(sigs.get("variant", pd.Series("both", index=sigs.index)).fillna("both")):
            pick = sv[sv.kind.isin(["state_markers", "named_genes", "de_up"])]
            r = state_existence_test(dataset, regions, [c for c in classes] or ["ALL"], list(pick.gene.unique()))
            if r is None:
                out.append({"template_used": "state_existence", "variant": variant, "outcome": "not_testable",
                            "note": "too few nuclei or marker genes detected"})
                continue
            res = summarise(pd.DataFrame([r]), 1, "state_existence", {"variant": variant})
            res["donor_spread"], res["tail_ratio"] = r["donor_spread"], r["tail_ratio"]
            if res["outcome"] == "reproduced" and r["tail_ratio"] < 2:
                res["outcome"], res["note"] = "direction_only", "coherent programme, no distinct subpopulation"
            elif res["outcome"] == "reproduced" and r["donor_spread"] < 0.5:
                res["outcome"], res["note"] = "direction_only", "distinct but concentrated in few donors"
            out.append(res)
        return out
    if con in ("within", "sex"):
        return [{"template_used": ctx.test_template, "outcome": "not_testable",
                 "note": f"contrast '{con}' with template '{ctx.test_template}' handled in a later pass"}]
    if ctx.test_template == "genetic_enrichment":
        if claim is None:
            return [{"template_used": "gwas_magma", "outcome": "not_testable", "note": "claim text not passed"}]
        return genetic_test(ctx, dataset, str(claim.statement), claim.modality, ctx.cell_state)
    cons = con.split("+")
    if ctx.test_template == "composition_donor" and not str(ctx.cell_state).strip():
        df = pd.concat([composition_test(dataset, regions, classes, c, exp) for c in cons], ignore_index=True)
        return [summarise(df, exp, "composition_clr")]
    if (SHARE_STAGE_ON and ctx.test_template == "pathology_correlation" and (sigs is None or sigs.empty)
            and not str(ctx.cell_state).strip() and classes and "ALL" not in classes and con == STAGE_CONTRAST):
        df = composition_test(dataset, regions, classes, con, exp)
        res = summarise(df, exp, "composition_clr")
        res["note"] = "share along the stage ([tests] share_along_stage)" + (f"; {res['note']}" if res.get("note") else "")
        return [res]
    if ctx.test_template in ("de_pseudobulk", "geneset_shift", "state_signature", "composition_donor",
                             "pathology_correlation", "communication_liana", "trajectory"):
        # communication / trajectory claims with a group contrast: expression-based proxy on their genes
        # (ligands and receptors, or trajectory genes, in the claim's cell types)
        if sigs is None or sigs.empty:
            return [{"template_used": ctx.test_template, "outcome": "not_testable", "note": "no signature genes"}]
        out = []
        for variant, sv in sigs.groupby(sigs.get("variant", pd.Series("both", index=sigs.index)).fillna("both")):
            cls = classes
            if "ALL" in cls or not cls:
                cls = ["ALL"]
            signs = expected_signs(sv, exp)
            df = pd.concat([gene_level_by_class(dataset, regions, cls, c, sv, exp) for c in cons], ignore_index=True)
            # gene z-scores are already multiplied by each gene's expected sign: positive = as claimed
            oriented = 1 if any(v != 0 for v in signs.values()) else 0
            label = {"de_pseudobulk": "de_genes", "geneset_shift": "geneset_shift",
                     "communication_liana": "communication_genes", "trajectory": "trajectory_genes"}.get(
                ctx.test_template, "state_genes_shift")
            out.append(summarise(df, oriented, label, {"variant": variant,
                                                 "signatures": ";".join(sorted(sv.signature_id.unique()))[:400]}))
        return out
    return [{"template_used": ctx.test_template, "outcome": "not_testable",
             "note": f"template '{ctx.test_template}' handled in a later pass"}]


# [tests] match_species = true: a claim is tested only in datasets of its own species. Off by default (every claim in
# every dataset). Claim species: claims/claim_species.tsv (claim_id, species; "any": no restriction), else the
# `species` of the claim's paper in inventory/papers.tsv when it names one species. Dataset species: the `species`
# column of inventory/datasets.tsv (keyed by its `dataset` column, else `cohort`). A claim x dataset pair of different
# species is not testable, with the note "other species (<claim> claim, <dataset> data)".
MATCH_SPECIES = bool(TESTS.get("match_species", False))
CROSS_SPECIES = TESTS.get("cross_species", {}) or {}
_SPECIES_ALIASES = {"homo sapiens": "human", "h. sapiens": "human", "hs": "human", "mus musculus": "mouse",
                    "m. musculus": "mouse", "mm": "mouse", "murine": "mouse"}


def species_set(value):
    """Species named in a cell ("human + mouse", "human;mouse", "Homo sapiens"): a set of lower-case names; empty
    when the cell is empty, NA or "any"."""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return set()
    parts = [p.strip().lower() for p in str(value).replace("+", ";").replace(",", ";").replace("/", ";").split(";")]
    out = {_SPECIES_ALIASES.get(p, p) for p in parts if p and p not in ("any", "na", "nan", "none")}
    return out


def _read_tsv(path):
    return pd.read_csv(path, sep="\t", dtype=str, comment="#").fillna("") if path.exists() else pd.DataFrame()


def dataset_species(ds):
    """The species of dataset ds from inventory/datasets.tsv, or None (no column, no row or not one species)."""
    t = _read_tsv(ROOT / "inventory" / "datasets.tsv")
    key = next((k for k in ("dataset", "cohort") if k in t.columns), None)
    if key is None or "species" not in t.columns:
        print("match_species: inventory/datasets.tsv has no dataset/cohort and species columns; no restriction")
        return None
    hit = t.loc[t[key].astype(str).str.strip().eq(ds), "species"]
    sp = species_set(hit.iloc[0] if len(hit) else "")
    if len(sp) != 1:
        print(f"match_species: no single species for dataset {ds} in inventory/datasets.tsv; no restriction")
        return None
    return next(iter(sp))


def claim_species(claim_ids, papers_of):
    """claim id -> species (None: no restriction) for claim_ids; papers_of maps claim id -> paper id."""
    table = _read_tsv(ROOT / "claims" / "claim_species.tsv")
    own = ({str(r.claim_id).strip(): species_set(r.species) for r in table.itertuples()}
           if {"claim_id", "species"} <= set(table.columns) else {})
    papers = _read_tsv(ROOT / "inventory" / "papers.tsv")
    paper_sp = (dict(zip(papers.paper_id.astype(str).str.strip(), papers.species.map(species_set)))
                if {"paper_id", "species"} <= set(papers.columns) else {})
    out, several, unknown = {}, 0, 0
    for cid in claim_ids:
        if cid in own:
            sp = own[cid]
        else:
            sp = paper_sp.get(str(papers_of.get(cid, "")).strip(), set())
            several += len(sp) > 1
            unknown += not sp
        out[cid] = next(iter(sp)) if len(sp) == 1 else None
    if several:
        print(f"match_species: {several} claims of papers naming several species and not in claims/claim_species.tsv;"
              " no restriction for them")
    if unknown:
        print(f"match_species: {unknown} claims without a species (claims/claim_species.tsv, inventory/papers.tsv);"
              " no restriction for them")
    return out


def species_notes(claim_ids, papers_of, ds):
    """claim id -> note for the claims of another species than dataset ds (empty when match_species is off)."""
    if not MATCH_SPECIES:
        return {}
    ds_sp = dataset_species(ds)
    if ds_sp is None:
        return {}
    return {cid: f"other species ({sp} claim, {ds_sp} data)"
            for cid, sp in claim_species(claim_ids, papers_of).items() if sp is not None and sp != ds_sp}


SIG_COLUMNS = ["signature_id", "paper", "claim_ids", "kind", "cell_type", "gene", "gene_reported", "variant"]


def signatures():
    """claims/signatures_all.tsv.gz, one row per claim x gene (empty when the project has no signatures yet)."""
    f = ROOT / "claims" / "signatures_all.tsv.gz"
    sig = (pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False) if f.exists()
           else pd.DataFrame(columns=SIG_COLUMNS, dtype=str))
    sig = sig.assign(claim_id=sig.claim_ids.str.split(";")).explode("claim_id")
    sig["claim_id"] = sig.claim_id.str.strip()
    sig["gene"] = sig.gene.where(sig.gene != "", sig.gene_reported)
    from oktopy import genesets  # [tests] genesets + claims/geneset_claims.tsv: named sets for claims without genes
    if genesets.enabled():
        extra = genesets.signature_rows(set(sig.claim_id))
        if len(extra):
            sig = pd.concat([sig, extra[[c for c in extra.columns if c in sig.columns or c == "claim_id"]]],
                            ignore_index=True).fillna("")
    return sig


def run(mode, ds, part="all", out_dir=None):
    """Test claims in one dataset: mode "internal" (claims whose source dataset is ds) or "cross" (all other claims,
    regions retargeted to ds); part "gwas" / "nogwas" / "all" (genetic_enrichment claims only / all but them / all).
    Writes results/tests/<mode>[_gwas]/<ds>.tsv (out_dir: <out_dir>/<mode>[_gwas]/<ds>.tsv) and returns the table."""
    import yaml
    from oktopy.contexts import target_regions
    ctx = pd.read_csv(ROOT / "claims" / "contexts.tsv", sep="\t").fillna("")
    sig = signatures()
    ctx = ctx[ctx.test_template.eq("genetic_enrichment")] if part == "gwas" else \
        ctx[~ctx.test_template.eq("genetic_enrichment")] if part == "nogwas" else ctx
    claims_all = pd.DataFrame(yaml.safe_load((ROOT / "claims" / "claims.yaml").read_text())).set_index("id")
    todo = ctx[ctx.dataset.eq(ds)] if mode == "internal" else ctx[~ctx.dataset.eq(ds)]
    designed = set()
    if DESIGNS_ON:  # claims with a curated design here are tested whatever their context's status
        from oktopy import designs
        designed = designs.claims_for(ds)
    if mode == "regions":  # [rating] region_scope: every claim, own data included, in each other region singly
        todo = ctx.copy()
    if mode in ("cross", "species", "regions"):  # retarget regions to this dataset; skip claims not testable anywhere
        have = set(pd.read_csv(H / f"{ds}_donors.tsv", sep="\t").region.astype(str))
        # a claim whose own dataset is not harmonised here ("no dataset") is still tested in every other dataset
        todo = todo[todo.status.isin(["ok", "no dataset"]) | todo.claim_id.isin(designed)].assign(status="ok")
        reg = todo.claim_id.map(lambda i: target_regions(
            claims_all.region.get(i) if isinstance(claims_all.region.get(i), list) else [claims_all.region.get(i)], have))
        todo["regions"], todo["region_match"] = reg.str[0].str.join(";"), reg.str[1]
    other_species = species_notes(list(todo.claim_id), claims_all.paper.to_dict() if "paper" in claims_all else {},
                                  ds)
    if mode == "regions":
        return _run_regions(todo, ds, sig, claims_all, other_species, have, out_dir)
    if mode == "species":  # only the other species' claims, each on its counterpart contrast
        todo = todo[todo.claim_id.isin(other_species)]
        csp = claim_species(list(todo.claim_id), claims_all.paper.to_dict() if "paper" in claims_all else {})
        return _run_species(todo, ds, sig, claims_all, other_species, out_dir, csp, dataset_species(ds))
    rows = []
    for c in todo.itertuples():
        if c.status != "ok" and c.claim_id not in designed:
            rows.append({"claim_id": c.claim_id, "dataset": ds, "outcome": "not_testable", "note": c.status})
            continue
        if c.claim_id in other_species:  # [tests] match_species: not tested (test_claim not called, no draws)
            rows.append({"claim_id": c.claim_id, "dataset": ds, "contrast": c.contrast, "outcome": "not_testable",
                         "note": other_species[c.claim_id]})
            continue
        extra = {"region_match": c.region_match} if mode == "cross" else {}
        for r in test_claim(c, ds, sig[sig.claim_id.eq(c.claim_id)], claims_all.loc[c.claim_id]):
            rows.append({"claim_id": c.claim_id, "dataset": ds, "contrast": c.contrast, **extra, **r})
    out = (RES / "tests" if out_dir is None else type(RES)(out_dir)) / (mode + ("_gwas" if part == "gwas" else ""))
    out.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows, columns=None if rows else ["claim_id", "dataset", "outcome"])
    df.to_csv(out / f"{ds}.tsv", sep="\t", index=False)
    print(ds, mode, len(df), "rows")
    if len(df):
        print(df.outcome.value_counts().to_string())
    return df


def _run_regions(todo, ds, sig, claims_all, other_species, have, out_dir=None):
    """`tests regions DS` ([rating] region_scope = "claimed"): each claim that names a region, tested in every other
    region of a dataset that samples several, one region at a time, on the claim's own contrast. A single-region
    dataset is not tested again (its cross test is already that region's). The rating keeps these tests out of the
    claim's own rating and rates the claim again per other region (oktopy.rating scope_ratings)."""
    from oktopy.contexts import REGION_MAP
    rows = []
    if len(have) >= 2:
        for c in todo.itertuples():
            if c.claim_id in other_species or c.status != "ok" or c.test_template == "genetic_enrichment":
                continue  # genetic claims are about genes' heritability, not a region's tissue
            reg = claims_all.region.get(c.claim_id)
            reg = [r for r in (reg if isinstance(reg, list) else [reg]) if r and isinstance(r, str)]
            if not reg or "multiple" in reg:
                continue  # no claimed region: every region is in scope
            want = set().union(*[REGION_MAP.get(r, set()) for r in reg])
            role = "source" if c.dataset == ds else "replication"
            for region in sorted(have - want):
                for r in test_claim(c._replace(regions=region), ds, sig[sig.claim_id.eq(c.claim_id)],
                                    claims_all.loc[c.claim_id]):
                    rows.append({"claim_id": c.claim_id, "dataset": ds, "role": role, "contrast": c.contrast,
                                 "region_match": "other", "target_region": region, **r})
    out = (RES / "tests" if out_dir is None else type(RES)(out_dir)) / "regions"
    out.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows, columns=None if rows else ["claim_id", "dataset", "role", "target_region", "outcome"])
    df.to_csv(out / f"{ds}.tsv", sep="\t", index=False)
    print(ds, "regions", len(df), "rows" + ("" if len(have) >= 2 else " (one region: its cross test covers it)"))
    if len(df):
        print(df.outcome.value_counts().to_string())
    return df


def counterpart(contrast):
    """The other species' contrast for a claim's contrast ([tests] cross_species contrasts), or None. A list names
    several (one per model: bleomycin, silica, a genetic model ...); the first is returned here, all by counterparts()."""
    c = counterparts(contrast)
    return c[0] if c else None


def counterparts(contrast):
    """Every counterpart contrast of a claim's contrast, in config order (a string or a list in the config)."""
    if contrast == "within":
        return ["within"]
    v = (CROSS_SPECIES.get("contrasts", {}) or {}).get(contrast)
    return [] if not v else [v] if isinstance(v, str) else list(v)


def _gene_spellings(g):
    g0 = str(g).strip()
    return [g0, ALIASES.get(g0.upper(), g0), g0.replace("MARCH", "MARCHF") if g0.startswith("MARCH") else g0,
            g0.replace("SEPT", "SEPTIN") if g0.startswith("SEPT") and not g0.startswith("SEPTIN") else g0]


def _species_test(c, ds, sigs, claim, src, dst):
    """One claim on one counterpart contrast in the other species: genes by orthologue and states by their curated
    counterpart when [tests.cross_species] names the tables (oktopy.orthology), else as in 0.6.0."""
    from oktopy import orthology
    gnote = ""
    if orthology.enabled():
        sigs, gnote = orthology.translate_sigs(sigs, src, dst, _gene_spellings)
    m = None
    if STATES_ON:
        from oktopy import states
        m = states.claim_state(c)
    cps = orthology.state_counterparts(m[0], src, dst) if m else None
    if cps is None:  # no state, or no correspondence table: the usual test
        rs = test_claim(c, ds, sigs, claim)
        return [{**r, "note": "; ".join(x for x in (r.get("note", ""), gnote) if x)} if gnote else r for r in rs]
    from oktopy import states
    st, ref, test = m
    rcp = [("rest", "same", "", "")] if ref == "rest" else orthology.state_counterparts(ref, src, dst)
    if not cps or not rcp or not any(x[0] for x in cps) or not any(x[0] for x in rcp):
        why = next((f"{s}: no counterpart in {dst} ({x[2]}{'; ' + x[3] if x[3] else ''})" for s, xs in
                    ((st, cps), (ref, rcp)) for x in xs if not x[0]), None) or \
            f"no {dst} counterpart of state '{st if not cps else ref}' listed (state correspondences)"
        return [{"template_used": "state_" + test, "outcome": "not_testable", "note": why, "state": st}]
    out = []
    for cp, rel, refs, _ in [x for x in cps if x[0]]:
        for rp, rrel, _, _ in [x for x in rcp if x[0]]:
            states.OVERRIDE[c.claim_id] = (cp, rp, test)
            try:
                rs = test_claim(c, ds, sigs, claim)
            finally:
                states.OVERRIDE.pop(c.claim_id, None)
            snote = f"state {st} -> {cp} ({rel}; {refs})" + (f", {ref} -> {rp} ({rrel})" if ref != "rest" else "")
            out += [{**r, "state_counterpart": cp, "state_relation": rel,
                     "note": "; ".join(x for x in (r.get("note", ""), snote, gnote) if x)} for r in rs]
    return out


def _run_species(todo, ds, sig, claims_all, notes, out_dir=None, csp=None, ds_sp=None):
    """`tests species DS`: claims of the other species in DS, on the counterpart contrast. Context only."""
    rows, csp = [], csp or {}
    for c in todo.itertuples():
        base = {"claim_id": c.claim_id, "dataset": ds, "claim_contrast": c.contrast, "region_match": c.region_match,
                "species_note": notes[c.claim_id]}
        cons = counterparts(c.contrast)
        if c.status != "ok" or not cons:
            rows.append({**base, "contrast": cons[0] if cons else "", "outcome": "not_testable",
                         "note": c.status if c.status != "ok" else
                         f"no counterpart of contrast '{c.contrast}' in this species ([tests] cross_species)"})
            continue
        # every counterpart the dataset can test (each model is its own test); none testable: the first one's reason
        per = [(con, _species_test(c._replace(contrast=con), ds, sig[sig.claim_id.eq(c.claim_id)],
                                   claims_all.loc[c.claim_id], csp.get(c.claim_id), ds_sp)) for con in cons]
        hit = [(con, rs) for con, rs in per if any(r.get("outcome") != "not_testable" for r in rs)]
        for con, rs in (hit or per[:1]):
            rows += [{**base, "contrast": con, **r} for r in rs]
    out = (RES / "tests" if out_dir is None else type(RES)(out_dir)) / "species"
    out.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows, columns=None if rows else ["claim_id", "dataset", "outcome"])
    df.to_csv(out / f"{ds}.tsv", sep="\t", index=False)
    print(ds, "species", len(df), "rows")
    if len(df):
        print(df.outcome.value_counts().to_string())
    return df


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) == 2 and argv[0] == "regions":
        run("regions", argv[1])
        return 0
    if len(argv) == 2 and argv[0] == "species":
        if not (MATCH_SPECIES and CROSS_SPECIES):
            print("tests species: needs [tests] match_species = true and [tests] cross_species in config/project.toml")
            return 2
        run("species", argv[1])
        return 0
    if len(argv) not in (2, 3) or argv[0] not in ("internal", "cross") or (len(argv) == 3 and
                                                                            argv[2] not in ("gwas", "nogwas", "all")):
        print("usage: tests internal|cross DATASET [gwas|nogwas];  tests species DATASET;  tests regions DATASET")
        return 2
    run(argv[0], argv[1], argv[2] if len(argv) == 3 else "all")
    return 0


if __name__ == "__main__":
    sys.exit(main())
