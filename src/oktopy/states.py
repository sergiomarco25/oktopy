"""Subpopulation labels ("states") under the broad cell classes, and the re-tests that use them. Opt-in: nothing here
runs, and no other step changes, unless config/project.toml has `[tests] states = true`.

A state is a subpopulation of one or more cell classes (a "group"), e.g. SPP1+ macrophages within Macrophages or
CTHRC1+ fibroblasts within Fibroblasts + Myofibroblasts. The project lists its groups and states in
config/states.toml (template: oktopy's template/config/states.toml):

  [groups.<group>]               within = [cell classes]: the cells a state is a share of, and the cells transfer
                                 labels
  [groups.<group>.states.<name>] species ("human", "mouse", ...; empty: any), markers (canonical genes from the
                                 papers; used only for the agreement check, never as transfer features), match
                                 (regular expressions on a claim's lower-cased cell_state that map the claim to it),
                                 gate (0.9.0: true = in datasets without references the state is found from its
                                 markers, see `gate`)
  [groups.<group>] (0.9.0)      transfer = false: never transfer labels for this group (e.g. its only references are
                                 private, or the states are gated); datasets = [...]: label the group only there
  [author.<dataset>.<group>]     the dataset's author labels (obs author_cell_type, or `column`) -> state; labels not
                                 listed are cells of the group in no state ("other"). A dataset with a map for a group
                                 is a reference for that group: its states come from its authors, and states its map
                                 does not name cannot be tested in it
  [species]                      dataset = species, for references outside inventory/datasets.tsv
  top level                      min_cells, min_auc, transfer_genes, max_ref_cells, label_column, transfer_exclude
                                 (datasets never used as references, e.g. targeted panels)

Datasets without an author map for a group get transferred labels: the references of the same species give, per
state, its top marker genes against the rest of the group (canonical markers left out) and a centroid of mean log
expression; each target cell takes the state whose centroid its expression ranks best with (Spearman over the marker
genes, SingleR-like); cells correlating with no state above 0 stay "other". Without references (no author map of
the species, or transfer = false), states with gate = true are marker-gated (0.9.0): a cell is in the state when the
mean z-scored expression of its markers is in the top `gate_quantile` of the group (default 0.9, the top 10%); source
"markers", a flag of indirect evidence in the rating like transferred labels, and the markers are left out of the
claim's genes in the state-vs-state test. Agreement: per dataset and state, the
AUROC of the canonical-marker score of its cells against the rest of the group. Transferred states with AUROC below
`min_auc` (or without two canonical markers measured) are not used.

Outputs (harmonised/states/):
  <dataset>.tsv.gz           one row per cell of any group (obs name, then one column per group: state or "other")
  <dataset>_source.tsv       per group x state: source (author / transferred), cells, AUROC, usable, references
  pseudobulk <dataset>.h5ad  (harmonised/pseudobulk/<dataset>_states.h5ad) counts per donor x region x group x state,
                             and the group's total ("__group__")
  results/states/validation.tsv   `oktopy states validate`: each reference's author labels predicted from the others

Re-tests (oktopy.retest calls `state_test` for every claim; None = no state, the usual test runs):
  state_share       the state's share of its group per unit (log odds), case vs reference or along the stage
  state_expression  the claim's genes in the state's pseudobulk (edgeR DE cache "state_<name>" files), as
                    de_pseudobulk / geneset_shift claims are tested in a class
  state_versus      the claim's genes in state A against state B (or the rest of the group) within the same units:
                    per unit the mean of sign x (logCPM A - logCPM B), Wilcoxon signed-rank across units
A claim maps to a state through claims/state_claims.tsv (claim_id, state, ref_state, test, note; test = share,
expression, versus or none) or else the first state whose `match` fits its cell_state. Every row carries
`state_source`; the rating counts transferred labels as indirect evidence.

Command line (analysis environment):
  oktopy states DATASET...        labels (author or transferred), the agreement check, the state pseudobulk
  oktopy states train [SPECIES]   train and cache the transfer models first (then datasets can run in parallel)
  oktopy states validate          leave-one-reference-out check of the transfer
  oktopy states report            results/states/agreement.tsv from every dataset's _source.tsv
"""
import hashlib
import json
import re
import sys
import tomllib
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy import stats

from oktopy import config as cfg

ROOT = cfg.REPO
H = cfg.HARMONISED
RES = cfg.RESULTS
SPEC_FILE = ROOT / "config" / "states.toml"
ON = bool(cfg.CONFIG.get("tests", {}).get("states", False))
OTHER = "other"
GROUP_TOTAL = "__group__"


def load_spec(path=None):
    p = SPEC_FILE if path is None else path
    return tomllib.loads(p.read_text()) if p.is_file() else {}


SPEC = load_spec() if ON else {}


def settings(spec=None):
    s = SPEC if spec is None else spec
    return dict(min_cells=int(s.get("min_cells", 20)), min_auc=float(s.get("min_auc", 0.7)),
                transfer_genes=int(s.get("transfer_genes", 30)), max_ref_cells=int(s.get("max_ref_cells", 3000)),
                label_column=str(s.get("label_column", "author_cell_type")),
                transfer_exclude=[str(x) for x in s.get("transfer_exclude", [])],
                gate_quantile=float(s.get("gate_quantile", 0.9)))


def groups(spec=None):
    """group -> {"within": [classes], "states": {name: {species, markers, match}}}"""
    s = SPEC if spec is None else spec
    out = {}
    for g, v in s.get("groups", {}).items():
        st = {n: {"species": str(d.get("species", "")).strip().lower(), "markers": list(d.get("markers", [])),
                  "match": list(d.get("match", [])), "gate": bool(d.get("gate", False)),
                  "source": str(d.get("source", ""))} for n, d in v.get("states", {}).items()}
        out[g] = {"within": list(v.get("within", [])), "states": st, "transfer": bool(v.get("transfer", True)),
                  "datasets": [str(x) for x in v.get("datasets", [])]}
    return out


def author_maps(spec=None):
    """dataset -> group -> (column, {author label: state})"""
    s = SPEC if spec is None else spec
    col = settings(s)["label_column"]
    out = {}
    for ds, gs in s.get("author", {}).items():
        for g, m in gs.items():
            m = dict(m)
            c = str(m.pop("column", col))
            out.setdefault(ds, {})[g] = (c, {str(k): str(v) for k, v in m.items()})
    return out


def safe(name):
    """File- and class-safe form of a state name ("KRT5-/KRT17+ cells" -> "KRT5-_KRT17+_cells")."""
    return re.sub(r"[^A-Za-z0-9+\-]+", "_", str(name)).strip("_")


def state_class(name):
    """The pseudo cell class of a state's pseudobulk in the DE cache."""
    return "state_" + safe(name)


def dataset_species(ds, spec=None):
    """[species] of config/states.toml (datasets outside inventory/datasets.tsv, e.g. a reference not in the pipeline),
    else the species column of inventory/datasets.tsv."""
    s = SPEC if spec is None else spec
    own = {str(k): str(v).strip().lower() for k, v in s.get("species", {}).items()}
    if ds in own:
        return own[ds]
    from oktopy.retest import dataset_species as dsp
    return dsp(ds)


def states_for(group, species, spec=None):
    """States of a group that apply to a species (states without a species apply to every species)."""
    st = groups(spec)[group]["states"]
    return [n for n, d in st.items() if not d["species"] or species is None or d["species"] == species]


# ---------------------------------------------------------------------------------------------------------------------
# cells

def _h5(ds):
    return H / f"{ds}.h5ad"


@lru_cache(maxsize=4)
def obs(ds):
    from oktopy.h5io import read_df
    return read_df(_h5(ds))


@lru_cache(maxsize=4)
def genes(ds):
    from oktopy.h5io import read_df
    v = read_df(_h5(ds), "var")
    return np.asarray(v.index.astype(str))


def keep_mask(o):
    """Cells that count, as in the pseudobulk: sorted cells for the sorted classes, unsorted cells for the rest."""
    if "enrichment" not in o:
        return np.ones(len(o), bool)
    from oktopy.harmonise import SORTED_CLASSES
    srt = o.enrichment.astype(str).str.lower().eq("sorted").values
    return np.where(o.cell_class.astype(str).isin(SORTED_CLASSES).values, srt, ~srt)


def group_rows(ds, group, spec=None):
    """Integer rows of the cells of a group (classes of `within`) that count."""
    o = obs(ds)
    m = o.cell_class.astype(str).isin(groups(spec)[group]["within"]).values & keep_mask(o)
    return np.where(m)[0]


def lognorm(X):
    """log1p of counts scaled to 10,000 per cell (CSR in, CSR out)."""
    import scipy.sparse as sp
    X = sp.csr_matrix(X, dtype=np.float32)
    tot = np.asarray(X.sum(1)).ravel()
    tot[tot == 0] = 1
    X = sp.diags((1e4 / tot).astype(np.float32)) @ X
    X.data = np.log1p(X.data)
    return X.tocsr()


def read_rows(ds, rows, cols=None):
    from oktopy.h5io import read_csr
    return read_csr(_h5(ds), rows=np.sort(np.asarray(rows)), cols=cols, check_int=False)


# ---------------------------------------------------------------------------------------------------------------------
# author labels, transfer, agreement

def author_labels(ds, group, spec=None):
    """Series (obs name -> state or "other") for the group's cells from the dataset's author map, or None."""
    m = author_maps(spec).get(ds, {}).get(group)
    if m is None:
        return None
    col, mp = m
    o = obs(ds)
    rows = group_rows(ds, group, spec)
    lab = o[col].astype(str).iloc[rows] if col in o else pd.Series("", index=o.index[rows])
    return pd.Series(lab.map(mp).fillna(OTHER).values, index=o.index[rows])


def references(group, species, exclude=(), spec=None):
    """Datasets with an author map for the group, of the given species (a dataset of unknown species is no reference
    for a species), harmonised here, and not in `transfer_exclude` (e.g. targeted panels)."""
    out = []
    skip = set(exclude) | set(settings(spec)["transfer_exclude"])
    for ds, gs in author_maps(spec).items():
        if group in gs and ds not in skip and _h5(ds).is_file():
            sp = dataset_species(ds, spec)
            if species is None or sp == species:
                out.append(ds)
    return sorted(out)


def _sample(idx, n, rng):
    return idx if len(idx) <= n else np.sort(rng.choice(idx, n, replace=False))


def train(group, species, exclude=(), spec=None, seed=0):
    """Transfer model of a group for one species from its references: {"genes", "states", "centroids" (states x
    genes, mean log expression), "refs"}; None without references. Canonical markers of the group's states are left out
    of the features."""
    s = settings(spec)
    rng = np.random.default_rng(seed)
    allowed = set(states_for(group, species, spec))
    canon = {g.upper() for d in groups(spec)[group]["states"].values() for g in d["markers"]}
    refs = references(group, species, exclude, spec)
    per_ref = []
    for ds in refs:
        lab = author_labels(ds, group, spec)
        lab = lab[lab.isin(allowed | {OTHER})]
        o = obs(ds)
        pos = pd.Series(np.arange(len(o)), index=o.index)
        take = []
        for st, ix in lab.groupby(lab).groups.items():
            take.append(_sample(pos[ix].values, s["max_ref_cells"], rng))
        if not take:
            continue
        rows = np.sort(np.concatenate(take))
        X = lognorm(read_rows(ds, rows))
        y = lab.reindex(o.index[rows]).values
        per_ref.append((ds, genes(ds), X, y))
    if not per_ref:
        return None
    # features: per reference and state, the genes most raised against the rest of the group (detected in >= 20% of
    # the state's cells), canonical markers left out; their union over references and states
    # features come from the genes every reference measures, so each state centroid covers every feature
    common = set.intersection(*[set(g) for _, g, _, _ in per_ref])
    feats = set()
    for ds, g, X, y in per_ref:
        ok = np.array([x.upper() not in canon and x in common for x in g])
        for st in sorted(set(y) - {OTHER}):
            a, b = X[y == st], X[y != st]
            if a.shape[0] < 20 or b.shape[0] < 20:
                continue
            ma, mb = np.asarray(a.mean(0)).ravel(), np.asarray(b.mean(0)).ravel()
            det = np.asarray((a > 0).mean(0)).ravel()
            score = np.where(ok & (det >= 0.2), ma - mb, -np.inf)
            top = np.argsort(-score)[: s["transfer_genes"]]
            feats |= {g[i] for i in top if np.isfinite(score[i]) and score[i] > 0}
    feats = sorted(feats)
    states = sorted({st for _, _, _, y in per_ref for st in set(y)})
    # centroid: per state and gene, the mean over the references that resolve the state and measure the gene
    tot = pd.DataFrame(0.0, index=states, columns=feats)
    cnt = pd.DataFrame(0, index=states, columns=feats)
    for ds, g, X, y in per_ref:
        gi = pd.Series(np.arange(len(g)), index=g)
        gi = gi[~gi.index.duplicated()]
        have = [f for f in feats if f in gi.index]
        for st in sorted(set(y)):
            sub = X[y == st][:, gi[have].values]
            if sub.shape[0] < 20:
                continue
            tot.loc[st, have] += np.asarray(sub.mean(0)).ravel()
            cnt.loc[st, have] += 1
    keep = cnt.min(1) > 0  # every state has a reference with >= 20 cells
    cent = (tot[keep] / cnt[keep]).fillna(0.0)
    return {"genes": feats, "states": list(cent.index), "centroids": cent.values, "refs": [r[0] for r in per_ref]}


def _rank_rows(M):
    return stats.rankdata(M, axis=1)


def group_matrix(ds, rows):
    """Log-normalised expression of the given rows (sorted), all genes."""
    return lognorm(read_rows(ds, np.sort(np.asarray(rows))))


def assign(model, ds, rows, chunk=20_000, X=None):
    """Labels of the given rows of dataset ds from a transfer model: (labels, top correlation). X: the rows'
    log-normalised matrix in sorted row order (group_matrix), to avoid a second read."""
    g = pd.Series(np.arange(len(genes(ds))), index=genes(ds))
    g = g[~g.index.duplicated()]
    feats = [f for f in model["genes"] if f in g.index]
    if len(feats) < 20:
        return None, None
    fi = [model["genes"].index(f) for f in feats]
    C = _rank_rows(model["centroids"][:, fi])
    C = (C - C.mean(1, keepdims=True)) / (C.std(1, keepdims=True) + 1e-9)
    order = np.argsort(rows)
    srows = np.asarray(rows)[order]
    labs, tops = np.empty(len(rows), object), np.empty(len(rows))
    XF = X[:, g[feats].values] if X is not None else None
    for s in range(0, len(srows), chunk):
        X = (XF[s:s + chunk] if XF is not None else
             lognorm(read_rows(ds, srows[s:s + chunk]))[:, g[feats].values]).toarray()
        R = _rank_rows(X)
        R = (R - R.mean(1, keepdims=True)) / (R.std(1, keepdims=True) + 1e-9)
        cor = R @ C.T / len(feats)
        best = cor.argmax(1)
        top = cor[np.arange(len(best)), best]
        lab = np.asarray(model["states"], object)[best]
        lab[~(top > 0)] = OTHER
        labs[order[s:s + chunk]], tops[order[s:s + chunk]] = lab, top
    return labs, tops


def marker_auc(ds, lab, markers, X=None):
    """AUROC of the mean log expression of the canonical markers: cells labelled with the state vs the rest of the
    group. lab: Series obs name -> label of the group's cells; markers: {state: [genes]}. Returns {state: (auc, n)}.
    X: log-normalised matrix of lab's cells in sorted row order (group_matrix), to avoid a second read."""
    o = obs(ds)
    gi = pd.Series(np.arange(len(genes(ds))), index=pd.Index(genes(ds)).str.upper())
    gi = gi[~gi.index.duplicated()]
    need = sorted({g.upper() for v in markers.values() for g in v if g.upper() in gi.index})
    out = {}
    if not need:
        return {st: (np.nan, int((lab == st).sum())) for st in markers}
    pos = pd.Series(np.arange(len(o)), index=o.index)[lab.index].values
    order = np.argsort(pos)
    X = (X if X is not None else lognorm(read_rows(ds, pos[order])))[:, gi[need].values].toarray()
    X = X[np.argsort(order)]
    col = {g: i for i, g in enumerate(need)}
    y = lab.values
    for st, mk in markers.items():
        mk = [col[g.upper()] for g in mk if g.upper() in col]
        n = int((y == st).sum())
        if len(mk) < 2 or n < 10 or (y != st).sum() < 10:
            out[st] = (np.nan, n)
            continue
        sc = X[:, mk].mean(1)
        u = stats.mannwhitneyu(sc[y == st], sc[y != st], alternative="two-sided").statistic
        out[st] = (float(u / (n * (y != st).sum())), n)
    return out


def gate(ds, X, markers, q=0.9):
    """Marker-gated labels for states without references (oktopy 0.9.0): per state, the mean z-scored log expression
    of its markers (z over the group's cells of the dataset); a cell is in a state when its score reaches the state's
    `q` quantile (default: the top 10% of the group), and in the best-scoring such state when several. Returns
    (labels array, {state: markers used}); states with fewer than 2 markers measured are left out. The share of a gated
    state is fixed per dataset, so only differences between donors are informative: the share test compares donors,
    the state-vs-rest test compares a state's cells with the rest of the group in the same donor."""
    gi = pd.Series(np.arange(len(genes(ds))), index=pd.Index(genes(ds)).str.upper())
    gi = gi[~gi.index.duplicated()]
    labs = np.full(X.shape[0], OTHER, object)
    best = np.full(X.shape[0], -np.inf)
    kept = {}
    for st, mk in markers.items():
        use = [g.upper() for g in mk if g.upper() in gi.index]
        if len(use) < 2:
            continue
        M = X[:, gi[use].values].toarray()
        sd = M.std(0)
        M = (M - M.mean(0)) / np.where(sd > 0, sd, 1)
        sc = M.mean(1)
        thr = np.quantile(sc, q)
        hit = (sc >= thr) & (sc > best) & (sc > sc.min())
        labs[hit], best[hit] = st, sc[hit]
        kept[st] = use
    return labs, kept


def model_key(group, species, spec=None):
    s = SPEC if spec is None else spec
    blob = json.dumps({"g": s.get("groups", {}).get(group), "a": {d: v.get(group) for d, v in s.get("author", {}).items()},
                       "s": settings(s), "sp": species}, sort_keys=True, default=str)
    return hashlib.sha1(blob.encode()).hexdigest()[:12]


def cached_model(group, species, spec=None):
    """Train once per group, species and configuration; kept in harmonised/states/models/."""
    d = H / "states" / "models"
    f = d / f"{safe(group)}__{species}__{model_key(group, species, spec)}.npz"
    if f.is_file():
        z = np.load(f, allow_pickle=True)
        return {k: (z[k].tolist() if k != "centroids" else z[k]) for k in z.files}
    m = train(group, species, spec=spec)
    if m is not None:
        d.mkdir(parents=True, exist_ok=True)
        np.savez(f, genes=np.asarray(m["genes"], object), states=np.asarray(m["states"], object),
                 centroids=m["centroids"], refs=np.asarray(m["refs"], object))
    return m


def label(ds, spec=None):
    """Labels of every group in dataset ds (author map, else transfer), the agreement check, and the sidecar files."""
    s = settings(spec)
    sp = dataset_species(ds, spec)
    o = obs(ds)
    cols, src, feats = {}, [], []
    gs = groups(spec)
    for g, gd in gs.items():
        allowed = states_for(g, sp, spec)
        if gd["datasets"] and ds not in gd["datasets"]:
            continue
        if not allowed or not len(group_rows(ds, g, spec)):
            continue
        markers = {st: gd["states"][st]["markers"] for st in allowed}
        lab = author_labels(ds, g, spec)
        X = None
        if lab is not None:
            source, refs, top = "author", ds, None
            resolved = set(lab.unique()) - {OTHER}
        else:
            m = cached_model(g, sp, spec) if gd["transfer"] else None
            gated = [st for st in allowed if gd["states"][st]["gate"]]
            if m is None and gated:  # no references: cells high in the state's markers (oktopy 0.9.0)
                rows = group_rows(ds, g, spec)
                X = group_matrix(ds, rows)
                labs, kept = gate(ds, X, {st: gd["states"][st]["markers"] for st in gated}, s["gate_quantile"])
                lab = pd.Series(labs, index=o.index[rows])
                cols[g] = lab
                for st in allowed:
                    n = int((labs == st).sum())
                    ok = st in kept and n >= s["min_cells"]
                    note = ("" if ok else "not a marker-gated state" if st not in gated else
                            "fewer than 2 markers measured" if st not in kept else "too few cells")
                    src.append({"group": g, "state": st, "source": "markers", "n_cells": n, "auc": np.nan,
                                "usable": ok, "references": "markers: " + ",".join(kept.get(st, [])), "note": note,
                                "median_corr": np.nan})
                del X
                continue
            if m is None:
                continue
            rows = group_rows(ds, g, spec)
            X = group_matrix(ds, rows)
            labs, top = assign(m, ds, rows, X=X)
            if labs is None:
                for st in allowed:
                    src.append({"group": g, "state": st, "source": "transferred", "n_cells": 0, "auc": np.nan,
                                "usable": False, "references": ";".join(m["refs"]),
                                "note": "fewer than 20 transfer genes measured"})
                continue
            lab = pd.Series(labs, index=o.index[rows])
            source, refs, resolved = "transferred", ";".join(m["refs"]), set(m["states"]) - {OTHER}
            feats += [{"group": g, "gene": x} for x in m["genes"]]
        cols[g] = lab
        if X is None:
            X = group_matrix(ds, group_rows(ds, g, spec))
        auc = marker_auc(ds, lab, markers, X=X)
        del X
        for st in allowed:
            a, n = auc.get(st, (np.nan, 0))
            if st not in resolved:
                use, note = False, "the labels do not resolve this state"
            elif source == "author":
                use, note = n >= s["min_cells"], "" if n >= s["min_cells"] else "too few cells"
            else:
                use = bool(np.isfinite(a) and a >= s["min_auc"] and n >= s["min_cells"])
                note = "" if use else ("fewer than 2 canonical markers measured" if not np.isfinite(a) else
                                       f"marker AUROC {a:.2f} < {s['min_auc']}" if a < s["min_auc"] else "too few cells")
            src.append({"group": g, "state": st, "source": source, "n_cells": n, "auc": a, "usable": use,
                        "references": refs, "note": note,
                        "median_corr": float(np.median(top[lab.values == st])) if top is not None and n else np.nan})
    out = H / "states"
    out.mkdir(parents=True, exist_ok=True)
    side = pd.DataFrame(cols)
    side.index.name = "cell"
    side.to_csv(out / f"{ds}.tsv.gz", sep="\t")
    st = pd.DataFrame(src, columns=["group", "state", "source", "n_cells", "auc", "usable", "references", "note",
                                    "median_corr"])
    st.insert(0, "dataset", ds)
    st.to_csv(out / f"{ds}_source.tsv", sep="\t", index=False)
    pd.DataFrame(feats, columns=["group", "gene"]).to_csv(out / f"{ds}_features.tsv", sep="\t", index=False)
    print(ds, "states:", int(st.usable.sum()), "usable of", len(st))
    if len(st):
        print(st[["group", "state", "source", "n_cells", "auc", "usable"]].to_string(index=False))
    return side, st


# ---------------------------------------------------------------------------------------------------------------------
# state pseudobulk

def pseudobulk(ds, side=None, chunk=50_000):
    """Counts per donor x region x group x state (and the group's total) -> harmonised/pseudobulk/<ds>_states.h5ad."""
    import anndata as ad
    import scipy.sparse as sp
    side = read_side(ds) if side is None else side
    o = obs(ds)
    pos = pd.Series(np.arange(len(o)), index=o.index)
    keys, cell_rows, key_of = [], [], []
    for g in side.columns:
        lab = side[g].dropna()
        p = pos[lab.index].values
        unit = (o.donor.astype(str).values[p] + "|" + o.region.astype(str).values[p])
        for st_lab in (lab.values, np.full(len(lab), GROUP_TOTAL, object)):
            k = pd.Series(unit).str.cat(pd.Series(st_lab).astype(str), sep="|").radd(g + "|").values
            cell_rows.append(p)
            key_of.append(k)
    if not cell_rows:
        return None
    rows, k = np.concatenate(cell_rows), np.concatenate(key_of)
    codes, uniq = pd.factorize(k)
    X = None
    for s in range(0, len(o), chunk):
        e = min(s + chunk, len(o))
        sel = (rows >= s) & (rows < e)
        if not sel.any():
            continue
        block = read_rows(ds, np.arange(s, e))
        ind = sp.csr_matrix((np.ones(sel.sum()), (codes[sel], rows[sel] - s)), shape=(len(uniq), e - s))
        part = ind @ block
        X = part if X is None else X + part
    n = np.bincount(codes, minlength=len(uniq))
    meta = pd.DataFrame([u.split("|", 3) for u in uniq], columns=["group", "donor", "region", "state"])
    meta["n_cells"] = n
    dmeta = o.groupby("donor", observed=True).first()
    for c in [c for c in o.columns if c not in ("donor", "region", "cell_class", "author_cell_type")]:
        if c in dmeta and (o.groupby("donor", observed=True)[c].nunique() <= 1).all():
            meta[c] = meta.donor.map(dmeta[c]).values
    meta.index = uniq
    a = ad.AnnData(sp.csr_matrix(X, dtype=np.float32), obs=meta.astype({c: str for c in ("group", "donor", "region",
                                                                                         "state")}))
    a.var_names = genes(ds)
    f = H / "pseudobulk" / f"{ds}_states.h5ad"
    f.parent.mkdir(parents=True, exist_ok=True)
    a.write_h5ad(f, compression="gzip")
    print(ds, "state pseudobulk:", a.n_obs, "rows")
    return a


def read_side(ds):
    f = H / "states" / f"{ds}.tsv.gz"
    return pd.read_csv(f, sep="\t", index_col=0, dtype=str) if f.is_file() else None


@lru_cache(maxsize=64)
def source_table(ds):
    f = H / "states" / f"{ds}_source.tsv"
    return pd.read_csv(f, sep="\t") if f.is_file() else None


@lru_cache(maxsize=64)
def transfer_features(ds, group):
    """Genes the transfer used for a group in dataset ds (upper case; empty for author labels)."""
    f = H / "states" / f"{ds}_features.tsv"
    if not f.is_file():
        return frozenset()
    t = pd.read_csv(f, sep="\t", dtype=str)
    return frozenset(t.gene[t.group.eq(group)].str.upper())


def gate_markers(ds, *states):
    """Markers that gated the given states in dataset ds (upper case; empty for author or transferred labels)."""
    t = source_table(ds)
    if t is None:
        return frozenset()
    r = t[t.state.isin(states) & t.source.eq("markers")]
    return frozenset(g.strip().upper() for v in r.references.astype(str) for g in v.replace("markers:", "").split(",")
                     if g.strip())


@lru_cache(maxsize=4)
def state_pb(ds):
    import anndata as ad
    f = H / "pseudobulk" / f"{ds}_states.h5ad"
    return ad.read_h5ad(f) if f.is_file() else None


# ---------------------------------------------------------------------------------------------------------------------
# claims -> states

STATE_CLAIMS_FILE = ROOT / "claims" / "state_claims.tsv"
STATE_CLAIM_COLUMNS = ["claim_id", "state", "ref_state", "test", "note"]


@lru_cache(maxsize=1)
def state_claims():
    if not STATE_CLAIMS_FILE.is_file():
        return pd.DataFrame(columns=STATE_CLAIM_COLUMNS, dtype=str)
    t = pd.read_csv(STATE_CLAIMS_FILE, sep="\t", dtype=str, comment="#").fillna("")
    return t.reindex(columns=STATE_CLAIM_COLUMNS, fill_value="").drop_duplicates("claim_id").set_index("claim_id",
                                                                                                    drop=False)


def group_of(state, spec=None):
    for g, d in groups(spec).items():
        if state in d["states"]:
            return g
    return None


def match_state(text, spec=None):
    t = str(text).strip().lower()
    if not t:
        return None
    for g, d in groups(spec).items():
        for st, v in d["states"].items():
            if any(re.search(p, t) for p in v["match"]):
                return st
    return None


GENE_TEMPLATES = ("de_pseudobulk", "geneset_shift", "state_signature", "pathology_correlation")


# claim id -> (state, ref_state, test) set by `tests species` for a state's counterpart in the other species
OVERRIDE = {}


def claim_state(ctx, spec=None):
    """(state, ref_state, test) of a contexts row, or None when the claim maps to no state."""
    cid = str(getattr(ctx, "claim_id", ""))
    if cid in OVERRIDE:
        return OVERRIDE[cid]
    t = state_claims()
    if cid in t.index:
        r = t.loc[cid]
        if r.test.strip().lower() == "none" or not r.state.strip():
            return None
        test = r.test.strip().lower()
        st, ref = r.state.strip(), r.ref_state.strip()
    else:
        st, ref, test = match_state(getattr(ctx, "cell_state", ""), spec), "", ""
        if st is None:
            return None
    con, tmpl = str(ctx.contrast), str(ctx.test_template)
    if not test:
        if ref or (con == "within" and tmpl in GENE_TEMPLATES and tmpl != "state_signature"):
            test = "versus"
        elif tmpl == "composition_donor":
            test = "share"
        elif tmpl in GENE_TEMPLATES and con not in ("within", "sex", "not_available", ""):
            test = "expression"
        else:
            return None
    return st, (ref or "rest"), test


# ---------------------------------------------------------------------------------------------------------------------
# tests

def _usable(ds, state):
    t = source_table(ds)
    if t is None:
        return None, "no state labels for this dataset (oktopy states)"
    r = t[t.state.eq(state)]
    if r.empty:
        return None, f"no labels for {state} in this dataset"
    r = r.iloc[0]
    if not bool(r.usable):
        return None, f"{state}: {r.note}" if isinstance(r.note, str) and r.note else f"{state}: not usable"
    return str(r.source), ""


def share_test(ds, regions, state, contrast, measure=""):
    """The state's share of its group per unit: log odds (0.5 added), units with >= MIN_LABEL_CELLS cells of the group."""
    from oktopy import retest
    g = group_of(state)
    side = read_side(ds)
    if side is None or g not in side:
        return pd.DataFrame()
    lab = side[g].dropna()
    o = obs(ds).loc[lab.index, [c for c in retest.UNIT_COLUMNS if c in obs(ds)]].copy()
    o["_state"] = lab.values
    df = retest.share_from_labels(o, "_state", [state], [], measure, regions, contrast,
                                  ("state share ~ {m} (Spearman)", "state share (Mann-Whitney)"))
    if len(df):
        df["cell_class"] = state
    return df


def _logcpm(X, lib):
    return np.log2(X / lib[:, None] * 1e6 + 1)


def versus_test(ds, regions, state, ref, genes_dir, min_cells):
    """Genes of state A against state B (or the rest of its group) in the same units: per unit the mean over genes of
    sign x (logCPM A - logCPM B); Wilcoxon signed-rank of that score across units (two-sided). Positive z = as claimed."""
    pb = state_pb(ds)
    g = group_of(state)
    if pb is None or g is None:
        return pd.DataFrame()
    from oktopy.retest import gene_index, map_gene
    up = gene_index(pb.var_names)
    hit = {}
    for gene, sgn in genes_dir.items():
        m = map_gene(gene, up)
        if m is not None:
            hit[m] = sgn if sgn != 0 else 1
    if not hit:
        return pd.DataFrame()
    o = pb.obs
    gi = pd.Series(np.arange(pb.n_vars), index=pb.var_names)
    rows = []
    for reg in regions:
        sel = o.group.eq(g).values & o.region.astype(str).eq(reg).values
        sub = o[sel]
        X = pb.X[np.where(sel)[0]]
        X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
        lib = X.sum(1)
        cols = gi[list(hit)].values
        A = sub.state.eq(state).values
        B = sub.state.eq(ref).values if ref != "rest" else sub.state.eq(GROUP_TOTAL).values
        ua = pd.Series(np.where(A)[0], index=sub.donor.values[A])
        ub = pd.Series(np.where(B)[0], index=sub.donor.values[B])
        units = ua.index.intersection(ub.index)
        diffs = []
        for u in units:
            ia, ib = ua[u], ub[u]
            na, nb = sub.n_cells.values[ia], sub.n_cells.values[ib]
            xa, xb, la, lb = X[ia], X[ib], lib[ia], lib[ib]
            if ref == "rest":
                xb, lb, nb = xb - xa, lb - la, nb - na
            if na < min_cells or nb < min_cells or la <= 0 or lb <= 0:
                continue
            d = _logcpm(xa[cols][None], np.array([la]))[0] - _logcpm(xb[cols][None], np.array([lb]))[0]
            diffs.append(float(np.mean(d * np.array(list(hit.values())))))
        if len(diffs) < 3:
            continue
        diffs = np.asarray(diffs)
        if np.allclose(diffs, 0):
            continue
        p = stats.wilcoxon(diffs, alternative="two-sided").pvalue
        z = np.sign(np.median(diffs)) * stats.norm.isf(max(p, 1e-300) / 2)
        rows.append({"region": reg, "cell_class": f"{state} vs {ref}", "z": z, "p": p, "effect": float(diffs.mean()),
                     "n_case": len(diffs), "n_ref": 0, "n_genes": len(hit),
                     "test": "paired donor score, state vs " + ("rest of group" if ref == "rest" else ref) +
                             " (Wilcoxon signed-rank)"})
    return pd.DataFrame(rows)


def state_test(ctx, ds, sigs):
    """Result rows for a claim that maps to a state, or None (the usual test runs). Called by oktopy.retest when
    [tests] states is on."""
    from oktopy import retest
    m = claim_state(ctx)
    if m is None:
        return None
    state, ref, test = m
    regions = [r for r in str(ctx.regions).split(";") if r]
    label = {"share": "state_share", "expression": "state_expression", "versus": "state_versus"}.get(test)
    if label is None:
        return [{"template_used": "state_" + test, "outcome": "not_testable", "note": f"unknown state test '{test}'"}]
    if group_of(state) is None:
        return [{"template_used": label, "outcome": "not_testable", "note": f"state '{state}' not in config/states.toml"}]
    source, why = _usable(ds, state)
    if source is None:
        return [{"template_used": label, "outcome": "not_testable", "note": why, "state": state}]
    extra = {"state": state, "state_source": source}
    if test == "versus" and ref != "rest":
        rs, why = _usable(ds, ref)
        if rs is None:
            return [{"template_used": label, "outcome": "not_testable", "note": why, **extra}]
        if rs != "author" and extra["state_source"] == "author":
            extra["state_source"] = rs
        extra["ref_state"] = ref
    exp = retest.sign_of(ctx.direction)
    cons = [c for c in str(ctx.contrast).split("+") if c]
    if test == "share":
        if not cons or cons[0] in ("within", "sex", "not_available"):
            return [{"template_used": label, "outcome": "not_testable", "note": f"contrast '{ctx.contrast}'", **extra}]
        df = pd.concat([share_test(ds, regions, state, c) for c in cons], ignore_index=True)
        return [retest.summarise(df, exp, label, extra)]
    if sigs is None or sigs.empty:
        return [{"template_used": label, "outcome": "not_testable", "note": "no signature genes", **extra}]
    within = set(groups()[group_of(state)]["within"])
    named = sigs.get("cell_type", pd.Series("", index=sigs.index)).fillna("").astype(str).str.split(";").map(
        lambda xs: {x.strip() for x in xs if x.strip() and x.strip() != "All"})
    sigs = sigs[named.map(lambda c: not c or bool(c & within) or state in c)]
    if sigs.empty:
        return [{"template_used": label, "outcome": "not_testable", "note": "no signature rows for this group", **extra}]
    out = []
    for variant, sv in sigs.groupby(sigs.get("variant", pd.Series("both", index=sigs.index)).fillna("both")):
        signs = retest.expected_signs(sv, exp)
        oriented = 1 if any(v != 0 for v in signs.values()) else 0
        if test == "expression":
            if not cons or cons[0] in ("within", "sex", "not_available"):
                return [{"template_used": label, "outcome": "not_testable", "note": f"contrast '{ctx.contrast}'",
                         **extra}]
            df = pd.concat([retest.gene_level_test(ds, regions, [state_class(state)], c, signs) for c in cons],
                           ignore_index=True)
        else:
            dirs = {g: (s if s != 0 else 1) for g, s in signs.items()}
            note = ""
            if extra["state_source"] in ("transferred", "markers"):  # genes that defined the labels would test them
                tf = transfer_features(ds, group_of(state)) | (transfer_features(ds, group_of(ref)) if ref != "rest"
                                                                else frozenset()) | gate_markers(ds, state, ref)
                drop = [g for g in dirs if g.upper() in tf]
                dirs = {g: v for g, v in dirs.items() if g.upper() not in tf}
                note = f"{len(drop)} claim genes left out as label features" if drop else ""
                if not dirs:
                    out.append({"template_used": label, "variant": variant, "outcome": "not_testable",
                                "note": "every claim gene is a label feature", **extra})
                    continue
            df = versus_test(ds, regions, state, ref, dirs, settings()["min_cells"])
            res = retest.summarise(df, oriented, label, {"variant": variant, **extra})
            if note:
                res["note"] = (str(res.get("note") or "") + " " + note).strip()
            out.append(res)
            continue
        out.append(retest.summarise(df, oriented, label, {"variant": variant, **extra}))
    return out


# ---------------------------------------------------------------------------------------------------------------------
# validation and report

def validate(spec=None):
    """Each reference's author labels predicted from the other references (same species): per group and state,
    recall, precision and the share of the reference's cells labelled as by its authors."""
    rows = []
    for g in groups(spec):
        for ds in sorted({d for d, gs in author_maps(spec).items() if g in gs and _h5(d).is_file()}):
            sp = dataset_species(ds, spec)
            m = train(g, sp, exclude=(ds,), spec=spec)
            if m is None:
                continue
            truth = author_labels(ds, g, spec)
            pos = pd.Series(np.arange(len(obs(ds))), index=obs(ds).index)[truth.index].values
            labs, _ = assign(m, ds, pos)
            if labs is None:
                continue
            pred = pd.Series(labs, index=truth.index)
            for st in sorted(set(truth) | set(pred)):
                t, p = truth.eq(st), pred.eq(st)
                rows.append({"group": g, "dataset": ds, "state": st, "references": ";".join(m["refs"]),
                             "n_author": int(t.sum()), "n_transferred": int(p.sum()),
                             "recall": float((t & p).sum() / t.sum()) if t.sum() else np.nan,
                             "precision": float((t & p).sum() / p.sum()) if p.sum() else np.nan})
            rows.append({"group": g, "dataset": ds, "state": "(all cells)", "references": ";".join(m["refs"]),
                         "n_author": len(truth), "n_transferred": len(pred),
                         "recall": float(truth.eq(pred).mean()), "precision": np.nan})
    out = RES / "states"
    out.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows)
    df.to_csv(out / "validation.tsv", sep="\t", index=False)
    print(df.to_string(index=False) if len(df) else "no references to validate")
    return df


def report():
    parts = [pd.read_csv(f, sep="\t") for f in sorted((H / "states").glob("*_source.tsv"))]
    df = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    out = RES / "states"
    out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / "agreement.tsv", sep="\t", index=False)
    if len(df):
        print(df.groupby(["source", "usable"]).size().to_string())
    return df


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if not argv:
        print("usage: states DATASET... | states validate | states report")
        return 2
    if not ON:
        print("[tests] states is not true in config/project.toml: nothing to do")
        return 0
    if argv == ["validate"]:
        validate()
        return 0
    if argv == ["report"]:
        report()
        return 0
    if argv[0] == "train":  # train and cache every group's transfer model for the given species
        for sp in (argv[1:] or ["human", "mouse"]):
            for g in groups():
                m = cached_model(g, sp)
                print(g, sp, "references:", m["refs"] if m else "none", "states:", m["states"] if m else [])
        return 0
    for ds in argv:
        side, _ = label(ds)
        if side is not None and len(side.columns):
            pseudobulk(ds, side)
    return 0


if __name__ == "__main__":
    sys.exit(main())
