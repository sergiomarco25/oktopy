"""Cell-cell communication claims, tested on donors (oktopy 0.8.0, opt-in with [tests] communication = true).

Claims such as "interactions between class A and class B increase in cases", "LIG1-REC and LIG2-integrin signalling
is up" or "cell-cell communication is globally decreased for class A" were untested: no template computed them, and the
old fallback scored only the genes a claim happened to name, in one class.

The test, per region and per ordered (sender, receiver) pair of the claim's cell classes:
  1. ligand-receptor pairs from a curated resource (default: the "consensus" resource of LIANA, read from the installed
     liana package; or [tests] communication = {resource = "path.csv"} with columns ligand, receptor). A complex
     (genes joined by "_") is expressed at the level of its least expressed subunit.
  2. pairs: those the claim names (a token "LIG-REC" matches ligands starting LIG and receptors starting REC; a
     single token such as "CDH" or "EPHA" matches pairs whose ligand or receptor starts with it); none named: every
     pair of the resource (a claim about overall communication).
  3. per unit (donor x region): pair score = mean of the ligand's log2 CPM in the sender's pseudobulk and the
     receptor's in the receiver's (same unit). Pairs whose ligand or receptor is below 1 CPM in more than half of the
     units are dropped. Each pair's score is z-scored across units; the unit's communication score is the mean over
     pairs (at least MIN_PAIRS).
  4. cases vs references by Mann-Whitney (or Spearman along the stage), as the donor signature score.
Sender and receiver: a claim with two or more classes gets every ordered pair of them; one class gets that class with
every other class in both directions; "All" gets every pair of classes. Regions and class pairs are combined by the
usual weighted Stouffer z. template_used: communication_lr.
"""
import importlib.util
import itertools
import re
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

MIN_PAIRS = 3
MIN_CPM = 1.0


def _resource_path(spec):
    if isinstance(spec, dict) and spec.get("resource"):
        from oktopy import config as cfg
        p = Path(str(spec["resource"]).format(repo=cfg.REPO, data_root=cfg.DATA_ROOT)).expanduser()
        return p if p.is_absolute() else cfg.REPO / p
    s = importlib.util.find_spec("liana")
    if s is None or not s.submodule_search_locations:
        return None
    p = Path(list(s.submodule_search_locations)[0]) / "resource" / "omni_resource.csv"
    return p if p.exists() else None


@lru_cache(maxsize=2)
def resource(path):
    """Ligand-receptor pairs (columns ligand, receptor) from a LIANA resource file or a two-column table."""
    d = pd.read_csv(path)
    if "resource" in d:
        d = d[d.resource.eq("consensus")].rename(columns={"source_genesymbol": "ligand", "target_genesymbol": "receptor"})
    return d[["ligand", "receptor"]].drop_duplicates().reset_index(drop=True)


def pick_pairs(res, statement):
    """(pairs, how): the pairs a claim names, else all of them."""
    text = str(statement)
    gene_like = lambda t: len(t) >= 3 and re.fullmatch(r"[A-Z][A-Z0-9]+", t) is not None
    lig, rec = res.ligand.str.upper(), res.receptor.str.upper()
    hit = pd.Series(False, index=res.index)
    for a, b in re.findall(r"\b([A-Za-z][A-Za-z0-9]+)\s*[-–/]\s*([A-Za-z][A-Za-z0-9]+)\b", text):
        a, b = a.upper(), ("ITG" if b.lower().startswith("integrin") else b.upper())
        if gene_like(a) and gene_like(b):
            hit |= ((lig.str.startswith(a) & rec.str.contains(r"(?:^|_)" + re.escape(b))) |
                    (lig.str.startswith(b) & rec.str.contains(r"(?:^|_)" + re.escape(a))))
    if not hit.any():
        for t in set(re.findall(r"\b[A-Z][A-Z0-9]{2,}\b", text)):
            hit |= lig.str.startswith(t) | rec.str.contains(r"(?:^|_)" + re.escape(t))
    if hit.any():
        return res[hit], f"{int(hit.sum())} named pairs"
    return res, "all pairs"


def _gene_level(lc, symbol):
    """log2 CPM of a gene or complex (min over subunits) per unit; None when a subunit is missing."""
    parts = symbol.split("_")
    if not all(p in lc.index for p in parts):
        return None
    return lc.loc[parts].min(0)


def class_pairs(classes, available):
    avail = [c for c in available if c != "ALL"]
    cls = [c for c in classes if c in avail]
    if not classes or "ALL" in classes:
        cls = avail
    if len(cls) >= 2:
        return list(itertools.permutations(cls, 2))
    if len(cls) == 1:
        c = cls[0]
        return [(c, o) for o in avail if o != c] + [(o, c) for o in avail if o != c]
    return []


def levels(lc, symbols):
    """log2 CPM per unit of each gene or complex in `symbols` (symbols x units; a complex is its lowest subunit);
    symbols with a missing subunit are left out."""
    sym = list(dict.fromkeys(symbols))
    single = [x for x in sym if "_" not in x and x in lc.index]
    out = [lc.loc[single]] if single else []
    for x in (x for x in sym if "_" in x):
        v = _gene_level(lc, x)
        if v is not None:
            out.append(v.to_frame(x).T)
    return pd.concat(out) if out else pd.DataFrame(columns=lc.columns)


def unit_score(lc_s, lc_r, pairs, lev_s=None, lev_r=None):
    """Per-unit communication score over the pairs, or (None, n pairs used). `lev_s` / `lev_r`: the sender's ligand
    and the receiver's receptor levels when already computed (levels())."""
    units = lc_s.columns.intersection(lc_r.columns)
    if len(units) < 6:
        return None, 0
    ls = (levels(lc_s, pairs.ligand) if lev_s is None else lev_s)[units]
    lr = (levels(lc_r, pairs.receptor) if lev_r is None else lev_r)[units]
    ok = pairs.ligand.isin(ls.index).values & pairs.receptor.isin(lr.index).values
    if ok.sum() < MIN_PAIRS:
        return None, 0
    a = ls.loc[pairs.ligand[ok]].to_numpy(float)
    b = lr.loc[pairs.receptor[ok]].to_numpy(float)
    keep = ((2 ** a - 1 < MIN_CPM).mean(1) <= .5) & ((2 ** b - 1 < MIN_CPM).mean(1) <= .5)
    sc = (a[keep] + b[keep]) / 2
    sd = sc.std(1, ddof=1) if sc.shape[1] > 1 else np.zeros(len(sc))
    sc, sd = sc[sd > 0], sd[sd > 0]
    if len(sc) < MIN_PAIRS:
        return None, len(sc)
    z = (sc - sc.mean(1, keepdims=True)) / sd[:, None]
    return pd.Series(z.mean(0), index=units), len(sc)


def communication_test(ctx, dataset, regions, classes, contrast, statement, logcpm, unit_table, stage_contrast,
                       stage_value, available_classes):
    """Rows (one per region x sender/receiver pair) with z, p, effect, n_case, n_ref, region, cell_class, test.
    `logcpm(dataset, region, cls)`: genes x units log2(CPM+1) or None."""
    from oktopy import config as cfg
    spec = cfg.CONFIG.get("tests", {}).get("communication", {})
    path = _resource_path(spec)
    if path is None:
        return None, "no ligand-receptor resource (install liana or set [tests] communication.resource)"
    pairs, how = pick_pairs(resource(str(path)), statement)
    ut = unit_table(dataset)
    if ut is None:
        return None, "no unit table"
    rows, lev = [], {}

    def get(reg, cls, kind):  # each class's ligand or receptor levels once per claim
        if (reg, cls, kind) not in lev:
            lc = logcpm(dataset, reg, cls)
            lev[reg, cls, kind] = None if lc is None else (lc, levels(lc, pairs[kind]))
        return lev[reg, cls, kind]

    for reg in regions:
        for s, r in class_pairs(classes, available_classes(dataset, reg)):
            gs, gr = get(reg, s, "ligand"), get(reg, r, "receptor")
            if gs is None or gr is None:
                continue
            score, n_pairs = unit_score(gs[0], gr[0], pairs, gs[1], gr[1])
            if score is None:
                continue
            if contrast == stage_contrast:
                b = stage_value(ut.loc[ut.index.intersection(score.index)]).dropna()
                if len(b) < 6 or b.nunique() < 3:
                    continue
                rho, p = stats.spearmanr(score.loc[b.index], b)
                rows.append({"z": np.sign(rho) * stats.norm.isf(max(p, 1e-300) / 2), "p": p, "effect": rho,
                             "n_case": len(b), "n_ref": 0, "region": reg, "cell_class": f"{s}>{r}",
                             "n_genes": n_pairs, "test": "ligand-receptor score ~ stage (Spearman)"})
                continue
            if contrast not in ut:
                continue
            g = ut.reindex(score.index)[contrast].fillna("")
            a, b = score[g.eq("case").values], score[g.eq("ref").values]
            if len(a) < 3 or len(b) < 3:
                continue
            p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
            d = a.mean() - b.mean()
            rows.append({"z": np.sign(d) * stats.norm.isf(max(p, 1e-300) / 2), "p": p, "effect": d,
                         "n_case": len(a), "n_ref": len(b), "region": reg, "cell_class": f"{s}>{r}",
                         "n_genes": n_pairs, "test": "ligand-receptor score (Mann-Whitney)"})
    return pd.DataFrame(rows), how


# ---------------------------------------------------------------------------------------------------------------------
# within-group communication (oktopy 0.9.0)
#
# Claims that compare communication inside one group of donors ("PDAO-1 loses adhesion signalling compared with
# MOL-A", "integrin signalling is the main route from fibroblasts to epithelium in PF lungs", "Krt8+ ADI cells have
# most pairs with fibroblasts") have contrast "within": no case-control test fits them. Each such claim gets a row in
# claims/communication_within.tsv:
#   claim_id
#   sender, receiver          a cell class (harmonised name) or "state:<name>" (an oktopy.states state, from the state
#                             pseudobulk); ";"-separated: averaged per unit over every sender x receiver; receiver
#                             "*" = every other class of the region
#   ref_sender, ref_receiver  the comparison (empty: the same as sender / receiver)
#   pairs                     ";"-separated tokens as in pick_pairs ("LAMA2", "NCAM-NCAM", "ITG"), or "statement" (the
#                             pairs the claim names), or empty (every pair of the resource)
#   ref_pairs                 empty: the same pairs; "rest": every other pair of the resource; or tokens
#   side                      both (mean of ligand in the sender and receptor in the receiver; default), ligand (the
#                             sender's ligands only) or receptor (the receiver's receptors only)
#   measure                   mean (mean log2 CPM over pairs; default) or share (the share of pairs expressed: every
#                             side scored >= 1 CPM; "count" is read as share, so pair sets of different sizes compare)
#   units                     empty: every unit; "<contrast>:case" or "<contrast>:ref": the units of one group
#   note
# Per unit (donor x region) the score of (sender, receiver, pairs) minus that of the reference; Wilcoxon signed-rank
# across units (at least 6). Positive z = the first more than the reference; the claim's direction orients it (down:
# the first less; none: more). Pairs whose ligand and receptor are both below 1 CPM in more than half of the units of
# either side are dropped. template_used: communication_within.

WITHIN_COLUMNS = ["claim_id", "sender", "receiver", "ref_sender", "ref_receiver", "pairs", "ref_pairs", "side",
                  "measure", "units", "note"]
MIN_UNITS = 6


@lru_cache(maxsize=1)
def within_specs():
    from oktopy import config as cfg
    f = cfg.REPO / "claims" / "communication_within.tsv"
    if not f.is_file():
        return {}
    t = pd.read_csv(f, sep="\t", dtype=str, comment="#", keep_default_na=False)
    t = t.reindex(columns=WITHIN_COLUMNS, fill_value="")
    return {r.claim_id: r._asdict() for r in t.itertuples(index=False)}


def _pairs_of(res, tokens, statement):
    tokens = str(tokens).strip()
    if not tokens:
        return res, "all pairs"
    if tokens == "statement":
        return pick_pairs(res, statement)
    return pick_pairs(res, " ".join(t.strip() for t in tokens.split(";")))


def state_logcpm(dataset, region, state, min_cells=20):
    """log2 CPM (genes x units "donor|region") of a state's pseudobulk in one region, units with >= min_cells cells."""
    from oktopy import states
    pb = states.state_pb(dataset)
    g = states.group_of(state)
    if pb is None or g is None:
        return None
    o = pb.obs
    sel = (o.group.astype(str).eq(g) & o.state.astype(str).eq(state) & o.region.astype(str).eq(region)
           & (pd.to_numeric(o.n_cells, errors="coerce") >= min_cells)).values
    if not sel.any():
        return None
    X = pb.X[np.where(sel)[0]]
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    lib = X.sum(1, keepdims=True)
    lib[lib == 0] = 1
    lc = np.log2(X / lib * 1e6 + 1).T
    units = (o.donor.astype(str) + "|" + o.region.astype(str)).values[sel]
    return pd.DataFrame(lc, index=pb.var_names, columns=units)


def within_test(ctx, dataset, regions, statement, logcpm, unit_table, available_classes, fname):
    """(rows DataFrame, how) for a claim in claims/communication_within.tsv, or (None, reason)."""
    spec = within_specs().get(str(ctx.claim_id))
    if spec is None:
        return None, "no row in claims/communication_within.tsv"
    from oktopy import retest
    res_path = _resource_path(retest.TESTS.get("communication"))
    if res_path is None:
        return None, "no ligand-receptor resource"
    res = resource(str(res_path))
    pa, how = _pairs_of(res, spec["pairs"], statement)
    if str(spec["ref_pairs"]).strip() == "rest":
        pb_ = res[~res.index.isin(pa.index)]
    elif str(spec["ref_pairs"]).strip():
        pb_, _ = _pairs_of(res, spec["ref_pairs"], statement)
    else:
        pb_ = pa
    side = spec["side"].strip() or "both"
    measure = spec["measure"].strip() or "mean"
    s1, r1 = spec["sender"].strip(), spec["receiver"].strip()
    s2, r2 = spec["ref_sender"].strip() or s1, spec["ref_receiver"].strip() or r1
    keep_units = None
    if spec["units"].strip():
        con, grp = (spec["units"].split(":") + ["case"])[:2]
        ut = unit_table(dataset)
        if ut is None or con not in ut:
            return None, f"no units for {spec['units']}"
        keep_units = set(ut.index[ut[con].astype(str).eq(grp.strip())])

    rows = []
    for reg in regions:
        cache = {}

        def lc(cell):
            if cell not in cache:
                cache[cell] = (state_logcpm(dataset, reg, cell[6:]) if cell.startswith("state:")
                               else logcpm(dataset, reg, fname(cell)))
            return cache[cell]

        def score(sender, receiver, pairs):
            """Per-unit score (Series) of one side of the comparison: the mean over the ";"-separated senders and
            receivers; receiver "*": every class of the region other than the senders."""
            snd = [x.strip() for x in sender.split(";") if x.strip()] or ["-"]
            recs = ([c for c in available_classes(dataset, reg) if c not in ["ALL"] + [fname(x) for x in snd]]
                    if receiver == "*" else [x.strip() for x in receiver.split(";") if x.strip()])
            parts = []
            for sender, rc in itertools.product(snd, recs):
                ls = lc(sender) if side != "receptor" else None
                lr = lc(rc) if side != "ligand" else None
                if (side != "receptor" and ls is None) or (side != "ligand" and lr is None):
                    continue
                cols = [x for x in (ls, lr) if x is not None]
                units = cols[0].columns
                for x in cols[1:]:
                    units = units.intersection(x.columns)
                if keep_units is not None:
                    units = units[units.isin(keep_units)]
                if len(units) < MIN_UNITS:
                    continue
                a = levels(ls, pairs.ligand)[units] if ls is not None else None
                b = levels(lr, pairs.receptor)[units] if lr is not None else None
                ok = np.ones(len(pairs), bool)
                if a is not None:
                    ok &= pairs.ligand.isin(a.index).values
                if b is not None:
                    ok &= pairs.receptor.isin(b.index).values
                if ok.sum() < MIN_PAIRS:
                    continue
                A = a.loc[pairs.ligand[ok]].to_numpy(float) if a is not None else None
                B = b.loc[pairs.receptor[ok]].to_numpy(float) if b is not None else None
                if measure in ("share", "count"):
                    on = np.ones((ok.sum(), len(units)), bool)
                    if A is not None:
                        on &= 2 ** A - 1 >= MIN_CPM
                    if B is not None:
                        on &= 2 ** B - 1 >= MIN_CPM
                    parts.append(pd.Series(on.mean(0).astype(float), index=units))
                    continue
                V = (A + B) / 2 if A is not None and B is not None else (A if A is not None else B)
                low = np.zeros(len(V), bool)
                for M in (A, B):
                    if M is not None:
                        low |= ((2 ** M - 1) < MIN_CPM).mean(1) > .5
                V = V[~low]
                if len(V) < MIN_PAIRS:
                    continue
                parts.append(pd.Series(V.mean(0), index=units))
            if not parts:
                return None
            return pd.concat(parts, axis=1).mean(1)

        x, y = score(s1, r1, pa), score(s2, r2, pb_)
        if x is None or y is None:
            continue
        u = x.index.intersection(y.index)
        d = (x[u] - y[u]).dropna()
        if len(d) < MIN_UNITS or np.allclose(d, 0):
            continue
        p = stats.wilcoxon(d, alternative="two-sided").pvalue
        z = np.sign(np.median(d)) * stats.norm.isf(max(p, 1e-300) / 2)
        rows.append({"region": reg, "cell_class": f"{s1}->{r1} vs {s2}->{r2}", "z": z, "p": p,
                     "effect": float(d.mean()), "n_case": len(d), "n_ref": 0,
                     "test": f"within-group communication ({side}, {measure}), Wilcoxon signed-rank over units"})
    note = f"{how}" + (f" vs {len(pb_)} reference pairs" if pb_ is not pa else "")
    return pd.DataFrame(rows), note
