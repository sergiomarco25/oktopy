"""Claims about the shape of differential expression, tested on the DE cache (oktopy 0.8.0, opt-in with
[tests] landscape = true and claims/landscape.tsv).

Some claims are not about a gene but about the whole DE result: "95 % of DEGs change in one cell type only", "the most
DEGs are in excitatory neurons", "79 % of neuronal DEGs are down-regulated", "genes linked to cognition overlap with
those linked to pathology". They had no gene list and stayed untested. Every DE table they need is already in the DE
cache (results/de_cache/<dataset>/de/<region>__<class>__<contrast>.tsv.gz); a DEG is a gene with FDR < 0.05.

claims/landscape.tsv, one row per claim:
  claim_id        the claim
  metric          specific_share | top_class | share_down | overlap
  classes         ';'-separated harmonised classes (empty: the claim's own; for specific_share and top_class: every
                  class the dataset has, "ALL" excluded)
  target          top_class: the class claimed to have the most DEGs
  value           specific_share / share_down: the share the claim reports (0-1), kept as the effect to compare
  other_contrast  overlap: the second contrast (default: the claim's contrast)
  other_region    overlap: region of the second DE table (default: the same region)
  contrast        overlap (0.9.0, optional column): the first table's contrast (default: the claim's)
  region          overlap (0.9.0, optional column): the first table's region (default: each of the claim's regions);
                  e.g. late-stage genes in one region against early-stage genes in another
  note            free text

Metrics (one test per region; regions are joined by the usual weighted Stouffer z; the claim's direction is "up" for
every metric; share_down tests that most DEGs go down, or up when the claim's direction is "up"):
  specific_share  share of DEGs that are DEGs in one class only, against one half (binomial): most DEGs specific gives
                  z > 0; the share random draws would give (N_PERM) is reported, not tested
  top_class       DEGs of the target class against an even split over the classes (binomial); reproduced only if
                  the target also has the most DEGs
  share_down      share of the classes' DEGs with logFC < 0 against one half (binomial); positive z = more down
  overlap         DEGs of the two tables (same class), Fisher's exact test over the genes tested in both
template_used: de_landscape. Every row reports the observed value as `effect`.
"""
import re
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy import stats

from oktopy import config as cfg

ROOT = cfg.REPO
FILE = ROOT / "claims" / "landscape.tsv"
FDR = 0.05
N_PERM = 500
METRICS = {"specific_share", "top_class", "share_down", "overlap"}


@lru_cache(maxsize=1)
def specs():
    if not FILE.exists():
        return {}
    d = pd.read_csv(FILE, sep="\t", dtype=str, keep_default_na=False)
    bad = sorted(set(d.metric) - METRICS)
    if bad:
        raise SystemExit(f"claims/landscape.tsv: unknown metric(s) {bad} (known: {sorted(METRICS)})")
    return {r.claim_id: r._asdict() for r in d.itertuples(index=False)}


def classes_in(de_dir, region, contrast):
    pat = re.compile(rf"^{re.escape(region)}__(.+)__{re.escape(contrast)}\.tsv\.gz$")
    return sorted(m.group(1) for f in de_dir.glob(f"{region}__*__{contrast}.tsv.gz") if (m := pat.match(f.name)))


def _deg(t):
    return set(t.index[t.padj.astype(float) < FDR])


def _z(p, sign):
    return float(np.sign(sign) * stats.norm.isf(max(p, 1e-300) / 2)) if np.isfinite(p) else np.nan


def specific_share(tables, rng):
    """Share of DEGs that are DEGs in one class only, tested against one half (binomial): positive z when most DEGs
    are specific, which is what such claims say. The share expected if each class's DEGs were drawn at random from its
    tested genes (N_PERM draws) is reported in `test` for context only: with few DEGs per class it is close to 1, so
    testing against it would call almost any real, partly shared response "not specific"."""
    degs = {c: _deg(t) for c, t in tables.items()}
    allg = set().union(*degs.values())
    if len(degs) < 2 or len(allg) < 10:
        return None
    count = pd.Series([g for s in degs.values() for g in s]).value_counts()
    k = int((count == 1).sum())
    obs = k / len(count)
    universes = {c: np.array(t.index) for c, t in tables.items()}
    null = []
    for _ in range(N_PERM):
        draw = [g for c, u in universes.items() for g in rng.choice(u, size=min(len(degs[c]), len(u)), replace=False)]
        cnt = pd.Series(draw).value_counts()
        null.append(float((cnt == 1).mean()) if len(cnt) else np.nan)
    null = np.array([x for x in null if np.isfinite(x)])
    p = stats.binomtest(k, len(count), .5).pvalue
    return {"z": _z(p, k - len(count) / 2), "p": p, "effect": obs, "n_genes": len(count),
            "test": f"share of DEGs in one class only vs one half (binomial); {k} of {len(count)}, "
                    f"random draws give {null.mean():.2f}" if len(null) else ""}


def top_class(tables, target):
    if not tables:
        return None
    n = {c: len(_deg(t)) for c, t in tables.items()}
    tot = sum(n.values())
    if target not in n or tot < 10 or len(n) < 2:
        return None
    p = stats.binomtest(n[target], tot, 1 / len(n)).pvalue
    z = _z(p, n[target] - tot / len(n))
    r = {"z": z, "p": p, "effect": n[target] / tot, "n_genes": tot,
         "test": f"DEGs of {target} vs an even split (binomial); top: {max(n, key=n.get)}"}
    r["is_top"] = n[target] == max(n.values())
    return r


def share_down(tables):
    if not tables:
        return None
    lfc = pd.concat([t.loc[sorted(_deg(t)), "logFC"].astype(float) for t in tables.values()])
    if len(lfc) < 10:
        return None
    k = int((lfc < 0).sum())
    p = stats.binomtest(k, len(lfc), .5).pvalue
    return {"z": _z(p, k - len(lfc) / 2), "p": p, "effect": k / len(lfc), "n_genes": len(lfc),
            "test": "share of DEGs down vs one half (binomial)"}


def overlap(t1, t2):
    u = t1.index.intersection(t2.index)
    a, b = _deg(t1) & set(u), _deg(t2) & set(u)
    if len(a) < 5 or len(b) < 5:
        return None
    both = len(a & b)
    table = [[both, len(a) - both], [len(b) - both, len(u) - len(a | b)]]
    odds, p = stats.fisher_exact(table)
    return {"z": _z(p, np.log(odds) if odds > 0 else -1), "p": p, "effect": both / max(1, min(len(a), len(b))),
            "n_genes": len(u), "test": f"DEG overlap (Fisher): {both} shared of {len(a)} and {len(b)}"}


def landscape_test(ctx, dataset, regions, classes, de_table, de_dir, rng):
    """(rows DataFrame, expected sign) or (None, reason) for a claim listed in claims/landscape.tsv."""
    spec = specs().get(str(ctx.claim_id))
    if spec is None:
        return None, None
    con = str(ctx.contrast).split("+")[0]
    norm = lambda c: c.replace(" ", "_").replace("(", "").replace(")", "")
    want = [norm(c) for c in spec.get("classes", "").split(";") if c] or [c for c in classes if c != "ALL"]
    # share_down: z > 0 means most DEGs go down; a claim that most go up expects z < 0
    exp = -1 if spec["metric"] == "share_down" and str(ctx.direction).strip() in ("up", "enriched") else 1
    rows = []
    for reg in regions:
        if spec["metric"] == "overlap":
            c1, r1 = spec.get("contrast") or con, spec.get("region") or reg
            if spec.get("region") and reg != regions[0]:
                continue  # a fixed first region: one test, not one per claimed region
            c2 = spec.get("other_contrast") or c1
            r2 = spec.get("other_region") or r1
            for cls in (want or ["ALL"]):
                t1, t2 = de_table(dataset, r1, cls, c1), de_table(dataset, r2, cls, c2)
                if t1 is None or t2 is None:
                    continue
                r = overlap(t1, t2)
                if r is not None:
                    rows.append({**r, "region": r1, "cell_class": cls,
                                 "n_case": np.nan, "n_ref": np.nan})
            continue
        use = [c for c in classes_in(de_dir(dataset), reg, con) if c != "ALL"]
        if spec.get("classes"):
            use = [c for c in use if c in want]
        elif spec["metric"] == "share_down" and want:
            use = [c for c in use if c in want]
        tables = {c: t for c in use if (t := de_table(dataset, reg, c, con)) is not None}
        if spec["metric"] == "specific_share":
            r = specific_share(tables, rng)
        elif spec["metric"] == "top_class":
            r = top_class(tables, norm(spec.get("target", "")))
        else:
            r = share_down(tables)
        if r is not None:
            rows.append({**r, "region": reg, "cell_class": ";".join(sorted(tables)), "n_case": np.nan, "n_ref": np.nan})
    return pd.DataFrame(rows), exp
