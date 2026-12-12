"""Translation between species for the cross-species tests (`oktopy tests species`). Opt-in: nothing here runs unless
`[tests.cross_species]` in config/project.toml names an `orthology` table or a `states` correspondence table.

Genes: `orthology = "raw/orthology/mgi/HOM_MouseHumanSequence.rpt"`. A claim's genes are translated to the dataset's
species through one-to-one orthologues only: a homology class (MGI "DB Class Key") with exactly one gene in each of
the two species, and no other one-to-one class for either gene (where MGI lists a gene in several, the partner with
the same symbol is kept, else none). Genes with no orthologue, or with several (one-to-many, many-to-many), are left out of the test and
named in its note; a gene is never matched by its spelling alone. The table may also be a TSV with one column per
species (`human`, `mouse`, ...), one row per pair; symbols that occur in more than one row are left out.

Cell states: `states = "config/state_correspondence.tsv"`, curated from the literature, columns
  state, species, counterpart, counterpart_species, relation, reference, note
relation is `same` (the same state in both species), `equivalent` (a state named differently that the literature
equates), `partial` (overlapping but not the same; tested, and the note says so) or `none` (no counterpart: the claim
is not testable in that species, with the reason). A state with several counterparts is tested against each, kept
apart. With the table, a state claim whose state is not listed is not testable in the other species.
"""
from functools import lru_cache
from pathlib import Path

import pandas as pd

from oktopy import config as cfg

ROOT = cfg.REPO
_MGI_SPECIES = {"human": "human", "mouse, laboratory": "mouse"}


def _cs():
    return (cfg.CONFIG.get("tests", {}) or {}).get("cross_species", {}) or {}


def _path(key):
    v = _cs().get(key, "")
    if not v:
        return None
    p = Path(v)
    if p.is_absolute():
        return p
    # relative to the repository; a path that exists only under the project's raw data folder resolves there
    return ROOT / p if (ROOT / p).exists() or not (cfg.RAW / p).exists() else cfg.RAW / p


def enabled():
    return _path("orthology") is not None


@lru_cache(maxsize=None)
def pairs(src, dst):
    """Upper-case symbol in species src -> symbol in species dst, one-to-one orthologues only."""
    f = _path("orthology")
    if f is None or not f.exists():
        raise FileNotFoundError(f"[tests.cross_species] orthology: {f} not found")
    t = pd.read_csv(f, sep="\t", dtype=str).fillna("")
    if "DB Class Key" in t.columns:  # MGI HOM_MouseHumanSequence.rpt / HOM_AllOrganism.rpt
        t = t.assign(sp=t["Common Organism Name"].map(_MGI_SPECIES)).dropna(subset=["sp"])
        t = t[t.sp.isin([src, dst])]
        n = t.groupby(["DB Class Key", "sp"]).size().unstack(fill_value=0)
        one = n.index[(n.get(src, 0) == 1) & (n.get(dst, 0) == 1)]
        t = t[t["DB Class Key"].isin(one)].pivot(index="DB Class Key", columns="sp", values="Symbol")
    else:
        t = t[[src, dst]]
        t = t[(t[src] != "") & (t[dst] != "")]
    return _unique(t[src], t[dst])


def _unique(a, b):
    """Pairs a -> b keeping only symbols with one partner on each side. A symbol in several one-to-one classes (MGI
    splits some families, e.g. human CLDN4 with mouse Cldn4 and with Cldn13) keeps the partner that carries the same
    symbol, which the nomenclature committees give to orthologues (HGNC, MGI), and is left out if none does."""
    t = pd.DataFrame({"a": a.values, "b": b.values})
    t["A"], t["B"] = t.a.str.upper(), t.b.str.upper()
    multi = t.A.duplicated(keep=False) | t.B.duplicated(keep=False)
    t = t[~multi | t.A.eq(t.B)]
    t = t[~t.A.duplicated(keep=False) & ~t.B.duplicated(keep=False)]
    return dict(zip(t.A, t.b))


def translate(genes, src, dst, candidates=lambda g: [g]):
    """Each gene's one-to-one orthologue in dst (or None). `candidates` gives spellings to try (aliases, renamings)."""
    p = pairs(src, dst)
    return {g: next((p[c.upper()] for c in candidates(g) if c.upper() in p), None) for g in genes}


def translate_sigs(sigs, src, dst, candidates=lambda g: [g]):
    """Signature rows with `gene` translated; rows without a one-to-one orthologue dropped. Returns (rows, note)."""
    if sigs is None or sigs.empty or src is None or dst is None or src == dst:
        return sigs, ""
    m = translate(list(dict.fromkeys(sigs.gene)), src, dst, candidates)
    out = sigs.assign(gene=sigs.gene.map(m)).dropna(subset=["gene"])
    lost = sorted(g for g, v in m.items() if v is None)
    note = f"genes by one-to-one {src}-{dst} orthologue: {len(m) - len(lost)} of {len(m)}"
    if lost:
        note += f"; no one-to-one orthologue: {', '.join(lost[:12])}{' ...' if len(lost) > 12 else ''}"
    return out, note


@lru_cache(maxsize=None)
def state_table():
    f = _path("states")
    if f is None:
        return None
    if not f.exists():
        raise FileNotFoundError(f"[tests.cross_species] states: {f} not found")
    t = pd.read_csv(f, sep="\t", dtype=str, comment="#").fillna("")
    need = {"state", "species", "counterpart", "counterpart_species", "relation", "reference"}
    if not need <= set(t.columns):
        raise ValueError(f"{f}: needs columns {sorted(need)}")
    bad = set(t.relation.str.strip()) - {"same", "equivalent", "partial", "none"}
    if bad:
        raise ValueError(f"{f}: unknown relation {sorted(bad)}")
    return t.apply(lambda c: c.str.strip())


def state_counterparts(state, src, dst):
    """None when no table is configured (states keep their names); else a list of (counterpart, relation, reference,
    note); an empty list means no counterpart is listed; a relation `none` row is returned with counterpart ""."""
    t = state_table()
    if t is None:
        return None
    r = t[t.state.eq(state) & t.species.isin([src, ""]) & t.counterpart_species.isin([dst, ""])]
    return [(x.counterpart if x.relation != "none" else "", x.relation, x.reference, getattr(x, "note", ""))
            for x in r.itertuples()]
