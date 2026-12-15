"""Named gene sets for claims that name a process but give no genes (oktopy 0.8.0, opt-in).

A claim such as "unfolded protein response genes are up-regulated in neurons of cases" names a process, not a gene list,
so the re-tests had nothing to score and the claim stayed untested. With a gene-set library the claim gets the genes
of the named set(s), and the usual donor-level signature-score test runs on them (oktopy.retest.donor_score_test).

Switch on in config/project.toml:
  [tests]
  genesets = { GO_BP = "{data_root}/raw/genesets/c5.go.bp.v2024.1.Hs.symbols.gmt",
               Reactome = "{data_root}/raw/genesets/c2.cp.reactome.v2024.1.Hs.symbols.gmt",
               Hallmark = "{data_root}/raw/genesets/h.all.v2024.1.Hs.symbols.gmt" }
Each value is a GMT file (one set per line: name, description, genes ...). Paths may use {repo} and {data_root};
relative paths are relative to the project folder.

Curation: claims/geneset_claims.tsv, one row per claim:
  claim_id   the claim
  sets       ';'-separated LIBRARY:SET_NAME (e.g. GO_BP:GOBP_RESPONSE_TO_UNFOLDED_PROTEIN); several sets are joined
             into one gene list
  note       why these sets (free text, shown with the test)
A claim's own genes (claims/signatures_all.tsv.gz) always win: listed claims that already have signature rows keep
them, and the sets are not added. Sets outside MIN_SIZE..MAX_SIZE genes are refused (a warning names them).
The expected direction of every set gene is the claim's direction (kind pathway_genes).

  oktopy genesets suggest [--top 5] [--all]   candidate sets for each claim without genes, by word overlap between
                                              the claim's statement and the set names (to help curation; nothing is
                                              written). --all: every claim, not only the untested ones.
  oktopy genesets check                       resolves claims/geneset_claims.tsv and prints each claim's gene count
"""
import argparse
import re
import sys
from functools import lru_cache
from pathlib import Path

import pandas as pd

from oktopy import config as cfg

ROOT = cfg.REPO
TESTS = cfg.CONFIG.get("tests", {})
LIBRARIES = dict(TESTS.get("genesets", {}) or {})
CLAIMS_FILE = ROOT / "claims" / "geneset_claims.tsv"
MIN_SIZE, MAX_SIZE = 5, 500
STOP = set("""a an and are as at be by for from in into is of on or the to with within without across between both
their its than that this these those which while whereas also more most less many genes gene expression expressed
increased decreased up down upregulated downregulated up-regulated down-regulated regulated higher lower changes
change cells cell type types disease patients control controls compared vs versus associated shows show
signature signatures programme program pathway pathways process processes module modules enriched enrichment""".split())


def enabled():
    return bool(LIBRARIES) and CLAIMS_FILE.exists()


def _resolve(p):
    p = Path(str(p).format(repo=ROOT, data_root=cfg.DATA_ROOT)).expanduser()
    return p if p.is_absolute() else ROOT / p


@lru_cache(maxsize=None)
def library(name):
    """{set name: [genes]} of one configured library."""
    if name not in LIBRARIES:
        raise SystemExit(f"[tests] genesets has no library '{name}' (have: {', '.join(LIBRARIES) or 'none'})")
    out = {}
    for line in _resolve(LIBRARIES[name]).read_text().splitlines():
        f = line.rstrip("\n").split("\t")
        if len(f) > 2:
            out[f[0]] = list(dict.fromkeys(g for g in f[2:] if g))
    return out


def resolve(sets):
    """Genes of ';'-separated LIBRARY:SET entries, in order, unique; raises on an unknown or ill-sized set."""
    genes = []
    for s in [x.strip() for x in str(sets).split(";") if x.strip()]:
        lib, _, name = s.partition(":")
        g = library(lib).get(name)
        if g is None:
            raise KeyError(f"gene set {s} not found")
        if not MIN_SIZE <= len(g) <= MAX_SIZE:
            raise ValueError(f"gene set {s} has {len(g)} genes (allowed {MIN_SIZE}-{MAX_SIZE})")
        genes += g
    return list(dict.fromkeys(genes))


def claim_sets():
    """claims/geneset_claims.tsv (empty frame when absent)."""
    if not CLAIMS_FILE.exists():
        return pd.DataFrame(columns=["claim_id", "sets", "note"])
    return pd.read_csv(CLAIMS_FILE, sep="\t", dtype=str, keep_default_na=False)


def signature_rows(have):
    """Signature rows (the columns of oktopy.retest.signatures) for curated claims not in `have` (claim ids that
    already have rows). Problems are printed, never fatal: the claim then stays without genes."""
    if not enabled():
        return pd.DataFrame()
    rows = []
    for r in claim_sets().itertuples():
        if r.claim_id in have:
            continue
        try:
            genes = resolve(r.sets)
        except (KeyError, ValueError) as e:
            print(f"[genesets] {r.claim_id}: {e}", file=sys.stderr)
            continue
        sid = "geneset:" + r.sets.replace(" ", "")[:200]
        rows += [{"signature_id": sid, "paper": r.claim_id.split("-")[0], "claim_ids": r.claim_id, "claim_id": r.claim_id,
                  "kind": "pathway_genes", "cell_type": "", "gene": g, "gene_reported": g, "variant": ""} for g in genes]
    return pd.DataFrame(rows)


def _words(text):
    return {w for w in re.findall(r"[a-z0-9]+", str(text).lower().replace("-", " ")) if len(w) > 2 and w not in STOP}


def suggest(statement, top=5):
    """(library, set, score) candidates for a statement: share of the set name's words found in the statement."""
    want = _words(statement)
    out = []
    for lib in LIBRARIES:
        for name, genes in library(lib).items():
            if not MIN_SIZE <= len(genes) <= MAX_SIZE:
                continue
            w = _words(re.sub(r"^(GOBP|REACTOME|HALLMARK|GOMF|GOCC|KEGG|WP)_", "", name).replace("_", " "))
            if not w:
                continue
            hit = len(w & want)
            if hit:
                out.append((lib, name, round(hit / len(w), 3), hit, len(genes)))
    out.sort(key=lambda x: (-x[3], -x[2], x[4]))
    return out[:top]


def main(argv=None):
    ap = argparse.ArgumentParser(prog="oktopy genesets")
    ap.add_argument("cmd", choices=["suggest", "check"])
    ap.add_argument("--top", type=int, default=5)
    ap.add_argument("--all", action="store_true")
    a = ap.parse_args(argv)
    if not LIBRARIES:
        raise SystemExit("no [tests] genesets libraries in config/project.toml")
    if a.cmd == "check":
        for r in claim_sets().itertuples():
            try:
                print(f"{r.claim_id}\t{len(resolve(r.sets))} genes\t{r.sets}")
            except (KeyError, ValueError) as e:
                print(f"{r.claim_id}\tERROR\t{e}")
        return 0
    import yaml
    claims = yaml.safe_load((ROOT / "claims" / "claims.yaml").read_text()) or []
    from oktopy.retest import signatures
    have = set(signatures().claim_id)
    for c in claims:
        if not a.all and (c["id"] in have or c.get("genes")):
            continue
        sug = suggest(c.get("statement", ""), a.top)
        if sug:
            print(f"{c['id']}\t{str(c.get('statement', ''))[:120]}")
            for lib, name, share, hit, n in sug:
                print(f"\t{lib}:{name}\t{hit} words ({share:.0%} of the name)\t{n} genes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
