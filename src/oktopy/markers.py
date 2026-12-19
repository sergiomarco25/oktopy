"""Marker records: the marker genes a paper says, in its text, that it used to identify its cell classes and
subclasses.

A marker record is shown in the atlas (dataset pages and cell-type pages) and served by the MCP server, never rated:
no verdict, certainty or score reads these records.

Files:
  claims/markers/<paper_id>.yaml        one list of records per paper, ids <paper_id>-M<nn> (format: claims/SCHEMA.md)
  claims/markers.yaml                   all records, written by `oktopy merge`
  claims/vocab/target_aliases.tsv       protein or old gene name -> gene symbol (alias, symbol, note)
  claims/vocab/subclass_descriptors.tsv the paper's descriptive name of a subclass -> its normalised descriptor (term,
                                        descriptor); path set by config/schema.toml [markers] descriptor_vocab
  config/schema.toml [markers]          version, required fields, level and species vocabularies, field descriptions

`check` holds every rule a project's records must meet (schema, ids, paper, class vocabulary, dataset ids, gene
symbols, descriptors); `oktopy merge` and the store call it, so the rules live in one place. `quote_problems` finds
each quote in the paper's full text (`oktopy markers quotes`). `tables` turns records into the store's three tables:
marker, marker_gene and marker_subclass_similarity (Jaccard of the gene sets of two subclass records of the same class
and species).

Usage:
  oktopy markers check                     the rules above (as `oktopy merge` runs them)
  oktopy markers fetch [PAPER...]          PMC full texts (NCBI efetch, JATS XML) into raw/fulltext/<paper>.xml
  oktopy markers quotes [--texts DIR] [PAPER...]   find every quote in its paper's full text (default raw/fulltext/)
Standard library plus PyYAML; jsonschema when present.
"""
from __future__ import annotations

import argparse
import csv
import html
import itertools
import re
import sys
import tomllib
import unicodedata
from pathlib import Path

import yaml

from oktopy import config as cfg

ROOT = cfg.REPO
MARKER_DIR = ROOT / "claims" / "markers"
MERGED = ROOT / "claims" / "markers.yaml"
FULLTEXT = cfg.RAW / "fulltext"

QUOTE_WORDS = 40
LIST_FIELDS = ("datasets", "genes")
# columns of the store's marker table, in this order (lists joined by ";")
COLUMNS = ["marker_id", "paper", "datasets", "level", "label", "data_label", "class", "parent", "descriptor",
           "descriptor_norm", "genes", "n_genes", "quote", "location", "species", "notes"]
GENE_COLUMNS = ["marker_id", "gene", "position"]
SIM_COLUMNS = ["marker_a", "marker_b", "class", "species", "jaccard", "n_shared", "shared"]
DEFAULT_REQUIRED = ["id", "paper", "level", "label", "class", "genes", "quote", "location", "species"]
DEFAULT_LEVELS = ["class", "subclass"]
DEFAULT_SPECIES = ["human", "mouse"]
DEFAULT_DESCRIPTORS = "claims/vocab/subclass_descriptors.tsv"
# classes of a harmonised schema that are no cell class a paper can name
NOT_A_CLASS = {"Unknown", "All", "ALL", "multiple"}


def as_list(v):
    if v is None or v == "":
        return []
    if isinstance(v, list):
        return [str(x).strip() for x in v if str(x).strip()]
    return [x.strip() for x in re.split(r"[;,]", str(v)) if x.strip()]


def settings(spec=None):
    """The project's [markers] table of config/schema.toml, with defaults for every key."""
    if spec is None:
        from oktopy import schema
        spec = schema.SPEC
    m = spec.get("markers", {})
    return dict(version=str(m.get("version", "1.0.0")), required=list(m.get("required", DEFAULT_REQUIRED)),
                levels=list(m.get("levels", DEFAULT_LEVELS)), species=list(m.get("species", DEFAULT_SPECIES)),
                descriptor_vocab=str(m.get("descriptor_vocab", DEFAULT_DESCRIPTORS)), text=dict(m.get("text", {})))


# ------------------------------------------------------------------ reading
def load(marker_dir=MARKER_DIR):
    """[(paper_id, records)] from claims/markers/<paper_id>.yaml, files in name order."""
    marker_dir = Path(marker_dir)
    if not marker_dir.is_dir():
        return []
    return [(f.stem, yaml.safe_load(f.read_text()) or []) for f in sorted(marker_dir.glob("*.yaml"))]


def load_merged(path=MERGED):
    path = Path(path)
    return (yaml.safe_load(path.read_text()) or []) if path.is_file() else []


def read_aliases(path=None):
    from oktopy import experiments
    return experiments.read_aliases(path or ROOT / "claims" / "vocab" / "target_aliases.tsv")


def read_descriptors(path=None, root=None):
    """{term (lower case): descriptor} from the descriptor vocabulary; every descriptor also maps to itself. None
    when the file is absent."""
    root = Path(root or ROOT)
    path = Path(path) if path else root / settings()["descriptor_vocab"]
    if not path.is_file():
        return None
    out = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            term, d = (r.get("term") or "").strip(), (r.get("descriptor") or "").strip()
            if term and d:
                out[term.lower()] = d
                out.setdefault(d.lower(), d)
    return out


def normalise_descriptor(term, descriptors):
    """The normalised descriptor of the paper's term ('' when none or not in the vocabulary)."""
    t = str(term or "").strip()
    return (descriptors or {}).get(t.lower(), "") if t else ""


def classes(root=None):
    """The project's class vocabulary: config/harmonise.toml cell_classes, else the claim schema's cell_type values,
    without Unknown and All."""
    root = Path(root or ROOT)
    f = root / "config" / "harmonise.toml"
    if f.is_file():
        cc = tomllib.loads(f.read_text()).get("cell_classes", [])
        if cc:
            return [c for c in cc if c not in NOT_A_CLASS]
    from oktopy import schema
    return [c for c in schema.VOCAB.get("cell_type", []) if c not in NOT_A_CLASS]


def known_datasets(root=None):
    """Dataset ids of the project: [pipeline] datasets and the `dataset` (else `cohort`) column of
    inventory/datasets.tsv."""
    root = Path(root or ROOT)
    out = set(cfg.DATASETS)
    f = root / "inventory" / "datasets.tsv"
    if f.is_file():
        with open(f, newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        for r in rows:
            v = (r.get("dataset") or "").strip() or (r.get("cohort") or "").strip()
            if v:
                out.add(v)
    return out


def known_papers(root=None):
    """Paper ids of inventory/papers.tsv (None when the file is absent)."""
    f = Path(root or ROOT) / "inventory" / "papers.tsv"
    if not f.is_file():
        return None
    with open(f, newline="") as fh:
        return {(r.get("paper_id") or "").strip() for r in csv.DictReader(fh, delimiter="\t")} - {""}


# ------------------------------------------------------------------ rules
def check(groups, *, classes, datasets, papers=None, aliases=None, descriptors=None, levels=DEFAULT_LEVELS,
          species=DEFAULT_SPECIES, validator=None):
    """Every rule of the marker records; returns [(item, field, problem)], empty when all hold.

    groups       [(paper_id, records)] as `load` returns them
    classes      the project's class vocabulary
    datasets     the project's dataset ids
    papers       paper ids of inventory/papers.tsv (None: not checked)
    aliases      {alias: symbol} of claims/vocab/target_aliases.tsv
    descriptors  {term: descriptor} of the descriptor vocabulary (None: no vocabulary file)
    validator    a jsonschema validator for one record (schema.marker_schema()), or None
    """
    problems = []
    add = lambda item, field, msg: problems.append((item, field, msg))  # noqa: E731
    classes, datasets, aliases = set(classes), set(datasets), aliases or {}
    seen = set()
    for pid, recs in groups:
        if not isinstance(recs, list):
            add(pid, "file", "not a YAML list")
            continue
        labels = {}
        for k, r in enumerate(recs, 1):
            if not isinstance(r, dict):
                add(f"{pid}[{k}]", "record", "not a mapping")
                continue
            mid = str(r.get("id") or f"{pid}-M?")
            if validator is not None:
                for e in validator.iter_errors(r):
                    add(mid, ".".join(map(str, e.path)) or "record", e.message[:160])
            if mid != f"{pid}-M{k:02d}":
                add(mid, "id", f"expected {pid}-M{k:02d} (ids are <paper>-M<nn>, numbered in order)")
            if mid in seen:
                add(mid, "id", "duplicate")
            seen.add(mid)
            if r.get("paper") != pid:
                add(mid, "paper", f"{r.get('paper')} != file {pid}")
            if papers is not None and pid not in papers:
                add(mid, "paper", f"{pid} is not in inventory/papers.tsv")
            if r.get("class") not in classes:
                add(mid, "class", f"'{r.get('class')}' not in the class vocabulary")
            if r.get("level") not in levels:
                add(mid, "level", f"'{r.get('level')}' not in {levels}")
            if r.get("species") not in species:
                add(mid, "species", f"'{r.get('species')}' not in {species}")
            for d in as_list(r.get("datasets")):
                if d not in datasets:
                    add(mid, "datasets", f"'{d}' is not a dataset of the project")
            genes = as_list(r.get("genes"))
            if not genes:
                add(mid, "genes", "no genes")
            for g in genes:
                if g in aliases:
                    add(mid, "genes", f"'{g}' is an alias: write the symbol {aliases[g] or '(see target_aliases.tsv)'}")
            for g in sorted({g for g in genes if genes.count(g) > 1}):
                add(mid, "genes", f"'{g}' listed twice")
            q = str(r.get("quote") or "").strip()
            if len(q.split()) > QUOTE_WORDS:
                add(mid, "quote", f"{len(q.split())} words (at most {QUOTE_WORDS})")
            if r.get("level") == "class":
                labels[str(r.get("label") or "").strip()] = mid
                if r.get("parent"):
                    add(mid, "parent", "a class record has no parent")
            elif r.get("level") == "subclass" and not str(r.get("parent") or "").strip():
                add(mid, "parent", "a subclass record names its class as the paper labels it")
            desc = str(r.get("descriptor") or "").strip()
            if desc:
                if r.get("level") != "subclass":
                    add(mid, "descriptor", "only subclass records have a descriptor")
                if descriptors is None:
                    add(mid, "descriptor", "no descriptor vocabulary (config/schema.toml [markers] descriptor_vocab)")
                elif not normalise_descriptor(desc, descriptors):
                    add(mid, "descriptor", f"'{desc}' not in the descriptor vocabulary")
    return problems


def check_project(root=None):
    """`check` on a project's files: claims/markers/, the class and dataset vocabularies, inventory/papers.tsv, the
    alias table, the descriptor vocabulary and config/schema.toml."""
    from oktopy import experiments, schema
    root = Path(root or ROOT)
    s = settings()
    return check(load(root / "claims" / "markers"), classes=classes(root), datasets=known_datasets(root),
                 papers=known_papers(root), aliases=read_aliases(root / "claims" / "vocab" / "target_aliases.tsv"),
                 descriptors=read_descriptors(root / s["descriptor_vocab"]), levels=s["levels"], species=s["species"],
                 validator=experiments.validator(schema.marker_schema()))


# ------------------------------------------------------------------ quotes against the full text
_BLOCK = re.compile(r"</?(?:p|title|sec|td|th|tr|caption|label|list-item|abstract|fig|table-wrap|ref|article-title|"
                    r"break|disp-quote|def|term)\b[^>]*>", re.I)


def text_of(path):
    """Plain text of a full text: JATS or other XML (tags dropped, block elements separated) or plain text."""
    s = Path(path).read_text(errors="replace")
    if Path(path).suffix.lower() in (".xml", ".nxml", ".html", ".htm"):
        s = _BLOCK.sub(" ", s)
        s = re.sub(r"<[^>]+>", "", s)
        s = html.unescape(s)
    return s


def norm_words(s):
    """Words of `s` for comparing a quote with a text: Unicode NFKC, lower case, every run of characters that are not
    letters or digits (spaces, punctuation, dashes, quotation marks) made one space; soft hyphens removed."""
    s = unicodedata.normalize("NFKC", str(s)).replace("\u00ad", "").lower()
    return " " + re.sub(r"[\W_]+", " ", s).strip() + " "


def quote_problems(records, texts):
    """[(item, field, problem)] for each record whose quote is not in its paper's text. texts: {paper: text}; a paper
    without a text is reported once."""
    problems, missing = [], set()
    normed = {p: norm_words(t) for p, t in texts.items()}
    for r in records:
        if not isinstance(r, dict):
            continue
        p, mid, q = r.get("paper"), r.get("id"), str(r.get("quote") or "").strip()
        if p not in normed:
            if p not in missing:
                problems.append((p, "quote", "no full text to check the quotes against"))
                missing.add(p)
            continue
        if not q:
            continue
        if "..." in q or "\u2026" in q:
            problems.append((mid, "quote", "an ellipsis: a quote is one passage, verbatim"))
        elif norm_words(q) not in normed[p]:
            problems.append((mid, "quote", "not found verbatim in the full text"))
    return problems


def read_texts(papers, texts_dir=FULLTEXT):
    """{paper: text} for the papers with a file <paper>.xml, .nxml or .txt in texts_dir."""
    out = {}
    for p in papers:
        for ext in (".xml", ".nxml", ".txt"):
            f = Path(texts_dir) / f"{p}{ext}"
            if f.is_file():
                out[p] = text_of(f)
                break
    return out


def fetch(papers, out_dir=FULLTEXT):
    """PMC full texts (NCBI efetch db=pmc, JATS XML; Europe PMC fails for author manuscripts) into out_dir/<paper>.xml.
    Returns {paper: status}. Kept out of git: most full texts may not be redistributed."""
    from oktopy import supplements
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ids, status = supplements.pmcids(papers), {}
    for p in papers:
        f = out_dir / f"{p}.xml"
        if f.is_file() and f.stat().st_size > 0:
            status[p] = "present"
            continue
        pmc = ids.get(p, "")
        if not pmc:
            status[p] = "not in PMC"
            continue
        try:
            b = supplements.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id="
                                + pmc.removeprefix("PMC"), 120)
        except Exception as e:  # noqa: BLE001
            status[p] = f"failed: {e}"
            continue
        if b"<body" not in b:
            status[p] = f"{pmc}: no body in the XML (abstract only)"
            continue
        f.write_bytes(b)
        status[p] = f"{pmc}: written"
    return status


# ------------------------------------------------------------------ store tables
def jaccard(a, b):
    a, b = set(a), set(b)
    return (len(a & b) / len(a | b)) if a | b else 0.0


def tables(records, descriptors=None):
    """(marker rows, marker_gene rows, marker_subclass_similarity rows) for the store. Similarity: every pair of
    subclass records of the same class and species (any paper), with the Jaccard of their gene sets, the number of
    shared genes and the shared genes (';')."""
    recs = [r for r in records if isinstance(r, dict) and r.get("id")]
    marker, gene = [], []
    for r in recs:
        genes = as_list(r.get("genes"))
        row = {}
        for k in COLUMNS:
            v = {"marker_id": r.get("id"), "descriptor_norm": normalise_descriptor(r.get("descriptor"), descriptors),
                 "n_genes": len(genes)}.get(k, r.get(k))
            row[k] = ";".join(as_list(v)) if k in LIST_FIELDS else ("" if v is None else v)
        marker.append(row)
        gene += [dict(marker_id=r["id"], gene=g, position=i) for i, g in enumerate(genes, 1)]
    sim = []
    subs = [r for r in recs if r.get("level") == "subclass"]
    for a, b in itertools.combinations(subs, 2):
        if a.get("class") != b.get("class") or a.get("species") != b.get("species"):
            continue
        ga, gb = as_list(a.get("genes")), as_list(b.get("genes"))
        shared = [g for g in ga if g in set(gb)]
        sim.append(dict(marker_a=a["id"], marker_b=b["id"], **{"class": a.get("class")}, species=a.get("species"),
                        jaccard=round(jaccard(ga, gb), 4), n_shared=len(shared), shared=";".join(shared)))
    return marker, gene, sim


def class_summary(marker_rows, min_papers=2, min_share=0.5):
    """Per class and species, the genes of the class-level records across papers: {class: {species: {n_papers,
    papers, genes: [[gene, n_papers, papers, datasets]] (most papers first, then the papers' order), consensus:
    [genes]}}}. Consensus: genes named by at least `min_share` of the papers that annotate the class (with a
    class-level record) and by at least `min_papers` of them. Rows as `tables` writes them (lists ';'-joined)."""
    out = {}
    for r in marker_rows:
        if r.get("level") != "class":
            continue
        s = out.setdefault(r["class"], {}).setdefault(r.get("species") or "", {"papers": [], "g": {}})
        if r["paper"] not in s["papers"]:
            s["papers"].append(r["paper"])
        for i, g in enumerate(as_list(r.get("genes"))):
            e = s["g"].setdefault(g, {"papers": [], "datasets": [], "first": (len(s["g"]), i)})
            if r["paper"] not in e["papers"]:
                e["papers"].append(r["paper"])
            e["datasets"] += [d for d in as_list(r.get("datasets")) if d not in e["datasets"]]
    for cls, by in out.items():
        for sp, s in by.items():
            n = len(s["papers"])
            genes = sorted(s["g"].items(), key=lambda kv: (-len(kv[1]["papers"]), kv[1]["first"]))
            need = max(min_papers, min_share * n)
            by[sp] = {"n_papers": n, "papers": s["papers"],
                      "genes": [[g, len(e["papers"]), e["papers"], e["datasets"]] for g, e in genes],
                      "consensus": [g for g, e in genes if len(e["papers"]) >= need]}
    return out


# ------------------------------------------------------------------ command line
def main(argv=None):
    ap = argparse.ArgumentParser(prog="oktopy markers", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("check", help="the rules of the marker records")
    f = sub.add_parser("fetch", help="PMC full texts into raw/fulltext/<paper>.xml")
    f.add_argument("papers", nargs="*")
    f.add_argument("--out", default=str(FULLTEXT))
    q = sub.add_parser("quotes", help="find every quote in its paper's full text")
    q.add_argument("papers", nargs="*")
    q.add_argument("--texts", default=str(FULLTEXT))
    a = ap.parse_args(argv)
    groups = load()
    paper_ids = getattr(a, "papers", None) or [p for p, _ in groups]
    if a.cmd == "check":
        problems = check_project()
    elif a.cmd == "fetch":
        for p, s in fetch(paper_ids, a.out).items():
            print(f"{p}\t{s}")
        return 0
    else:
        recs = [r for p, rs in groups if p in paper_ids and isinstance(rs, list) for r in rs]
        problems = quote_problems(recs, read_texts(paper_ids, a.texts))
        print(f"{len(recs)} quotes of {len(paper_ids)} papers checked against {a.texts}")
    for item, field, msg in problems:
        print(f"{item}\t{field}\t{msg}")
    print(f"{len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
