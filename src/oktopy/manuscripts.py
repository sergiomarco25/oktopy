"""Annotated manuscripts: each paper's text with the sentences its claims come from highlighted, coloured by the
claim's rating, and a note beside each one with what the re-tests found (oktopy engine).

    oktopy manuscripts --fetch            licence of every paper (Europe PMC) and, where the licence allows reuse,
                                          its full text (JATS XML) into <work>/raw/manuscripts/
    oktopy manuscripts [PAPER ...]        one page per paper, reports/papers/<paper>.html, and reports/papers/index.html
    oktopy manuscripts --public --db STORE --out docs/papers
                                          the same for a public release (its store, private papers left out)

Full text only where the licence allows adapted copies to be shared: CC BY, CC BY-SA, CC BY-NC, CC BY-NC-SA, CC0
(the page names the licence, the authors and the changes made). Other papers (no licence, no-derivatives, not open
access) get a notes page: each claim in the order of the paper, with its short quote (at most 15 words, as
extracted), where it is in the paper, and a link to the publisher's article.

How claims are placed: the claim's quote is searched in the paper's sentences (exact after normalising case,
punctuation and dashes; else the sentence holding at least 75 % of the quote's words); when the quote occurs more
than once, the occurrence in the section the claim's location names (abstract, results, discussion, figure) is
the main one. Sentences elsewhere that name the claim's genes together with its cell type are marked as related.
Claims that cannot be placed are listed at the end of the page.
"""
import argparse
import csv
import datetime as dt
import html
import json
import re
import sqlite3
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

from oktopy import config as cfg

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
REUSE = {"cc by", "cc by-sa", "cc by-nc", "cc by-nc-sa", "cc0"}   # adapted copies may be shared (not -nd)
TEMPLATE = Path(__file__).parent / "manuscript_template.html"
ABBREV = re.compile(r"(?:\b(?:Fig|Figs|Ref|Refs|al|e\.g|i\.e|vs|approx|Suppl|Supp|ca|cf|No|Eq|Dr|St|Ext|resp)\.|"
                    r"\b[A-Z]\.)$")


def licence_allows(lic):
    return (lic or "").strip().lower() in REUSE


# ------------------------------------------------------------------ fetch
def _get(url, tries=3):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "oktopy"})
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read()
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(2 * (i + 1))


def lookup(pmid="", doi=""):
    """Europe PMC record of a paper: pmcid, licence, open access."""
    q = f"EXT_ID:{pmid} AND SRC:MED" if pmid else f'DOI:"{doi}"'
    url = f"{EPMC}/search?" + urllib.parse.urlencode({"query": q, "resultType": "core", "format": "json"})
    res = json.loads(_get(url))["resultList"]["result"]
    r = res[0] if res else {}
    return {"pmcid": r.get("pmcid") or "", "licence": (r.get("license") or "").lower(),
            "open_access": r.get("isOpenAccess") == "Y"}


def _papers():
    f = cfg.REPO / "inventory" / "papers.tsv"
    with f.open() as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t")]


def fetch(papers, out_dir):
    """Licence of each paper and, where it allows reuse, its full text. Writes index.tsv and one SOURCE line each."""
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for p in papers:
        pid = p.get("paper_id") or p.get("id")
        pmid = str(p.get("pmid") or "").split(".")[0].strip()
        try:
            r = lookup(pmid, p.get("doi", ""))
        except Exception as e:  # network: record and go on
            r = {"pmcid": "", "licence": "", "open_access": False, "error": str(e)[:120]}
        r["full_text"] = ""
        if r["pmcid"] and licence_allows(r["licence"]):
            f = out_dir / f"{pid}.xml"
            if not f.exists():
                try:
                    f.write_bytes(_get(f"{EPMC}/{r['pmcid']}/fullTextXML"))
                except Exception as e:
                    r["error"] = f"full text: {str(e)[:100]}"
            r["full_text"] = f.name if f.exists() else ""
        rows.append({"paper": pid, "pmid": pmid, "doi": p.get("doi", ""), **r,
                     "fetched": dt.date.today().isoformat()})
        print(f"{pid:22s} {r['pmcid'] or '-':12s} {r['licence'] or 'no licence':12s} "
              f"{'full text' if r['full_text'] else 'notes only'}")
    with (out_dir / "index.tsv").open("w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    (out_dir / "SOURCE.txt").write_text(
        f"Europe PMC REST API ({EPMC}): search (licence, open access) and fullTextXML (JATS), "
        f"{dt.date.today().isoformat()}. Full text fetched only for {', '.join(sorted(REUSE))}.\n")
    return rows


# ------------------------------------------------------------------ JATS -> blocks of sentences
def _text(el, drop_bibr=True):
    """Text of an element: citations to references dropped, figure and table references kept."""
    parts = []

    def walk(e):
        if e.tag in ("table-wrap", "table", "supplementary-material", "fn", "disp-formula", "inline-formula",
                     "alternatives", "graphic"):
            if e.tail:
                parts.append(e.tail)
            return
        if e.tag == "xref" and drop_bibr and e.get("ref-type") == "bibr":
            if e.tail:
                parts.append(e.tail)
            return
        if e.text:
            parts.append(e.text)
        for c in e:
            walk(c)
        if e.tail:
            parts.append(e.tail)

    if el.text:
        parts.append(el.text)
    for c in el:
        walk(c)
    s = "".join(parts)
    s = re.sub(r"\[\s*[,;–\-\s]*\]|\(\s*[,;–\-\s]*\)", "", s)  # brackets left empty by dropped citations
    s = re.sub(r"\s+([,.;:])", r"\1", s)
    return re.sub(r"\s+", " ", s).strip()


def sentences(text):
    """Split a paragraph into sentences, keeping abbreviations (Fig., e.g., et al.) and decimals together."""
    out = []
    for piece in re.split(r"(?<=[.!?])\s+(?=[A-Z0-9(\[“\"])", text):
        if out and ABBREV.search(out[-1]):
            out[-1] += " " + piece
        else:
            out.append(piece)
    return [s for s in (x.strip() for x in out) if s]


def parse_jats(path):
    root = ET.parse(path).getroot()
    meta = root.find(".//article-meta")
    title = _text(meta.find(".//article-title")) if meta is not None and meta.find(".//article-title") is not None else ""
    authors = []
    for c in root.iterfind(".//contrib-group/contrib[@contrib-type='author']"):
        sn, gn = c.findtext(".//surname") or "", c.findtext(".//given-names") or ""
        if sn:
            authors.append(f"{gn} {sn}".strip())
        elif c.findtext(".//collab"):
            authors.append(c.findtext(".//collab"))
    lic = root.find(".//permissions/license")
    lic_text = _text(lic) if lic is not None else ""
    lic_url = (lic.get("{http://www.w3.org/1999/xlink}href") if lic is not None else "") or ""
    if not lic_url and lic is not None:
        for e in lic.iter():
            h = e.get("{http://www.w3.org/1999/xlink}href")
            if h and "creativecommons" in h:
                lic_url = h
                break
    blocks = []

    def para(el, section):
        t = _text(el)
        if t:
            blocks.append({"k": "p", "sec": section, "s": sentences(t)})

    def sec(el, level, section):
        t = el.find("title")
        name = _text(t) if t is not None else ""
        if name:
            blocks.append({"k": "h", "lv": level, "t": name})
        section = section or name
        for c in el:
            if c.tag == "p":
                para(c, section)
            elif c.tag == "sec":
                sec(c, level + 1, section)
            elif c.tag == "list":
                for it in c.iterfind(".//list-item"):
                    for p in it.iterfind("p"):
                        para(p, section)
            elif c.tag == "fig":
                fig(c, section)
            elif c.tag in ("boxed-text",):
                for p in c.iter("p"):
                    para(p, section)

    def fig(el, section):
        lab = el.findtext("label") or "Figure"
        cap = el.find("caption")
        if cap is None:
            return
        s = []
        for c in cap:
            if c.tag in ("title", "p"):
                s += sentences(_text(c))
        if s:
            blocks.append({"k": "fig", "sec": "figure", "lab": lab.strip(), "s": s})

    for ab in root.iterfind(".//article-meta/abstract"):
        if ab.get("abstract-type") in ("graphical", "teaser", "toc"):
            continue
        name = "Abstract" if ab.get("abstract-type") in (None, "", "summary") else ab.get("abstract-type").title()
        blocks.append({"k": "h", "lv": 1, "t": name})
        for c in ab:
            if c.tag == "p":
                para(c, "abstract")
            elif c.tag == "sec":
                sec(c, 2, "abstract")
    body = root.find("body")
    if body is not None:
        for c in body:
            if c.tag == "sec":
                sec(c, 1, "")
            elif c.tag == "p":
                para(c, "")
            elif c.tag == "fig":
                fig(c, "figure")
    floats = root.find("floats-group")
    if floats is not None:
        for f in floats.iter("fig"):
            fig(f, "figure")
    j = root.findtext(".//journal-title") or ""
    year = root.findtext(".//pub-date/year") or ""
    doi = root.findtext(".//article-id[@pub-id-type='doi']") or ""
    pmcid = root.findtext(".//article-id[@pub-id-type='pmcid']") or root.findtext(".//article-id[@pub-id-type='pmc']") or ""
    return {"title": title, "authors": authors, "journal": j, "year": year, "doi": doi, "pmcid": pmcid,
            "licence_text": lic_text, "licence_url": lic_url, "blocks": blocks}


# ------------------------------------------------------------------ placing claims
def norm(s):
    s = (s or "").lower().replace("’", "'").replace("‘", "'").replace("“", '"').replace("”", '"')
    s = re.sub(r"[‐-―−]", "-", s)
    return re.sub(r"\s+", " ", re.sub(r"[^a-z0-9α-ω+\-]+", " ", s)).strip()


def _sec_kind(block):
    s = (block.get("sec") or "").lower()
    return ("abstract" if "abstract" in s or "summary" in s else "figure" if block["k"] == "fig" else
            "discussion" if "discussion" in s or "conclusion" in s else "methods" if "method" in s else "results")


def _loc_kinds(location):
    l = (location or "").lower()
    kinds = [k for k, pat in (("abstract", r"abstract|summary"), ("results", r"result"),
                              ("discussion", r"discussion|conclusion"), ("figure", r"fig"),
                              ("methods", r"method")) if re.search(pat, l)]
    return kinds or ["results"]


def place(blocks, claims):
    """sentence address (block, sentence) -> claims; main, related and unplaced claim ids."""
    sents = [(bi, si, norm(s)) for bi, b in enumerate(blocks) if b["k"] != "h" for si, s in enumerate(b["s"])]
    main, related, unplaced = {}, {}, []
    for c in claims:
        q = norm(c.get("quote"))
        hits = [(bi, si) for bi, si, s in sents if q and q in s] if len(q) > 8 else []
        if not hits and q:
            qt = set(q.split())
            best = max(((len(qt & set(s.split())) / len(qt), bi, si) for bi, si, s in sents), default=(0, 0, 0))
            if best[0] >= 0.75 and len(qt) >= 4:
                hits = [(best[1], best[2])]
        if not hits:
            unplaced.append(c["id"])
            continue
        want = _loc_kinds(c.get("location"))
        hits.sort(key=lambda h: (want.index(_sec_kind(blocks[h[0]])) if _sec_kind(blocks[h[0]]) in want else 9, h))
        main[c["id"]] = hits
        # related: other sentences naming the claim's genes with its cell type (or two of its genes)
        genes = {g.lower() for g in c.get("genes", []) if len(g) > 2}
        cells = {w.rstrip("s") for t in c.get("cell_types", []) for w in norm(t).split() if len(w) > 3}
        rel = []
        if genes:
            for bi, si, s in sents:
                if (bi, si) in hits or _sec_kind(blocks[bi]) == "methods":
                    continue
                w = set(s.split())
                g = len(genes & w)
                if g >= 2 or (g and any(x in s for x in cells)):
                    rel.append((bi, si))
        related[c["id"]] = rel[:4]
    return main, related, unplaced


# ------------------------------------------------------------------ claim notes from the store
def claim_notes(db, paper):
    con = sqlite3.connect(db)
    con.row_factory = sqlite3.Row
    have = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    out = {}
    for r in con.execute("SELECT * FROM claim WHERE paper = ? ORDER BY rank, claim_id", (paper,)):
        out[r["claim_id"]] = {
            "id": r["claim_id"], "statement": r["statement"], "quote": r["quote"], "location": r["location"],
            "verdict": r["verdict"] or "Untested", "certainty": r["certainty"] or "", "centrality": r["centrality"],
            "cell_types": [x.strip() for x in (r["cell_types"] or "").split(";") if x.strip()],
            "genes": [x.strip() for x in (r["genes"] or "").split(";") if x.strip()],
            "direction": r["direction"], "contrast": r["contrast"], "organisms": r["organisms"],
            "reasons": r["reasons"] or "", "tests": [], "groups": {}, "statements": []}
    if not out:
        return out
    ids = list(out)
    qm = ",".join("?" * len(ids))
    ds_species = {d: o for d, o in con.execute("SELECT dataset, organism FROM dataset")}
    for r in con.execute(f"SELECT claim_id, dataset, role, outcome, z FROM claim_dataset WHERE claim_id IN ({qm})", ids):
        out[r[0]]["tests"].append({"d": r[1], "role": r[2], "o": r[3], "sp": ds_species.get(r[1], "")})
    if "claim_dataset_species" in have:
        for r in con.execute(f"SELECT claim_id, dataset, outcome, contrast FROM claim_dataset_species "
                             f"WHERE claim_id IN ({qm})", ids):
            out[r[0]]["tests"].append({"d": r[1], "role": "other_species", "o": r[2], "sp": ds_species.get(r[1], ""),
                                       "con": r[3]})
    if "claim_group" in have:
        for r in con.execute(f"SELECT claim_id, grouping, grp, k, call FROM claim_group WHERE claim_id IN ({qm})", ids):
            out[r[0]]["groups"].setdefault(r[1], []).append({"g": r[2], "k": r[3], "call": r[4]})
    if "synthesis_member" in have:
        for r in con.execute(f"SELECT m.claim_id, s.statement_id, COALESCE(s.short, s.statement), s.verdict, m.stance "
                             f"FROM synthesis_member m JOIN synthesis_statement s USING (statement_id) "
                             f"WHERE m.claim_id IN ({qm})", ids):
            out[r[0]]["statements"].append({"id": r[1], "t": r[2], "v": r[3], "stance": r[4]})
    con.close()
    return out


def paper_meta(db, paper):
    con = sqlite3.connect(db)
    r = con.execute("SELECT first_author, year, title, journal_or_preprint, doi FROM source WHERE paper_id = ?",
                    (paper,)).fetchone()
    con.close()
    if not r:
        return {}
    y = r[1]
    if isinstance(y, (bytes, bytearray)):
        y = int.from_bytes(y[:8], "little", signed=True)
    try:
        y = str(int(float(y)))
    except (TypeError, ValueError):
        y = str(y or "")
    return {"first_author": r[0] or "", "year": y, "title": r[2] or "", "journal": r[3] or "", "doi": r[4] or ""}


# ------------------------------------------------------------------ pages
def build_page(paper, db, raw_dir, index_rows, atlas_href):
    notes = claim_notes(db, paper)
    meta = paper_meta(db, paper)
    row = index_rows.get(paper, {})
    xml = raw_dir / f"{paper}.xml"
    doc = {"paper": paper, "meta": meta, "atlas": atlas_href, "claims": notes, "licence": row.get("licence", ""),
           "pmcid": row.get("pmcid", ""), "generated": dt.date.today().isoformat(),
           "field": cfg.PROJECT.get("title", "")}
    if xml.exists() and licence_allows(row.get("licence")):
        j = parse_jats(xml)
        main, related, unplaced = place(j["blocks"], list(notes.values()))
        doc.update(mode="full", blocks=j["blocks"], authors=j["authors"], journal=j["journal"] or meta.get("journal"),
                   year=j["year"] or meta.get("year"), licence_text=j["licence_text"], licence_url=j["licence_url"],
                   title=j["title"] or meta.get("title"),
                   main={k: v for k, v in main.items()}, related=related, unplaced=unplaced)
    else:
        doc.update(mode="notes", title=meta.get("title", paper), authors=[], journal=meta.get("journal", ""),
                   year=meta.get("year", ""), reason=("not open access" if not row.get("open_access") or
                                                      row.get("open_access") in ("False", "0") else
                                                      f"licence {row.get('licence') or 'not stated'} does not allow "
                                                      "adapted copies"))
    return doc


def render(doc, template=TEMPLATE):
    page = Path(template).read_text()
    title = f"{doc['meta'].get('first_author') or doc['paper']} {doc['meta'].get('year', '')}".strip()
    data = json.dumps(doc, separators=(",", ":"), default=str).replace("</", "<\\/")
    return page.replace("__TITLE__", html.escape(title)).replace("/*__DOC__*/null", data)


def build(papers=None, db=None, out=None, atlas_href="../atlas.html", public=False):
    db = Path(db or cfg.STORE_DB)
    out = Path(out or cfg.REPO / "reports" / "papers")
    raw_dir = cfg.RAW / "manuscripts"
    idx = {}
    if (raw_dir / "index.tsv").exists():
        with (raw_dir / "index.tsv").open() as fh:
            idx = {r["paper"]: r for r in csv.DictReader(fh, delimiter="\t")}
    con = sqlite3.connect(db)
    in_store = [r[0] for r in con.execute("SELECT DISTINCT paper FROM claim WHERE origin = 'published' OR origin IS NULL "
                                          "ORDER BY paper")]
    con.close()
    todo = [p for p in (papers or in_store) if p in in_store]
    if public:
        todo = [p for p in todo if p not in cfg.PRIVATE_PAPERS]
    out.mkdir(parents=True, exist_ok=True)
    summary = []
    for p in todo:
        doc = build_page(p, db, raw_dir, idx, atlas_href)
        (out / f"{p}.html").write_text(render(doc))
        n = len(doc["claims"])
        placed = len(doc.get("main", {})) if doc["mode"] == "full" else None
        summary.append({"paper": p, "mode": doc["mode"], "claims": n, "placed": placed, "meta": doc["meta"],
                        "verdicts": [c["verdict"] for c in doc["claims"].values()], "title": doc.get("title", "")})
        print(f"{p:22s} {doc['mode']:6s} {n:3d} claims" + (f", {placed} placed in the text" if placed is not None else ""))
    idx_doc = {"mode": "index", "papers": summary, "atlas": atlas_href, "field": cfg.PROJECT.get("title", ""),
               "meta": {}, "paper": "", "claims": {}}
    (out / "index.html").write_text(render(idx_doc))
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(prog="oktopy manuscripts", description=__doc__.split("\n\n")[0])
    ap.add_argument("papers", nargs="*")
    ap.add_argument("--fetch", action="store_true", help="licences and openly licensed full texts from Europe PMC")
    ap.add_argument("--db", help="claim store (default: the project's)")
    ap.add_argument("--out", help="output folder (default reports/papers)")
    ap.add_argument("--atlas", default=None, help="link from the pages to the atlas (default ../atlas.html, public "
                                                  "../index.html)")
    ap.add_argument("--public", action="store_true", help="leave out [release] private_papers")
    a = ap.parse_args(argv)
    if a.fetch:
        ps = [p for p in _papers() if not a.papers or (p.get("paper_id") or p.get("id")) in a.papers]
        fetch(ps, cfg.RAW / "manuscripts")
        return 0
    build(a.papers or None, a.db, a.out, a.atlas or ("../index.html" if a.public else "../atlas.html"), a.public)
    return 0


if __name__ == "__main__":
    sys.exit(main())
