"""Synthesis: statements over groups of claims ("super claims"), rated from their members' verdicts, divided by a
configurable stratum, and a landing narrative checked against the store (docs/synthesis.md). Opt-in: a [synthesis]
table in config/project.toml; without it nothing here runs and the store is as before.

Usage: oktopy synthesis [--draft]
  Checks claims/synthesis.yaml and claims/narrative.md against the claim store (run `oktopy store` first) and prints
  every problem; exit 1 on errors. --draft prints a narrative skeleton with every statement in place.
`oktopy store` runs the same build and check, and writes the synthesis tables into the store.
"""
import html as _html
import re
import sys
from pathlib import Path

import pandas as pd
import yaml

RULES_VERSION = "1.0"
CERT = ["High", "Moderate", "Low", "Very low"]
VERDICTS = ["supported", "partly supported", "contested", "inconclusive", "contradicted", "not yet tested"]
# member verdict -> (for, against, unsettled) for a supporting member; an opposing member swaps for and against
WEIGHTS = {"Supported": (1, 0, 0), "Supported (no effect)": (1, 0, 0), "Partly supported": (0.5, 0, 0.5),
           "Likely supported": (0.75, 0, 0.25), "Likely not": (0, 0.75, 0.25),
           "Inconclusive": (0, 0, 1), "No effect": (0, 1, 0), "Contradicted": (0, 1, 0)}
FIELD_KEYS = ("claims", "papers", "datasets", "statements", "tested", "supported")
STATEMENT_KEYS = ("members", "supporting", "opposing", "papers", "tested", "datasets", "tests")


def settings(config):
    """The [synthesis] table of a project config (a dict), or None when the feature is off."""
    s = config.get("synthesis")
    return s if isinstance(s, dict) and s else None


def split(v):
    return [x.strip() for x in str(v or "").split(";") if x.strip() and x.strip().lower() != "nan"]


# ---------------------------------------------------------------- strata
def _meets(row, rule):
    """True when, for every column the rule names, all of the row's ';'-split values are among the listed ones."""
    for col, allowed in (rule or {}).items():
        allowed = {str(a) for a in (allowed if isinstance(allowed, list) else [allowed])}
        vals = split(row.get(col, ""))
        if not vals or not set(vals) <= allowed:
            return False
    return True


def stratum_of(row, strata, key):
    """The id of the first stratum whose `key` rule ("claims" or "datasets") the row meets, else None."""
    for s in strata:
        if key in s and _meets(row, s[key]):
            return s["id"]
    return None


# ---------------------------------------------------------------- rating
def rate(members):
    """Rating of one statement from its members: a list of (stance, verdict, certainty, paper), stance "supporting" or
    "opposing". Returns verdict, certainty, the weights and a one-line reason (synthesis rules 1.0)."""
    F = A = U = 0.0
    deciding = {"for": [], "against": []}
    for stance, verdict, certainty, paper in members:
        w = WEIGHTS.get(verdict or "Untested")
        if w is None:
            continue
        f, a, u = w if stance == "supporting" else (w[1], w[0], w[2])
        F, A, U = F + f, A + a, U + u
        if f:
            deciding["for"].append((certainty, paper))
        if a:
            deciding["against"].append((certainty, paper))
    T = F + A + U
    if T == 0:
        v = "not yet tested"
    elif A == 0 and F >= 2 / 3 * T:
        v = "supported"
    elif A == 0 and F >= T / 3:
        v = "partly supported"
    elif F > 0 and A > 0:
        v = "contested"
    elif A >= 2 / 3 * T:
        v = "contradicted"
    else:
        v = "inconclusive"
    cert = None
    side = {"supported": "for", "partly supported": "for", "contradicted": "against"}.get(v)
    if side:
        dec = deciding[side]
        levels = sorted(CERT.index(c) if c in CERT else 3 for c, _ in dec)
        lvl = levels[len(levels) // 2]  # median; of two middles the lower certainty
        lvl += len({p for _, p in dec}) < 2
        lvl += v == "partly supported"
        cert = CERT[min(lvl, 3)]
    reason = f"for {F:g}, against {A:g}, unsettled {U:g} of {T:g} tested"
    return dict(verdict=v, certainty=cert, w_for=F, w_against=A, w_unsettled=U, reason=reason)


# ---------------------------------------------------------------- build
def load_statements(path):
    data = yaml.safe_load(Path(path).read_text()) if Path(path).exists() else None
    return (data or {}).get("statements", []) if isinstance(data, dict) else (data or [])


def build(cfg_s, root, claims, tests, datasets):
    """Statements, members, strata, sections and problems from the claims table of the store (claim_id, paper,
    verdict, certainty and the columns the strata rules name), its claim_dataset table (claim_id, dataset, outcome) and
    its dataset table. Returns a dict of DataFrames plus 'problems' (level, item, problem) and 'values'."""
    root = Path(root)
    problems = []
    strata = list(cfg_s.get("strata", []))
    across = {"id": "across", "label": cfg_s.get("across_label", "Across strata")}
    sids = [s["id"] for s in strata]
    labels = {s["id"]: s.get("label", s["id"]) for s in strata} | {"across": across["label"]}
    claims = claims.copy()
    v = claims["verdict"]  # a claim not rated yet (NaN from the store's left join, None from sqlite) is Untested
    claims["verdict"] = v.where(v.notna() & v.astype(str).str.strip().ne(""), "Untested")
    claims["stratum"] = [stratum_of(r, strata, "claims") for r in claims.to_dict("records")]
    datasets = datasets.copy()
    datasets["stratum"] = [stratum_of(r, strata, "datasets") for r in datasets.to_dict("records")]
    C = claims.set_index("claim_id")
    ds_stratum = dict(zip(datasets.dataset, datasets.stratum))
    inf = tests[tests.outcome.ne("not_testable")]
    tests_of = inf.groupby("claim_id").dataset.apply(list).to_dict()

    rows, members = [], []
    seen = set()
    sfile = root / cfg_s.get("statements", "claims/synthesis.yaml")
    if not sfile.exists():
        problems.append(("error", sfile.name, "no statements file"))
    for s in load_statements(sfile):
        sid = str(s.get("id", "")).strip()
        if not sid or sid in seen:
            problems.append(("error", sid or "?", "statement without an id, or a duplicate id"))
            continue
        seen.add(sid)
        sup, opp = [str(x) for x in s.get("supporting", []) or []], [str(x) for x in s.get("opposing", []) or []]
        missing = [c for c in sup + opp if c not in C.index]
        if missing:
            problems.append(("error", sid, f"members not in the store: {', '.join(missing)}"))
        mem = [(st, c) for st, ids in (("supporting", sup), ("opposing", opp)) for c in ids if c in C.index]
        if not mem:
            problems.append(("error", sid, "no members"))
        r = rate([(st, C.at[c, "verdict"], C.at[c, "certainty"], C.at[c, "paper"]) for st, c in mem])
        st_set = {C.at[c, "stratum"] for _, c in mem}
        stratum = s.get("stratum") or (next(iter(st_set)) if len(st_set) == 1 and None not in st_set else "across")
        if stratum not in sids and stratum != "across":
            problems.append(("error", sid, f"unknown stratum {stratum}"))
        curated = s.get("verdict")
        if curated and str(curated) != r["verdict"]:
            problems.append(("warning", sid, f"curated verdict '{curated}' differs from the computed '{r['verdict']}'"
                                             f" ({r['reason']})"))
        dsl = [d for _, c in mem for d in tests_of.get(c, [])]
        tally = pd.Series([C.at[c, "verdict"] or "Untested" for _, c in mem], dtype=object).value_counts()
        by_stratum = pd.Series([ds_stratum.get(d) or "other" for d in dsl], dtype=object).value_counts()
        rows.append(dict(
            statement_id=sid, statement=s.get("statement", ""), short=s.get("short", ""), stratum=stratum,
            stratum_label=labels.get(stratum, stratum), verdict=str(curated or r["verdict"]),
            computed_verdict=r["verdict"], certainty=r["certainty"] if not curated else s.get("certainty", r["certainty"]),
            verdict_reason=s.get("verdict_reason", "") if curated else "", rule=f"synthesis rules {RULES_VERSION}: " + r["reason"],
            note=s.get("note", ""), members=len(mem), supporting=len([m for m in mem if m[0] == "supporting"]),
            opposing=len([m for m in mem if m[0] == "opposing"]),
            papers=len({C.at[c, "paper"] for _, c in mem}), tested=int(sum(1 for _, c in mem if (C.at[c, "verdict"] or "Untested") != "Untested")),
            datasets=len(set(dsl)), tests=len(dsl),
            member_verdicts="; ".join(f"{n} {v}" for v, n in tally.items()),
            tests_by_stratum="; ".join(f"{labels.get(k, k)} {n}" for k, n in by_stratum.items()),
            w_for=r["w_for"], w_against=r["w_against"], w_unsettled=r["w_unsettled"]))
        members += [dict(statement_id=sid, claim_id=c, stance=st, verdict=C.at[c, "verdict"],
                         certainty=C.at[c, "certainty"], stratum=C.at[c, "stratum"]) for st, c in mem]
    stmts = pd.DataFrame(rows, columns=["statement_id", "statement", "short", "stratum", "stratum_label", "verdict",
                                        "computed_verdict", "certainty", "verdict_reason", "rule", "note", "members",
                                        "supporting", "opposing", "papers", "tested", "datasets", "tests",
                                        "member_verdicts", "tests_by_stratum", "w_for", "w_against", "w_unsettled"])
    mems = pd.DataFrame(members, columns=["statement_id", "claim_id", "stance", "verdict", "certainty", "stratum"])

    def counts(cl, ds, st):
        v = cl.verdict.fillna("Untested")
        return dict(claims=len(cl), papers=cl.paper.nunique(), datasets=len(ds), statements=len(st),
                    tested=int(v.ne("Untested").sum()), supported=int(v.str.startswith("Supported").sum()))
    pub = claims[claims.get("origin", pd.Series("published", index=claims.index)).fillna("published").ne("finding")]
    strata_rows = []
    for i, s in enumerate(strata + [across]):
        cl = pub[pub.stratum.eq(s["id"])] if s["id"] != "across" else pub[pub.stratum.isna()]
        ds = datasets[datasets.stratum.eq(s["id"])] if s["id"] != "across" else datasets.iloc[0:0]
        st = stmts[stmts.stratum.eq(s["id"])]
        strata_rows.append(dict(stratum=s["id"], label=labels[s["id"]], order=i, **counts(cl, ds, st)))
    strata_df = pd.DataFrame(strata_rows)
    values = {f"field.{k}": v for k, v in counts(pub, datasets, stmts).items()}
    for r in strata_rows:
        values.update({f"stratum.{r['stratum']}.{k}": r[k] for k in FIELD_KEYS})
    for r in rows:
        values.update({f"{r['statement_id']}.{k}": r[k] for k in STATEMENT_KEYS})

    sections = narrative(root / cfg_s.get("narrative", "claims/narrative.md"), stmts, claims, values, sids, problems)
    cited = set().union(*[set(x.split(";")) for x in sections.cites if x]) if len(sections) else set()
    for sid in stmts.statement_id:
        if sid not in cited:
            problems.append(("warning", sid, "not cited in the narrative"))
    return dict(statements=stmts, members=mems, strata=strata_df, sections=sections, values=values,
                problems=pd.DataFrame(problems, columns=["level", "item", "problem"]),
                claim_stratum=claims[["claim_id", "stratum"]], dataset_stratum=datasets[["dataset", "stratum"]])


# ---------------------------------------------------------------- narrative
CITE = re.compile(r"\[\[([^\]|]+)(?:\|([^\]]+))?\]\]")
PLACE = re.compile(r"\{([A-Za-z0-9_.\-]+)\}")
BARE_NUMBER = re.compile(r"(?<![\w.\-])\d+(?:[.,]\d+)?%?(?![\w\-])")
HEAD = re.compile(r"^##\s+([A-Za-z0-9_\-]+)\s*:\s*(.+?)\s*$")


ABBREV = re.compile(r"\b(?:e\.g|i\.e|vs|cf|approx|ca|al|Fig|resp)\.", re.I)


def sentences(text):
    """Sentences of a text; abbreviations such as e.g., i.e., vs. and et al. do not end one."""
    t = ABBREV.sub(lambda m: m.group(0).replace(".", "\0"), re.sub(r"\s+", " ", text).strip())
    return [s.replace("\0", ".") for s in re.split(r"(?<=[.!?])\s+(?=[A-Z\[{(])", t) if s.strip()]


def units(md):
    """The checked units of a section: each list item on its own, the paragraph text split into sentences."""
    out, para, items = [], [], []
    for line in md.splitlines() + [""]:
        if re.match(r"^\s*[-*]\s+", line):
            items.append(re.sub(r"^\s*[-*]\s+", "", line))
        elif items and line.startswith("  ") and line.strip():
            items[-1] += " " + line.strip()
        elif line.strip():
            para.append(line)
        else:
            out += sentences(" ".join(para)) + [s for it in items for s in sentences(it)]
            para, items = [], []
    return out


def narrative(path, stmts, claims, values, sids, problems):
    """Sections of the narrative file, rendered to HTML with citations as links and placeholders filled, after the
    checks of docs/synthesis.md."""
    cols = ["section", "title", "stratum", "order", "markdown", "html", "cites"]
    path = Path(path)
    if not path.exists():
        problems.append(("warning", path.name, "no narrative file"))
        return pd.DataFrame(columns=cols)
    S = dict(zip(stmts.statement_id, stmts.verdict))
    CV = dict(zip(claims.claim_id, claims.verdict.fillna("Untested")))
    secs, cur = [], None
    for line in re.sub(r"<!--.*?-->", "", path.read_text(), flags=re.S).splitlines():  # comments are not text
        m = HEAD.match(line)
        if m:
            cur = dict(section=m.group(1), title=m.group(2), lines=[])
            secs.append(cur)
        elif line.startswith("## "):
            problems.append(("error", path.name, f"heading without an id, write '## id: title': {line[:60]}"))
        elif cur is not None:
            cur["lines"].append(line)
        elif line.strip() and not line.startswith("#"):
            problems.append(("error", path.name, "text before the first '## id: title' heading"))
    out = []
    for i, s in enumerate(secs):
        sec, md = s["section"], "\n".join(s["lines"]).strip()
        item = f"{path.name}#{sec}"
        cites = []
        for m in CITE.finditer(md):
            ident, stated = m.group(1).strip(), (m.group(2) or "").strip()
            cites.append(ident)
            if ident in S:
                if stated and stated.lower() != S[ident].lower():
                    problems.append(("error", item, f"{ident} is cited as '{stated}' but its verdict is '{S[ident]}'"))
                if not stated:
                    problems.append(("error", item, f"{ident}: state its verdict, [[{ident}|{S[ident]}]]"))
            elif ident in CV:
                if stated and stated.lower() != CV[ident].lower():
                    problems.append(("error", item, f"{ident} is cited as '{stated}' but its verdict is '{CV[ident]}'"))
            else:
                problems.append(("error", item, f"cites {ident}, which is neither a statement nor a claim"))
        for m in PLACE.finditer(md):
            if m.group(1) not in values:
                problems.append(("error", item, f"placeholder {{{m.group(1)}}} has no value"))
        bare = BARE_NUMBER.findall(PLACE.sub("", CITE.sub("", md)))
        if bare:
            problems.append(("error", item, f"numbers typed in the text ({', '.join(sorted(set(bare))[:6])}): use "
                                            "placeholders, numbers come from the store"))
        if sec != "overview":
            for sent in units(md):
                if not CITE.search(sent) and not sent.rstrip().endswith(":"):
                    problems.append(("error", item, f"sentence without a citation: {sent[:90]}"))
        out.append(dict(section=sec, title=s["title"], stratum=sec if sec in sids else "", order=i, markdown=md,
                        html=render(md, values, S, CV), cites=";".join(dict.fromkeys(cites))))
    if not any(o["section"] == "overview" for o in out):
        problems.append(("warning", path.name, "no '## overview: ...' section"))
    return pd.DataFrame(out, columns=cols)


def render(md, values, S, CV):
    """Minimal Markdown (paragraphs, '- ' lists, **bold**, *italic*) to HTML; [[ID|verdict]] -> link, {key} -> value."""
    def inline(t):
        t = _html.escape(t, quote=False)
        t = PLACE.sub(lambda m: f"{values[m.group(1)]:,}" if isinstance(values.get(m.group(1)), int)
                      else _html.escape(str(values.get(m.group(1), m.group(0)))), t)
        def cite(m):
            i = _html.unescape(m.group(1).strip())
            e = _html.escape(i)
            return (f'<a class="cite" href="#statement/{e}" data-v="{_html.escape(S[i])}">{e}</a>' if i in S
                    else f'<a class="cite" href="#claim/{e}">{e}</a>')
        t = CITE.sub(cite, t)
        t = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", t)
        return re.sub(r"(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])", r"<i>\1</i>", t)
    html, para, items = [], [], []

    def flush():
        if para:
            html.append(f"<p>{inline(' '.join(para))}</p>")
            para.clear()
        if items:
            html.append("<ul>" + "".join(f"<li>{inline(x)}</li>" for x in items) + "</ul>")
            items.clear()
    for line in md.splitlines():
        if not line.strip():
            flush()
        elif re.match(r"^\s*[-*]\s+", line):
            if para:
                flush()
            items.append(re.sub(r"^\s*[-*]\s+", "", line))
        elif items and line.startswith("  "):
            items[-1] += " " + line.strip()
        else:
            if items:
                flush()
            para.append(line.strip())
    flush()
    return "\n".join(html)


# ---------------------------------------------------------------- consensus tables for the store
def consensus_tables(res):
    """The statements as the store's consensus_statement rows and supports/opposes_statement relations."""
    st = res["statements"]
    ev = st.apply(lambda r: " ".join(filter(None, [r.note, f"Members: {r.member_verdicts}." if r.member_verdicts else "",
                                                   f"Tests by stratum: {r.tests_by_stratum}." if r.tests_by_stratum else "",
                                                   r.verdict_reason])), axis=1) if len(st) else pd.Series(dtype=object)
    stmts = pd.DataFrame(dict(statement_id=st.statement_id, statement=st.statement, short=st.short,
                              our_evidence=ev, verdict=st.verdict))
    m = res["members"]
    rel = pd.DataFrame(dict(claim_a=m.claim_id, relation=m.stance.map({"supporting": "supports_statement",
                                                                         "opposing": "opposes_statement"}),
                            claim_b=m.statement_id, basis="synthesis", note=m.statement_id.map(dict(zip(st.statement_id, st.short)))))
    return stmts, rel


# ---------------------------------------------------------------- command
def draft(res):
    st = res["statements"]
    lines = ["## overview: <title>", "<A short summary of the disease, then what this atlas re-tests: {field.claims} "
             "claims of {field.papers} studies in {field.datasets} datasets.>", ""]
    for r in res["strata"].itertuples():
        sub = st[st.stratum.eq(r.stratum)]
        if not len(sub):
            continue
        lines += [f"## {r.stratum}: {r.label}"]
        lines += [f"- {s.short or s.statement} [[{s.statement_id}|{s.verdict}]]" for s in sub.itertuples()] + [""]
    return "\n".join(lines)


def main():
    from oktopy import config as cfg
    import sqlite3
    s = settings(cfg.CONFIG)
    if s is None:
        print("synthesis is off: add a [synthesis] table to config/project.toml (docs/synthesis.md)")
        return 0
    if not cfg.STORE_DB.exists():
        print(f"no claim store at {cfg.STORE_DB}: run `oktopy store` first")
        return 1
    con = sqlite3.connect(cfg.STORE_DB)
    claims = pd.read_sql("SELECT * FROM claim", con)
    tests = pd.read_sql("SELECT claim_id, dataset, outcome FROM claim_dataset", con)
    datasets = pd.read_sql("SELECT * FROM dataset", con)
    con.close()
    res = build(s, cfg.REPO, claims, tests, datasets)
    if "--draft" in sys.argv[1:]:
        print(draft(res))
        return 0
    p = res["problems"]
    for r in p.itertuples():
        print(f"{r.level:8s} {r.item}: {r.problem}")
    st = res["statements"]
    print(f"\n{len(st)} statements ({', '.join(f'{n} {v}' for v, n in st.verdict.value_counts().items())}); "
          f"{len(res['sections'])} narrative sections; {int((p.level == 'error').sum())} errors, "
          f"{int((p.level == 'warning').sum())} warnings")
    return 1 if (p.level == "error").any() else 0


if __name__ == "__main__":
    sys.exit(main())
