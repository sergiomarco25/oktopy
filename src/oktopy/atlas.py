"""The atlas: one static HTML page (works offline) for browsing a claim store: claims with their ratings and re-tests,
consensus statements, reference knowledge, datasets, genes, a knowledge graph and an "Ask" box.

Usage: oktopy atlas [--public] [--db STORE] [--out FILE]

Reads the store (results/store/claim_store.sqlite, or --db: the claim_store.sqlite of a public release) and writes
reports/atlas.html (--public: reports/atlas_public.html, with questions pointed at the public repository's issue form)
plus <out>.artifact.html, the same page without the html/head skeleton, for publishing as a claude.ai Artifact (with
the `sample` capability, "Ask the atlas" can call Claude).

config/project.toml [atlas], all optional:
  title, headline, lead, crumb   page title and overview wording (default: [project] title and description)
  brand                          the name in the page header (default: title)
  noun                           what the page calls itself in running text ("this atlas", "Ask the atlas");
                                 default "atlas" (e.g. "review", "evidence map")
  disease, case_label            names for the case group in captions (its short name; "<name> vs control")
  scope                          what the records are about, for the "Ask" prompt
  examples, ask_placeholder      example questions; stop_words for search
  region_groups, region_group_of columns of the data landscape (default: one per region)
  key_findings                   [{label, title, text, href}] cards on the overview
  graph_start                    knowledge-graph node ids to start from
  template                       a project's own page (path from the repository); default the engine's
  dataset_kind, data_note        wording of the datasets page and the data section (default: single-nucleus,
                                 brain-bank ancestry note)
  gene_meta                      contrasts whose DE results (results/de_cache) are pooled per gene and cell class
                                 for the Genes pages when no extras provide genes, e.g. ["IPF_vs_control",
                                 "bleo_fibrotic_vs_control"]; gene_meta_labels {contrast: label}
  extras                         "module:function(data, public)" returning tables a project adds (composition,
                                 programmes, regions, specificity, genetics, genes, pathways; see the template)
  out                            output path (default reports/atlas.html)
The engine's page shows the biology sections only when a project's extras provide their tables.

Optional inputs the page picks up when they exist (none: nothing added):
  raw/manuscripts/index.tsv      annotated papers (oktopy manuscripts --fetch) shown inside the page at #papers
  results/umaps/<dataset>.json   embeddings for the dataset pages
  results/celltypes/<dataset>.json  marker dot plot and annotation account per dataset (keys: classes, genes, mean,
                                 frac, n_cells, gene_class, annotation)
  claims/untested_reasons.tsv    claim_id, category, reason: why a claim has no test, shown on its page
"""
import argparse
import html as _html
import importlib
import json
import re
import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from oktopy import config as cfg
from oktopy import kg

ROOT = cfg.REPO
ATLAS = cfg.CONFIG.get("atlas", {})
TEMPLATE = Path(__file__).with_name("atlas_template.html")
FIELD_KEYS = ("title", "headline", "lead", "crumb", "disease", "case_label", "scope", "examples", "ask_placeholder",
              "stop_words", "region_groups", "region_group_of", "key_findings", "graph_start", "regions_label",
              "dataset_kind", "data_note", "organ", "brand", "noun")


def recs(df, digits=4):
    df = df.copy()
    for c in df.select_dtypes("number"):
        df[c] = df[c].round(digits)
    return df.replace({np.nan: None}).to_dict("records")


def read_store(db):
    """Claims, datasets, tests, relations, consensus statements, papers, build info, gene -> claims and reference
    knowledge from a claim store."""
    con = sqlite3.connect(db)
    q = lambda s: pd.read_sql(s, con)  # noqa: E731
    ccols = [r[1] for r in con.execute("PRAGMA table_info('claim')")]
    rob = ", robustness" if "robustness" in ccols else ""
    if "score" in ccols:  # rules 3.0.0 ([rating] scheme = "score"): the support score and its leave-one-out range
        rob += ", score, score_loo_min, score_loo_max, score_pivot, n_for, n_against"
    claims = q(f"""SELECT claim_id id, paper, source_dataset ds, statement, quote, location, organisms, organism_ids,
                  organism_note, sample_type, region_asserted, regions, region_ids, region_groups, cell_types,
                  cell_type_ids, cell_state, assay, assay_id, subject_kind, subject, predicate, direction, contrast,
                  contrast_kind, case_group, reference_group, comparison_raw, claim_type, centrality,
                  unit_of_analysis, reported_stat, method, genes, needs_review, context_text, evidence_text, tier,
                  rank, themes, verdict, certainty, rating, family, start, k_cohorts, est, lo, hi, i2, concordance,
                  z_comb, detect, donors, rob, inconsistency, indirectness, imprecision, dependence{rob}, upgrade, reasons,
                  not_assessed, scope_tested, scope_held, caveats, origin, analysis_script, analysis_results,
                  analysis_date, notes FROM claim""")
    claims["rank"] = pd.to_numeric(claims["rank"], errors="coerce")
    ds = q("SELECT * FROM dataset")
    if "year" in ds:  # numpy integers were stored as 8-byte blobs: read them back as numbers
        ds["year"] = ds.year.map(_year)
    ev = q("""SELECT claim_id c, dataset d, role, variant v, region_match rm, outcome o, effect, z, p,
              n_case nc, n_ref nr, regions_tested reg, classes_tested cls, note FROM claim_dataset""")
    for k in ("effect", "z", "p"):
        ev[k] = pd.to_numeric(ev[k], errors="coerce")
    rel = q("SELECT claim_a a, relation r, claim_b b, basis, note FROM claim_relation")
    cs = q("SELECT * FROM consensus_statement")
    bgt = q("SELECT * FROM background")
    for col in ("references", "statements", "establishes", "supports_claims", "consistent_with", "contrasts_with", "regions"):
        bgt[col] = bgt[col].map(lambda v: json.loads(v) if v else [])
    background = bgt.replace({np.nan: None}).to_dict("records")
    sig = q("""SELECT cs.claim_id c, sg.gene g FROM claim_signature cs
               JOIN signature_gene sg ON cs.signature_id = sg.signature_id""").dropna().drop_duplicates()
    papers = q("SELECT paper_id id, first_author, year, title, doi, journal_or_preprint journal FROM source "
               "WHERE paper_id IN (SELECT DISTINCT paper FROM claim)")
    info = q("SELECT * FROM build_info").iloc[0].to_dict()
    src = q("SELECT paper_id, first_author, year FROM source").set_index("paper_id")
    con.close()
    named = {}
    for _, r in claims.iterrows():
        for g in filter(None, (r.genes or "").split(";")):
            named.setdefault(g, set()).add(r.id)
    in_sig = sig.groupby("g").c.apply(set).to_dict()
    gene_claims = {g: [sorted(named.get(g, set())), sorted(in_sig.get(g, set()) - named.get(g, set()))]
                   for g in set(named) | set(in_sig)}
    ds["label"] = ds.apply(lambda d: dataset_label(d, src), axis=1) if len(ds) else []
    staging = cfg.CLAIMS.get("staging_field", "staging")  # the project's staging column, shown as "Staging"
    if staging != "staging" and staging in ds:
        ds["staging"] = ds[staging]
    return dict(claims=claims, datasets=ds, evidence=ev, relations=rel, statements=cs, papers=papers, info=info,
                gene_claims=gene_claims, background=background)


def _year(v):
    if isinstance(v, (bytes, bytearray)):
        return int.from_bytes(v[:8], "little", signed=True) if len(v) >= 8 else None
    return v


def dataset_label(d, src):
    """'First author year', with the cohort when it differs from the dataset."""
    a = (f"{src.first_author.get(d.dataset, '')} {int(float(src.year.get(d.dataset)))}"
         if d.dataset in src.index and src.year.get(d.dataset) else d.dataset)
    return a if d.cohort == d.dataset else f"{a} · {d.cohort}"


def stats(claims, ds, nuclei=None, nuclei_source=None):
    tested = claims.verdict.fillna("Untested").ne("Untested")
    held = claims.verdict.fillna("").str.startswith("Supported")
    strong = held & claims.certainty.isin(["High", "Moderate"])
    regions = sorted({r for x in ds.regions for r in str(x).split(";")} - {"other"})
    findings = claims.origin.eq("finding")
    return dict(findings=int(findings.sum()), papers=int(claims.paper[~findings].nunique()), datasets=len(ds),
                donors=int(pd.to_numeric(ds.n_donors, errors="coerce").fillna(0).sum()), regions=len(regions),
                claims=int((~findings).sum()), tested=int((tested & ~findings).sum()),
                held=int((held & ~findings).sum()), strong=int((strong & ~findings).sum()),
                nuclei=nuclei, nuclei_source=nuclei_source)


def question_form():
    """GitHub issue form for questions: of the public repository (config [release] public_repository), else of the
    repository in CITATION.cff."""
    if cfg.PUBLIC_REPOSITORY:
        return cfg.PUBLIC_REPOSITORY.rstrip("/") + "/issues/new?template=question.yml"
    f = ROOT / "CITATION.cff"
    m = re.search(r'^repository-code:\s*"?([^"\n]+)"?', f.read_text(), re.M) if f.exists() else None
    return m.group(1).rstrip("/") + "/issues/new?template=question.yml" if m else None


def knowledge_graph(db, public=False):
    """The knowledge graph in the page's compact form, with the 'by meaning' links and topic clusters when their
    inputs exist (claim embeddings next to the store; the claim map)."""
    return kg.build(db).compact(kg.similarity_links(db, cache=cfg.STORE_DB.parent / "claim_embeddings.npz"),
                                kg.topic_clusters(db, map_dir=cfg.RESULTS / "public" / "claim_map" if public else None))


def contrast_labels(db):
    """Contrast code -> label, from the store's contrast vocabulary."""
    try:
        con = sqlite3.connect(db)
        v = pd.read_sql("SELECT * FROM vocab_contrasts", con)
        con.close()
    except Exception:
        return {}
    code = next((c for c in ("code", "contrast", "id") if c in v), None)
    lab = next((c for c in ("label", "name") if c in v), None)
    return dict(zip(v[code], v[lab])) if code and lab else {}


def harmonise_classes():
    """The cell classes of config/harmonise.toml, in their order (none if the project has no such file)."""
    import tomllib
    f = ROOT / "config" / "harmonise.toml"
    return list(tomllib.loads(f.read_text()).get("cell_classes", [])) if f.exists() else []


def field():
    p = cfg.PROJECT
    f = {k: ATLAS[k] for k in FIELD_KEYS if k in ATLAS}
    f.setdefault("title", p.get("title", "Claim atlas"))
    f.setdefault("lead", p.get("description", ""))
    return f


def data(db, public=False):
    """Everything the engine's page shows, before a project's extras."""
    s = read_store(db)
    claims = s["claims"]
    no_theme = claims.themes.fillna("").eq("")  # projects without a theme table: the claim type groups claims
    claims.loc[no_theme, "themes"] = claims.claim_type[no_theme].fillna("other").str.replace("_", " ")
    cells = [c for c in harmonise_classes() if c != "Unknown"] or sorted(
        {c for x in claims.cell_types.dropna() for c in x.split(";") if c and c != "All"})
    return dict(
        claims=recs(claims), datasets=recs(s["datasets"]), evidence=recs(s["evidence"], 3),
        relations=recs(s["relations"]), statements=recs(s["statements"]), background=s["background"],
        papers=recs(s["papers"]), gene_claims=s["gene_claims"], info={k: str(v) for k, v in s["info"].items()},
        stats=stats(claims, s["datasets"]), cell_order=cells + ["ALL"], field=field(), contrast_labels=contrast_labels(db),
        public=bool(public), links={"question_form": question_form()} if public else {},
        kg=knowledge_graph(db, public), **species_split(), **synthesis_data(db), **groups_data(db),
        **umaps_data(s["datasets"]), **celltypes_data(s["datasets"]), **manuscripts_data(db, public),
        **untested_data(db), **evidence_data(db))


def gene_meta(datasets, contrasts, named=(), top=120, labels=None):
    """Gene-level meta-analysis over the DE cache: for each contrast, gene and cell class, the datasets' edgeR results
    combined by a weighted Stouffer z (weights sqrt(n_case + n_ref); z from each p with the sign of its log fold
    change), the weighted mean log2 fold change, the share of datasets in its direction, BH FDR per contrast and class.
    Kept: genes tested in >= 2 datasets of the cell classes (not the state_* subpopulations), per contrast x class the
    `top` most significant up and down genes with FDR < 0.1, and the genes a claim names (all cells, and any class with
    FDR < 0.25). Columns (packed as lists, unpacked by the page): gene, cell_class, con, est, fdr, k, frac_dir."""
    from scipy import stats as st
    root = cfg.RESULTS / "de_cache"
    named = set(named)
    out = []
    for con in contrasts:
        parts = []
        for ds in datasets:
            log = root / ds / "de_log.tsv"
            if not log.exists():
                continue
            lg = pd.read_csv(log, sep="\t")
            for r in lg[lg.contrast == con].itertuples():
                f = root / ds / "de" / f"{r.region}__{r.cell_class}__{con}.tsv.gz"
                if not f.exists():
                    continue
                t = pd.read_csv(f, sep="\t", usecols=["gene", "logFC", "p"]).dropna()
                t["cell_class"], t["ds"], t["w"] = r.cell_class, ds, np.sqrt(float(r.n_case) + float(r.n_ref))
                parts.append(t)
        if not parts:
            continue
        t = pd.concat(parts, ignore_index=True)
        t = t.groupby(["gene", "cell_class", "ds"], as_index=False).agg(logFC=("logFC", "mean"), p=("p", "min"), w=("w", "max"))
        t["z"] = np.sign(t.logFC) * st.norm.isf(np.clip(t.p, 1e-300, 1) / 2)
        t["wz"], t["wl"], t["w2"] = t.w * t.z, t.w * t.logFC, t.w ** 2
        g = t.groupby(["gene", "cell_class"]).agg(k=("ds", "size"), wz=("wz", "sum"), wl=("wl", "sum"), w=("w", "sum"),
                                                  w2=("w2", "sum")).reset_index()
        g = g[(g.k >= 2) & ~g.cell_class.astype(str).str.startswith("state_")].copy()
        g["est"] = g.wl / g.w
        z = g.wz / np.sqrt(g.w2)
        g["p"] = 2 * st.norm.sf(np.abs(z))
        sd = t.merge(g[["gene", "cell_class", "est"]], on=["gene", "cell_class"])
        g = g.merge((np.sign(sd.logFC) == np.sign(sd.est)).groupby([sd.gene, sd.cell_class]).mean().rename("frac_dir")
                    .reset_index(), on=["gene", "cell_class"])
        g["fdr"] = g.groupby("cell_class").p.transform(lambda x: st.false_discovery_control(x.values))
        keep = g.gene.isin(named) & (g.cell_class.eq("ALL") | (g.fdr < 0.25))
        for _, h in g[g.fdr < 0.1].groupby("cell_class"):
            keep |= g.index.isin(h[h.est > 0].nsmallest(top, "fdr").index) | g.index.isin(h[h.est < 0].nsmallest(top, "fdr").index)
        g = g[keep]
        out.append(g.assign(con=con)[["gene", "cell_class", "con", "est", "fdr", "k", "frac_dir"]])
    if not out:
        return {}
    rows = pd.concat(out, ignore_index=True)
    rows["est"], rows["frac_dir"] = rows.est.round(3), rows.frac_dir.round(2)
    rows["fdr"] = rows.fdr.map(lambda x: float(f"{x:.2g}"))
    labels = labels or {}
    return {"genes_cols": {c: rows[c].tolist() for c in rows.columns},
            "gene_contrasts": [{"code": c, "label": labels.get(c, c.replace("_", " "))} for c in contrasts
                               if (rows.con == c).any()]}


def celltypes_data(datasets):
    """Marker dot plots and the annotation account of each dataset (results/celltypes/<dataset>.json)."""
    d = cfg.RESULTS / "celltypes"
    if not d.is_dir():
        return {}
    out = {ds: json.loads((d / f"{ds}.json").read_text()) for ds in datasets.dataset if (d / f"{ds}.json").exists()}
    return {"celltypes": out} if out else {}


def untested_data(db=None):
    """Why claims have no test: the store's claim_untested and untested_counts (oktopy.untested, 0.9.0), else the
    curated claims/untested_reasons.tsv (claim_id, category, reason). untested: {claim: [category label, reason, code,
    fix, category]}; untested_counts: [{category, code, label, n}]."""
    if db is not None:
        con = sqlite3.connect(db)
        have = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        u = pd.read_sql("SELECT * FROM claim_untested", con) if "claim_untested" in have else None
        n = pd.read_sql("SELECT * FROM untested_counts", con) if "untested_counts" in have else None
        con.close()
        if u is not None and len(u):
            u = u.fillna("")
            out = {"untested": {r.claim_id: [r.label, r.reason, r.code, r.fix, r.category] for r in u.itertuples()}}
            if n is not None and len(n):
                n["n"] = pd.to_numeric(n.n, errors="coerce").fillna(0).astype(int)
                out["untested_counts"] = recs(n.fillna(""))
            return out
    f = cfg.REPO / "claims" / "untested_reasons.tsv"
    if not f.exists():
        return {}
    t = pd.read_csv(f, sep="\t", dtype=str).fillna("")
    return {"untested": {r.claim_id: [r.category, r.reason] for r in t.itertuples()}}


def evidence_data(db):
    """The numbers behind each claim's rating for the claim page's evidence card (oktopy 0.8.0; store tables from
    oktopy.build_store.load_evidence, each optional): per-dataset tests as pooled (rt), leave one donor out (lodo),
    donor downsampling (down), other methods (mv), the meta step (meta). Rows of datasets not in the store are left
    out (a public store keeps its own datasets only)."""
    con = sqlite3.connect(db)
    have = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    in_store = {r[0] for r in con.execute("SELECT dataset FROM dataset")}
    out = {}

    def q(table, cols):
        """The columns of `cols` ({column: short name}) the table has; older stores or smaller projects lack some."""
        got = {r[1] for r in con.execute(f"PRAGMA table_info({table})")}
        sel = ", ".join(f'"{k}" AS "{v}"' for k, v in cols.items() if k in got)
        t = pd.read_sql(f"SELECT {sel} FROM {table}", con) if "claim_id" in got else pd.DataFrame()
        return t

    def keep(t):
        return t[t.d.isin(in_store)] if "d" in t else t.iloc[0:0]

    def flag(t, cols):
        for k in cols:
            if k in t:
                t[k] = t[k].astype(str).str.lower().eq("true")
        return t

    if "rating_test" in have:
        t = q("rating_test", {"claim_id": "c", "dataset": "d", "role": "role", "template_used": "tpl", "outcome": "o",
                              "zo": "zo", "d": "smd", "se_d": "se", "weight": "w", "flag": "flag", "cohort": "cohort"})
        out["rt"] = recs(keep(t), 3)
    if "perturbation_lodo" in have:
        t = q("perturbation_lodo", {"claim_id": "c", "dataset": "d", "variant": "v", "fragile": "fragile",
                                    "influential_donor": "infl", "drops": "drops", "drops_changed": "dc"})
        out["lodo"] = recs(keep(flag(t, ["fragile"])))
    if "perturbation_downsample" in have:
        t = q("perturbation_downsample", {"claim_id": "c", "dataset": "d", "fraction": "f",
                                          "share_reproduced": "sr"})
        out["down"] = recs(keep(t), 2)
    if "multiverse_agreement" in have:
        t = q("multiverse_agreement", {"claim_id": "c", "dataset": "d", "method": "m", "outcome_method": "om",
                                       "same_outcome": "same", "method_calibrated": "cal"})
        out["mv"] = recs(keep(flag(t, ["same", "cal"])))
    if "claim_meta" in have:
        out["meta"] = recs(q("claim_meta", {"claim_id": "c", "variant": "v", "scope": "scope", "k": "k", "z": "z",
                                            "p": "p", "I2": "I2", "robustness": "rob"}), 3)
    out = {k: v for k, v in out.items() if v}
    con.close()
    return {"evid": out} if out else {}


def manuscripts_data(db, public=False):
    """The annotated papers (oktopy manuscripts) inside the page, at #papers and #paper/<id>: with raw/manuscripts/
    (`oktopy manuscripts --fetch`) every published paper of the store gets its reading view, the full text where its
    licence allows adapted copies, else its claims with short quotes. Without raw/manuscripts nothing is added."""
    raw = cfg.RAW / "manuscripts"
    if not (raw / "index.tsv").exists():
        return {}
    import csv
    from oktopy import manuscripts as ms
    with (raw / "index.tsv").open() as fh:
        idx = {r["paper"]: r for r in csv.DictReader(fh, delimiter="\t")}
    con = sqlite3.connect(db)
    papers = [r[0] for r in con.execute("SELECT DISTINCT paper FROM claim WHERE origin = 'published' OR origin IS NULL "
                                        "ORDER BY paper")]
    con.close()
    if public:
        papers = [p for p in papers if p not in cfg.PRIVATE_PAPERS]
    out = {}
    for p in papers:
        doc = ms.build_page(p, db, raw, idx, "")
        doc.pop("atlas", None)
        out[p] = doc
    return {"manuscripts": out} if out else {}


def umaps_data(datasets, n=3000):
    """Embeddings of the datasets (results/umaps/<dataset>.json, e.g. from a project's umap script), thinned to n points
    each for the page; none: nothing added. Keys: classes, authors, disease, x, y (0..1000), c, a, d (indices)."""
    d = cfg.RESULTS / "umaps"
    if not d.is_dir():
        return {}
    out = {}
    for ds in datasets.dataset:
        f = d / f"{ds}.json"
        if not f.exists():
            continue
        u = json.loads(f.read_text())
        k = len(u["x"])
        step = max(1, -(-k // n))
        keep = range(0, k, step)
        out[ds] = {"classes": u["classes"], "authors": u.get("authors", []), "disease": u.get("disease", []),
                   "source": u.get("source", ""), "n_cells_total": u.get("n_cells_total", k),
                   **{key: [u[key][i] for i in keep] for key in ("x", "y", "c", "a", "d") if key in u}}
    return {"umaps": out} if out else {}


def species_split():
    """With [tests] match_species the page splits claims, statements and datasets by species (claim organisms from
    claims/claim_species.tsv); without it nothing is added and the page is as before."""
    return {"species_split": True} if cfg.CONFIG.get("tests", {}).get("match_species", False) else {}


def synthesis_data(db):
    """The synthesis layer of a store built with [synthesis] (docs/synthesis.md): statements, members, strata and the
    landing narrative; the page then opens on the summary. A store without it adds nothing and the page is as before."""
    con = sqlite3.connect(db)
    have = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table' AND name LIKE 'synthesis_%'")}
    if "synthesis_statement" not in have:
        con.close()
        return {}
    out = {k: recs(pd.read_sql(f"SELECT * FROM synthesis_{t}", con))
           for k, t in (("statements", "statement"), ("members", "member"), ("strata", "stratum"), ("sections", "section"))}
    for k in ("claim_stratum", "dataset_stratum"):
        if f"synthesis_{k}" in have:
            t = pd.read_sql(f"SELECT * FROM synthesis_{k}", con).dropna()
            out[k] = dict(zip(t.iloc[:, 0], t.iloc[:, 1]))
    con.close()
    return {"synthesis": out}


def groups_data(db):
    """Group comparisons ([groups], oktopy.groups) and the other species' tests ([tests] cross_species): context shown
    on each claim page. A store without them adds only the dataset attributes the "group by" menu sorts on."""
    con = sqlite3.connect(db)
    have = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
    in_store = {r[0] for r in con.execute("SELECT dataset FROM dataset")}  # a public store: its datasets only
    out = {}
    if "claim_dataset_species" in have:
        t = pd.read_sql("""SELECT claim_id c, dataset d, role, variant v, region_match rm, outcome o, effect, z, p,
                         n_case nc, n_ref nr, regions_tested reg, classes_tested cls, note, contrast con,
                         claim_contrast cc FROM claim_dataset_species""", con)
        for k in ("effect", "z", "p"):
            t[k] = pd.to_numeric(t[k], errors="coerce")
        out["species_tests"] = recs(t)
    if "claim_rating_scope" in have:  # ratings beyond the claim's scope: per other region and per other species
        sc = pd.read_sql("""SELECT claim_id c, facet, target, family, verdict, certainty, k_tests k, score,
                            score_loo_min lmin, score_loo_max lmax, n_for, n_against FROM claim_rating_scope""", con)
        out["species_rating"] = recs(sc[sc.facet.eq("species")].drop(columns="facet"))
        out["region_rating"] = recs(sc[sc.facet.eq("region")].drop(columns="facet"))
    if "claim_dataset_region" in have:  # [rating] region_scope = "claimed": the claim's own rating is in its region
        out["region_scope"] = True
        t = pd.read_sql("""SELECT claim_id c, dataset d, role, variant v, target_region tr, outcome o, effect, z, p,
                         n_case nc, n_ref nr, regions_tested reg, classes_tested cls, note FROM claim_dataset_region""",
                        con)
        for k in ("effect", "z", "p"):
            t[k] = pd.to_numeric(t[k], errors="coerce")
        out["region_tests"] = recs(t[t.d.isin(in_store)])
    if "claim_group" in have:
        out["group"] = recs(pd.read_sql("SELECT * FROM claim_group", con))
        out["diff"] = recs(pd.read_sql("SELECT * FROM claim_group_diff", con))
    con.close()
    from oktopy import groups
    s = groups.settings(cfg.CONFIG)
    if s is not None:
        f = cfg.REPO / "inventory" / "datasets.tsv"
        out["by"] = dict(s[0])  # grouping name -> column ("region" = the regions each test used)
        attrs = groups.attributes(pd.read_csv(f, sep="\t", dtype=str), *s) if f.exists() else {}
        out["attrs"] = {d: a for d, a in attrs.items() if d in in_store}
        per_test = [k for k, col in s[0].items() if col == "contrast"]
        if per_test:  # a "contrast" grouping: each test's comparison and its group label (mouse models kept apart)
            con = sqlite3.connect(db)
            t = pd.read_sql("SELECT DISTINCT claim_id c, dataset d, contrast FROM claim_dataset", con)
            cons = set(t.contrast.dropna())
            if "claim_dataset_species" in have:
                cons |= set(pd.read_sql("SELECT DISTINCT contrast FROM claim_dataset_species", con).contrast.dropna())
            con.close()
            ev = {}
            for r in t.dropna(subset=["contrast"]).itertuples():
                ev.setdefault(r.c, {})[r.d] = r.contrast
            out["ev_contrast"] = ev
            out["contrast_labels"] = {k: groups.contrast_labels(cons, s[1].get(k, [])) for k in per_test}
    return {"groups": out} if out else {}


def render(d, template=TEMPLATE):
    f = d.get("field", {})
    page = Path(template).read_text()
    page = page.replace("__TITLE__", _html.escape(f.get("title", "Claim atlas")))
    page = page.replace("__BRAND__", _html.escape(f.get("brand", f.get("title", "Claim atlas"))))
    return page.replace("/*__DATA__*/null", json.dumps(d, separators=(",", ":"), default=str))


def write(page, out, artifact=True):
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page)
    if artifact:  # claude.ai Artifact version: the publisher adds the doctype/head/body skeleton
        head, body = page.split("<body>", 1)
        art = head[head.index("<title>"):head.index("</head>")] + body.rsplit("</body>", 1)[0]
        out.with_name(out.stem + ".artifact.html").write_text(art)
    return out


def _call(spec, *args):
    mod, fn = spec.split(":")
    return getattr(importlib.import_module(mod), fn)(*args)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--public", action="store_true", help="public atlas (questions go to the public issue form)")
    ap.add_argument("--db", help="claim store (default: the project's; for --public, a release's store)")
    ap.add_argument("--out", help="output HTML")
    a = ap.parse_args(sys.argv[1:] if argv is None else argv)
    db = Path(a.db) if a.db else cfg.STORE_DB
    if not db.exists():
        sys.exit(f"no claim store at {db}: run `oktopy store` first")
    d = data(db, a.public)
    if ATLAS.get("extras"):
        d.update(_call(ATLAS["extras"], d, a.public) or {})
    if ATLAS.get("gene_meta") and not d.get("genes"):  # the Genes pages from the DE cache (opt-in)
        d.update(gene_meta([x["dataset"] for x in d["datasets"]], list(ATLAS["gene_meta"]), d["gene_claims"],
                           labels=ATLAS.get("gene_meta_labels")))
    tpl = ROOT / ATLAS["template"] if ATLAS.get("template") else TEMPLATE
    default = ATLAS.get("out", "reports/atlas.html")
    out = Path(a.out) if a.out else ROOT / (default.replace(".html", "_public.html") if a.public else default)
    if not d.get("manuscripts") and (out.parent / "papers" / "index.html").exists():  # pages beside the page
        d["papers_href"] = "papers/index.html"
    write(render(d, tpl), out, artifact=not a.public)
    print(f"{out} ({out.stat().st_size / 1e6:.1f} MB): {len(d['claims'])} claims, {len(d['datasets'])} datasets, "
          f"{len(d['evidence'])} tests, {len(d['kg']['nodes'])} graph nodes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
