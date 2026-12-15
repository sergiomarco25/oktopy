"""Why each untested claim has no test (oktopy 0.9.0): one category from a fixed list, a code within it, a reason in
plain words and what would make the claim testable.

A claim is untested when no dataset gave an informative test. That can mean very different things: the data have too
few donors, the claim needs chromatin or spatial data, the paper never gives the gene list it describes, a gene-set
library or a mapping row has not been added yet, the engine has no test for the design, or the claim is about an
experiment no atlas can repeat. Lumped together they read as "untestable"; kept apart they say what to do next.

Categories (fixed; every untested claim gets exactly one, so the counts add up to the untested total):
  data         not enough data of the same kind: no dataset has the comparison, the claimed region or species, or
               every dataset that has it has too few donors, nuclei or detected genes
  modality     needs another kind of data: chromatin (ATAC), spatial, protein / histology / imaging, genetics (GWAS,
               eQTL), bulk or another cohort or assay
  publication  the paper does not give what a test needs: no gene list and no named set that fits, a subpopulation
               without labels or markers, a score of its own that cannot be rebuilt
  resource     needs an outside resource not yet added: a gene-set library, regulons (TF targets), another study's list
  engine       needs a test the engine does not have yet (trajectories, networks, rankings, comparisons it cannot make)
  curation     needs curation in the project: a mapping row, subpopulation labels, a contrast, or a test switch
  by_design    cannot be tested with these data by design: in vitro or in vivo experiments, lineage tracing,
               perturbations, method or annotation statements
  unclear      none of the rules fit: a claim to look at (drive this bucket to zero with claims/untested_reasons.tsv)

How a category is found (first rule that fits): a curated row in claims/untested_reasons.tsv; else the claim's own
fields (test template, context status, `requires`, `testable_with`) and the notes its not-testable rows carry (counted
over datasets), and its wording only to tell kinds of claims apart (a named process from a subpopulation). Each row
records `source` (curated / derived) and `evidence` (the notes counted: "no signature genes (19 datasets)").

claims/untested_reasons.tsv (curated override; optional): claim_id, category, reason, and optionally code and fix.
`category` is one of the keys above or a code (e.g. "modality.atac"); free text from earlier versions ("protein or
histology measure", "no engine test for this design (trajectory)") is read with the same rules.

Outputs (written by `oktopy rating`, next to claim_rating.tsv):
  claims/store/claim_untested.tsv    one row per untested claim: claim_id, category, code, label, reason, fix, source,
                                     evidence, n_datasets
  claims/store/untested_counts.tsv   counts per category and code (with each category's total)
and a column `untested_category` in claim_rating.tsv. The store loads both tables (claim_untested, untested_counts).
"""
import re

import pandas as pd

from oktopy import config as cfg

ROOT = cfg.REPO
OVERRIDE_FILE = ROOT / "claims" / "untested_reasons.tsv"
TESTS = cfg.CONFIG.get("tests", {})

CATEGORIES = {
    "data": "Not enough data of the same kind",
    "modality": "Needs another kind of data",
    "publication": "The paper does not give what a test needs",
    "resource": "Needs an outside resource not yet added",
    "engine": "Needs a test the engine does not have yet",
    "curation": "Needs curation in the project",
    "by_design": "Cannot be tested with these data, by design",
    "unclear": "Unclear: to look at",
}

# code -> (reason, what would make it testable)
CODES = {
    "data.no_comparison": ("No dataset has the comparison the claim makes.",
                           "A dataset with that comparison (the groups, stage or measure the claim compares)."),
    "data.too_few": ("Every dataset with the comparison has too few donors, nuclei or detected genes for a test.",
                     "More donors, or deeper data in the cell types the claim names."),
    "data.species": ("Only datasets of another species have the comparison; the claim is rated in its own species.",
                     "A dataset of the claim's species, or the cross-species tests ([tests] cross_species)."),
    "data.region": ("Tested only outside the claimed region; those tests are rated apart.",
                    "A dataset of the claimed region."),
    "data.model": ("The model or treatment the claim is about is not in the project.",
                   "A dataset of that model."),
    "modality.atac": ("The claim is about chromatin accessibility; the project has expression data only.",
                      "Harmonised snATAC data and a chromatin test."),
    "modality.spatial": ("The claim is about position in tissue (niches, neighbours, layers).",
                         "Spatial data with the claim's cell types and a spatial test."),
    "modality.protein": ("The claim rests on protein, histology or imaging measurements.",
                         "None in expression data; matched protein or imaging data."),
    "modality.genetics": ("The claim needs genetics: GWAS summary statistics, eQTL or genotypes.",
                          "The summary statistics or genotypes (a download, to approve first)."),
    "modality.bulk": ("The claim rests on bulk RNA, another cohort or another assay not in the project.",
                      "That cohort or assay."),
    "publication.no_genes": ("The paper names a process or programme but gives no gene list, and no named gene set "
                             "fits it.", "The authors' gene list (supplement or request)."),
    "publication.no_markers": ("The claim is about the authors' subpopulation, and neither its labels nor markers "
                               "to find it are available.", "The authors' cell labels or marker genes."),
    "publication.own_score": ("The claim uses a score of the paper's own whose recipe is not reproducible from the "
                              "paper.", "The score's genes and weights, or code."),
    "publication.own_list": ("The claim uses the paper's own gene list, which is not available in usable form.",
                             "The list, extracted from the supplement."),
    "resource.geneset": ("The claim names a process with a standard gene set, but the project has no gene-set "
                         "library or the set is outside the ones added.",
                         "A gene-set library ([tests] genesets) with that set."),
    "resource.regulon": ("The claim is about transcription-factor activity or targets.",
                         "A regulon resource (e.g. CollecTRI; a download, to approve first)."),
    "resource.other_study": ("The claim compares with another study's gene list, which is not in the project.",
                             "That study's list."),
    "engine.trajectory": ("The claim is about a trajectory or pseudotime; the engine has no trajectory test.",
                          "A trajectory test (or a curated design)."),
    "engine.within": ("The claim compares within one group (one subpopulation against another) with a template that "
                      "has no within-group test.", "A within-group test for this template."),
    "engine.sex": ("The claim compares sexes with a template that has no sex test.", "A sex test for this template."),
    "engine.subtype_de": ("The claim is about differential expression inside subtypes; the DE cache holds broad "
                          "classes only.", "DE per subpopulation."),
    "engine.other": ("The claim's design (a network, ranking, correlation or count) has no engine test.",
                     "A curated design ([tests] designs) or a new test."),
    "curation.geneset_row": ("The claim names a process and the gene-set library is on, but no set is mapped to it.",
                             "A row in claims/geneset_claims.tsv."),
    "curation.landscape_row": ("The claim is about the shape of the DE results (counts, specificity, overlap) and has "
                               "no row in claims/landscape.tsv.", "A row in claims/landscape.tsv."),
    "curation.state": ("The claim is about a subpopulation that is labelled or has markers, but it is not mapped to "
                       "state labels.", "config/states.toml and claims/state_claims.tsv (or claims/state_labels.tsv)."),
    "curation.state_labels": ("The subpopulation's labels are not reliable in the datasets tried (marker check "
                              "failed or the labels do not resolve it).",
                              "Better references or markers for the subpopulation."),
    "curation.contrast": ("The claim's comparison was not matched to a contrast of the project.",
                          "A contrast in config/contrasts.toml or claims/contrast_overrides.tsv."),
    "curation.switch": ("A test for this claim exists in oktopy but the project has not turned it on.",
                        "The [tests] switch named in the reason."),
    "curation.within_row": ("A within-group communication test exists, but the claim has no row saying which cells "
                            "and pairs to compare.", "A row in claims/communication_within.tsv."),
    "by_design.experiment": ("The claim is about an experiment (in vitro, organoids, perturbation, lineage tracing, "
                             "treatment) that observational atlas data cannot repeat.", "None in these data."),
    "by_design.method": ("The claim is a statement about methods, annotation or clustering, not biology.",
                         "None; it describes the analysis."),
    "by_design.other": ("The claim was marked not testable at extraction (its design cannot be tested in "
                        "single-nucleus expression data).", "None in these data."),
    "unclear": ("No rule fits this claim.", "A curated row in claims/untested_reasons.tsv."),
}

COLUMNS = ["claim_id", "category", "code", "label", "reason", "fix", "source", "evidence", "n_datasets"]


def K(text, *pats):
    return any(re.search(p, str(text), re.I) for p in pats)


# wording of kinds of claims (used only to tell kinds apart once the evidence says "no genes")
PROTEIN = r"\bstain|immuno|\bIHC\b|histolog|RNAscope|in situ hybrid|\bFISH\b|imaging|western|protein level|\bMRI\b|" \
          r"microscop|proteom|\bELISA\b|morpholog|micro-?CT"
EXPERIMENT = r"in vitro|organoid|iPSC|\bculture|knock-?(out|down)|overexpress|lineage[- ]trac|CRISPR|\btreat|" \
             r"inhibit|mice lacking|deficient|-deleted|\bdeletion\b|transplant|grafted|ablation|fate[- ]map|" \
             r"pneumonectomy|perturb"
METHOD = r"\bcluster(ing|s)? (were|was|identif)|annotation|integration|\bmethod|resolution|we identif|classif|" \
         r"label transfer|batch"
ATAC = r"chromatin|ATAC|accessib|enhancer|\bpeaks?\b|cis-regulatory|motif"
SPATIAL = r"spatial|Visium|Xenium|MERFISH|neighbo(u)?rhood|niche|proximity|adjacent to|lying over|\blayers?\b.*depth|" \
          r"slide-seq|in tissue sections"
GENETICS = r"GWAS|eQTL|heritab|risk (loci|variant|gene)|polygenic|genotyp|\bSNP|mutation (status|carrier)|carriers? of|" \
           r"fine-mapp|colocali"
BULK = r"\bbulk\b|BAL(F)?\b|plasma|serum|another cohort|external (cohort|dataset)|microarray|long-read"
PROCESS = r"pathway|process|programme|program|module|genes\b|response|metabolism|biosynth|autophagy|synap|" \
          r"signall?ing|function|enriched|\bGO\b|cohesin|mitochond|oxidative|inflammat|lipid|cholesterol|immune|" \
          r"prolifer|cell cycle|stress|phagocyt|senescen|apoptos|translation|ribosom|myelin|adhesion|matrix|" \
          r"angiogen|interferon|hypoxi|glycoly|transport"
LANDSCAPE = r"\bDEGs?\b|differentially expressed genes|cell[- ]type[- ]specific (changes|DEGs|genes)|overlap(s|ped)? " \
            r"(significantly )?with|shared DEGs|most (DE|genes)|number of (DE|changed|changing) genes|" \
            r"transcriptional changes|genes (changed|altered) (at|in)"
TF = r"transcription factor|\bTF\b|regulon|targets of [A-Z0-9]+|inferred [A-Z0-9]+ .*activity|SCENIC"
SUBPOP = r"subpopulation|supertype|subtype|subcluster|community|\bstates?\b|cluster|\bMG\d|Mic\.|Ast\.|Oli\.|" \
         r"Exc\.|c\d+_\d|[A-Z0-9]+(\+|hi|high)\b|-like\b|\b[A-Z]+[-_]?\d\b"
OTHER_STUDY = r"et al\.|another (study|dataset)|previous(ly)? (report|stud)|mouse model (list|signature)|" \
              r"overlap .* (of|with) (those|the genes) (of|in)"
OWN_SCORE = r"\bTPS\b|pathology score|transcriptomic pathology|own score|composite score|\bindex\b"


def category_of(code):
    return code.split(".")[0] if code != "unclear" else "unclear"


def note_counts(t):
    """{note pattern: number of datasets} over a claim's not-testable rows."""
    if t is None or t.empty:
        return {}
    nt = t[t.outcome.astype(str).eq("not_testable")]
    pat = nt.note.astype(str).str.replace(r"\d+(\.\d+)?", "#", regex=True).str.strip()
    return nt.assign(_p=pat).groupby("_p").dataset.nunique().sort_values(ascending=False).to_dict()


def evidence_text(counts, top=3):
    return " | ".join(f"{k} ({v} dataset{'s' if v != 1 else ''})" for k, v in list(counts.items())[:top])


def from_text(text):
    """A code from free text (a curated category written in words, or a claim's `requires`/`testable_with`)."""
    s = str(text)
    if not s.strip():
        return None
    low = s.strip().lower()
    if low in CODES:
        return low
    if low in CATEGORIES:
        return {"data": "data.no_comparison", "modality": "modality.bulk", "publication": "publication.no_genes",
                "resource": "resource.geneset", "engine": "engine.other", "curation": "curation.state",
                "by_design": "by_design.other", "unclear": "unclear"}[low]
    rules = [
        (r"contrast absent|comparison (absent|not available)|no dataset (has|with|samples)|not_available", "data.no_comparison"),
        (r"too few|genes not detected|not enough (donors|units|nuclei)|underpowered", "data.too_few"),
        (r"model not in|mouse line|other model", "data.model"),
        (r"lineage tracing|perturbation|in vitro|organoid|experiment", "by_design.experiment"),
        (r"method|annotation claim|conceptual", "by_design.method"),
        (PROTEIN, "modality.protein"),
        (r"eQTL|GWAS|genetic", "modality.genetics"),
        (ATAC, "modality.atac"),
        (r"spatial|niche|position", "modality.spatial"),
        (r"bulk|other cohort", "modality.bulk"),
        (r"gene list not available|own gene list", "publication.own_list"),
        (r"subpopulation not labelled|no markers", "publication.no_markers"),
        (r"own score|derived score", "publication.own_score"),
        (r"another study|other study", "resource.other_study"),
        (r"regulon|TF (activity|targets)", "resource.regulon"),
        (r"gene[- ]set (library|resource)|outside MSigDB|CTD", "resource.geneset"),
        (r"trajector|pseudotime", "engine.trajectory"),
        (r"within[- ]group", "engine.within"),
        (r"no engine test|count of changing|ranking|network|continuum|cell-cycle phase|communication", "engine.other"),
        (r"mapping row|not mapped|curat", "curation.state"),
    ]
    for pat, code in rules:
        if re.search(pat, s, re.I):
            return code
    return None


def overrides():
    if not OVERRIDE_FILE.is_file():
        return {}
    t = pd.read_csv(OVERRIDE_FILE, sep="\t", dtype=str, keep_default_na=False)
    t = t[t.claim_id.ne("claim_id")]
    out = {}
    for r in t.itertuples(index=False):
        d = r._asdict()
        code = str(d.get("code", "") or "").strip().lower()
        code = code if code in CODES else (from_text(d.get("category", "")) or from_text(d.get("reason", "")) or "unclear")
        out[r.claim_id] = (code, str(d.get("reason", "") or ""), str(d.get("fix", "") or ""))
    return out


def _switches():
    from oktopy import retest
    return {"genesets": bool(TESTS.get("genesets")), "landscape": retest.LANDSCAPE_ON, "communication": retest.COMM_ON,
            "states": retest.STATES_ON, "designs": retest.DESIGNS_ON}


def _mapped(claim_id):
    """Which mapping files list the claim."""
    out = set()
    for name in ("geneset_claims", "landscape", "state_claims", "state_labels", "communication_within", "design_tests"):
        f = ROOT / "claims" / f"{name}.tsv"
        if f.is_file():
            try:
                ids = pd.read_csv(f, sep="\t", dtype=str, comment="#", usecols=["claim_id"]).claim_id
            except ValueError:
                continue
            if claim_id in set(ids):
                out.add(name)
    return out


def derive(c, t, sw, mapped, rating_reason="", avail=None):
    """(code, specific reason or "") for one untested claim: c = its claim row, t = its claim x dataset rows."""
    tmpl, status = str(c.get("test_template", "")), str(c.get("context_status", ""))
    con, state = str(c.get("contrast", "")), str(c.get("cell_state", "") or "")
    stmt = str(c.get("statement", ""))
    req = f"{c.get('requires', '') or ''} {c.get('testable_with', '') or ''}"
    nc = note_counts(t)
    notes = " ".join(nc)
    has = lambda *p: K(notes, *p)

    if str(rating_reason).startswith("not tested in the claimed region"):
        return "data.region", rating_reason
    # marked not testable at extraction
    if tmpl == "not_testable" or status == "not_testable":
        for pat, code in ((EXPERIMENT, "by_design.experiment"), (PROTEIN, "modality.protein"),
                          (ATAC, "modality.atac"), (SPATIAL, "modality.spatial"), (GENETICS, "modality.genetics"),
                          (BULK, "modality.bulk"), (METHOD, "by_design.method")):
            if K(req, pat) or K(stmt, pat):
                return code, ""
        return "by_design.other", ""
    if tmpl == "chromatin_da" or has(r"needs ATAC") or K(req, r"^\s*atac"):
        return "modality.atac", ""
    if tmpl == "spatial_neighbourhood" or K(req, r"spatial"):
        return "modality.spatial", ""
    if tmpl == "genetic_enrichment":
        if has(r"fixed by the source paper"):
            return "by_design.other", ("The claim's gene set is fixed by the source paper's own genetics; it was "
                                       "checked once and cannot be re-tested in other expression data.")
        return "modality.genetics", ""
    if K(req, GENETICS) and not has(r"no signature genes"):
        return "modality.genetics", ""
    for pat, code in ((PROTEIN, "modality.protein"), (ATAC, "modality.atac"), (SPATIAL, "modality.spatial")):
        if K(req, pat):  # the claim needs a measurement the project does not have (extraction's `requires`)
            return code, ""
    if tmpl == "trajectory":
        return "engine.trajectory", ""
    # comparisons no dataset has
    if status == "not_available" or con == "not_available" or has(r"^not_available"):
        return "data.no_comparison", ""
    if status == "no contrast" or has(r"^no contrast"):
        return "curation.contrast", ""
    # communication
    if tmpl == "communication_liana" and con == "within":
        if "communication_within" in mapped:
            return ("data.too_few" if has(r"too few|enough units") else "curation.state_labels"
                    if has(r"labels|AUROC") else "unclear"), ""
        if sw.get("communication_within"):
            return "curation.within_row", ""
        return "engine.within", ("Within-group cell-cell communication (one subpopulation against another in the same "
                                 "donors) has no engine test before oktopy 0.9.")
    if tmpl == "communication_liana" and not sw["communication"] and has(r"no signature genes"):
        return "curation.switch", "A ligand-receptor test exists ([tests] communication) but is off."
    # subpopulation labels
    if has(r"marker AUROC|do not resolve|canonical markers measured") and not has(r"enough units"):
        return "curation.state_labels", ""
    if has(r"no labels for|labels exist only in|needs (the authors|inhibitory) subpopulation"):
        return "publication.no_markers", ""
    # landscape
    if "landscape" in mapped:
        return ("data.too_few" if has(r"enough units") else "unclear"), ""
    # no genes
    if has(r"no signature genes") or (not nc and tmpl in ("geneset_shift", "de_pseudobulk", "state_signature",
                                                          "pathology_correlation")):
        if "state_claims" in mapped or "state_labels" in mapped:
            return "data.too_few", ""
        if K(stmt, OWN_SCORE) or K(state, OWN_SCORE):
            return "publication.own_score", ""
        if K(state, r"module|hotspot|\bWGCNA\b|co-?expression program"):
            return "publication.own_list", ("The claim is about a gene module of the paper's own analysis, whose "
                                            "genes are not available as a list.")
        if K(stmt, TF):
            return "resource.regulon", ""
        if K(stmt, LANDSCAPE) and not K(stmt, r"enriched for|pathway"):
            if K(stmt, OTHER_STUDY):
                return "resource.other_study", ""
            if K(state, SUBPOP) or K(stmt, r"subtypes|subpopulations|across states"):
                return "engine.subtype_de", ""
            return ("curation.landscape_row" if sw["landscape"] else "curation.switch"), (
                "" if sw["landscape"] else "A DE-landscape test exists ([tests] landscape) but is off.")
        if state.strip() and K(f"{state} {stmt}", SUBPOP):
            return "curation.state", (
                "" if sw["states"] else "The claim is about a subpopulation; subpopulation tests ([tests] states) are "
                                        "off in this project.")
        if tmpl == "composition_donor" and state.strip():
            return "curation.state", ""
        if K(stmt, PROCESS):
            if "geneset_claims" in mapped:
                return ("data.too_few" if has(r"enough units|too few") else "unclear"), ""
            if sw["genesets"]:
                return "curation.geneset_row", ""
            return "resource.geneset", ""
        if tmpl in ("pathology_correlation", "composition_donor") and not state.strip():
            return ("data.too_few" if sw.get("share_along_stage") else "curation.switch"), ""
        return "publication.no_genes", ""
    if tmpl == "composition_donor" and has(r"enough units") and K(c.get("cell_types", ""), r"^\s*$|^all$|^ALL$"):
        return "engine.other", ("The claim is about every cell class at once (no class changes); the composition "
                                "test takes named classes.")
    if has(r"'within' with template"):
        return "engine.within", ""
    if has(r"'sex' with template"):
        return "engine.sex", ""
    if con == "within" and state.strip() and has(r"marker genes detected") and not (
            {"state_claims", "state_labels"} & mapped):
        return "curation.state", ("The claim compares the authors' subpopulation with other cells; it is not mapped "
                                  "to state labels, and the generic test found too few cells or marker genes.")
    if has(r"too few nuclei|enough units|marker genes detected"):
        if con not in ("", "within", "sex") and avail is not None and not avail(con):
            return "data.no_comparison", f"No dataset has both groups (or the measure) of the comparison '{con}'."
        return "data.too_few", ""
    if has(r"other species"):
        return "data.species", ""
    if has(r"handled in a later pass"):
        return "engine.other", ""
    if status == "no dataset":
        return "data.no_comparison", ""
    return "unclear", ""


def contrast_available(datasets):
    """A function contrast -> whether any of the datasets has the comparison: both groups among its units (the units
    tables of the DE cache), or for the stage contrast a stage value; None when no units table is found."""
    from oktopy import retest
    tabs = {}
    for d in sorted(set(datasets)):
        try:
            ut = retest.unit_table(d)
        except Exception:  # noqa: BLE001  (a dataset without a DE cache)
            ut = None
        if ut is not None:
            tabs[d] = ut
    if not tabs:
        return None
    stage_cols = list(retest.STAGE.get("columns", []))

    def has(con):
        for c in str(con).split("+"):
            for ut in tabs.values():
                if c in ut and {"case", "ref"} <= set(ut[c].astype(str)):
                    return True
                if c == retest.STAGE_CONTRAST and any(sc in ut and pd.to_numeric(ut[sc], errors="coerce").nunique() >= 3
                                                      for sc in stage_cols + ["stage"]):
                    return True
                if c not in ("within", "sex") and c in ut and pd.to_numeric(ut[c], errors="coerce").nunique() >= 3:
                    return True  # a continuous measure
        return False
    return has


def classify(rating, claims, tests):
    """claim_untested rows for the claims whose verdict is Untested. rating: claim_rating rows (claim_id, verdict,
    reasons); claims: the store's claim table; tests: its claim_dataset rows."""
    sw = _switches()
    sw["communication_within"] = (ROOT / "claims" / "communication_within.tsv").is_file()
    sw["share_along_stage"] = bool(TESTS.get("share_along_stage"))
    ov = overrides()
    avail = contrast_available(tests.dataset) if len(tests) else None
    cl = claims.drop_duplicates("claim_id").set_index("claim_id")
    by = dict(tuple(tests.groupby("claim_id"))) if len(tests) else {}
    rows = []
    for r in rating[rating.verdict.eq("Untested")].itertuples(index=False):
        cid = r.claim_id
        c = cl.loc[cid].to_dict() if cid in cl.index else {}
        t = by.get(cid)
        nc = note_counts(t)
        if cid in ov:
            code, reason, fix = ov[cid]
            source = "curated"
        else:
            code, reason = derive(c, t, sw, _mapped(cid), getattr(r, "reasons", ""), avail)
            fix, source = "", "derived"
        base_reason, base_fix = CODES[code]
        rows.append({"claim_id": cid, "category": category_of(code), "code": code,
                     "label": CATEGORIES[category_of(code)], "reason": reason or base_reason, "fix": fix or base_fix,
                     "source": source, "evidence": evidence_text(nc),
                     "n_datasets": int(t.dataset.nunique()) if t is not None else 0})
    return pd.DataFrame(rows, columns=COLUMNS)


def counts(u):
    """Counts per category and code, each category followed by its codes; a last row 'all'."""
    rows = []
    for cat, label in CATEGORIES.items():
        s = u[u.category.eq(cat)]
        rows.append({"category": cat, "code": "", "label": label, "n": len(s)})
        for code, n in s.code.value_counts().sort_index().items():
            rows.append({"category": cat, "code": code, "label": CODES[code][0], "n": int(n)})
    rows.append({"category": "all", "code": "", "label": "All untested claims", "n": len(u)})
    return pd.DataFrame(rows)
