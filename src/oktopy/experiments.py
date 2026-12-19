"""Experiments: the orthogonal wet-lab experiments (in situ hybridisation, immunostaining, RT-qPCR, western blot,
cell and animal models, ...) that the authors of a paper ran to check one of its sequencing claims.

An experiment is shown with the claims it checks, never rated: no verdict, certainty or score reads these records.

Files:
  claims/experiments/<paper_id>.yaml   one list of records per paper, ids <paper_id>-E<nn> (format: claims/SCHEMA.md)
  claims/experiments.yaml              all records, written by `oktopy merge`
  claims/vocab/target_aliases.tsv      protein or antibody name -> gene symbol (alias, symbol, note)
  config/schema.toml [experiment]      required fields, vocabularies, field descriptions and claim_modalities: the
                                       modalities that may appear only in experiment records, never in a claim

`check` holds every rule a project's records must meet (schema, links, no claim stored twice, agreement with the
linked claim, gene symbols); `oktopy merge`, the store and the project tests all call it, so the rules live in one
place. Standard library plus PyYAML; jsonschema when present.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

import yaml

from oktopy import config as cfg

ROOT = cfg.REPO
EXP_DIR = ROOT / "claims" / "experiments"
MERGED = ROOT / "claims" / "experiments.yaml"
ALIASES = ROOT / "claims" / "vocab" / "target_aliases.tsv"

LIST_FIELDS = ("claims", "targets", "counterstain")
# columns of the store's experiment table, in this order (lists joined by ";")
COLUMNS = ["experiment_id", "paper", "claims", "statement", "quote", "figure", "figure_url", "assay", "readout",
           "targets", "counterstain", "marker_check", "region", "cell_type", "cell_state", "comparison", "direction",
           "n_case", "n_ref", "n_units", "unit_of_analysis", "tissue_source", "result", "reported_stat",
           "former_claim_id", "notes"]
QUOTE_WORDS = 40
# The direction of an experiment against the direction of its claim: +1 and -1 are the two senses of a change,
# 0 is no direction ("exists", "NA"). Defined here only; every check that compares directions reads it.
SIGN = {"up": 1, "enriched": 1, "associated_pos": 1, "down": -1, "depleted": -1, "associated_neg": -1,
        "exists": 0, "NA": 0}
AGREE = ("confirms", "direction_only")       # results that must agree with the claim in direction and comparison
NO_COMPARISON = "none"                         # comparison of a record without a group contrast
# contrast kinds (config/contexts.toml [contrast_labels]) that are no two-group contrast
NOT_A_CONTRAST = {"within", "unassigned", "not_available", ""}
# claim types that assert no group difference by themselves
NO_CONTRAST_TYPES = {"state_existence", "other", "trajectory"}
# a record whose comparison resolves to another contrast than its claim's says so in its notes with these words
COMPARISON_NOTE = "comparison differs"
# claim field: why a claim that rests only on experiment modalities stays a claim (a conclusion of the paper that no
# sequencing claim states); such a claim needs a record that documents the experiment
KEPT = "kept_as_claim"


def sign(direction):
    return SIGN.get(str(direction or "NA").strip(), 0)


def same_direction(a, b):
    return sign(a) != 0 and sign(a) == sign(b)


def opposite_direction(a, b):
    return sign(a) != 0 and sign(a) == -sign(b)


def as_list(v):
    if v is None or v == "":
        return []
    if isinstance(v, list):
        return [str(x).strip() for x in v if str(x).strip()]
    return [x.strip() for x in re.split(r"[;,]", str(v)) if x.strip()]


def settings(spec=None):
    """The project's [experiment] table of config/schema.toml (empty defaults without one)."""
    if spec is None:
        from oktopy import schema
        spec = schema.SPEC
    e = spec.get("experiment", {})
    return dict(claim_modalities=list(e.get("claim_modalities", [])), required=list(e.get("required", [])),
                vocab={k: list(v) for k, v in e.get("vocab", {}).items()}, text=dict(e.get("text", {})))


def load(exp_dir=EXP_DIR):
    """[(paper_id, records)] from claims/experiments/<paper_id>.yaml, files in name order."""
    exp_dir = Path(exp_dir)
    if not exp_dir.is_dir():
        return []
    return [(f.stem, yaml.safe_load(f.read_text()) or []) for f in sorted(exp_dir.glob("*.yaml"))]


def load_merged(path=MERGED):
    path = Path(path)
    return (yaml.safe_load(path.read_text()) or []) if path.is_file() else []


def read_aliases(path=ALIASES):
    """{alias: symbol} from claims/vocab/target_aliases.tsv (empty when the file is absent)."""
    path = Path(path)
    if not path.is_file():
        return {}
    with open(path, newline="") as fh:
        return {r["alias"].strip(): (r.get("symbol") or "").strip() for r in csv.DictReader(fh, delimiter="\t")
                if (r.get("alias") or "").strip()}


def claim_contrasts(claims, contexts_tsv=None):
    """{claim id: contrast code}: claims/contexts.tsv (overrides included) where it lists the claim, else the
    comparison text through the config/contexts.toml rules."""
    from oktopy.contexts import contrast_of
    out = {}
    f = Path(contexts_tsv or ROOT / "claims" / "contexts.tsv")
    if f.is_file():
        with open(f, newline="") as fh:
            out = {r["claim_id"]: r.get("contrast") or "" for r in csv.DictReader(fh, delimiter="\t")}
    for c in claims:
        out.setdefault(c.get("id"), contrast_of(c.get("comparison", "")))
    return out


def check(groups, claims, *, claim_contrast, contrast_of, kind_of, aliases=None, claim_modalities=(), validator=None):
    """Every rule of the experiment records; returns [(item, field, problem)], empty when all hold.

    groups           [(paper_id, records)] as `load` returns them
    claims           the claims as dicts (claims/claims.yaml)
    claim_contrast   {claim id: contrast code}
    contrast_of      comparison text -> contrast code (config/contexts.toml rules)
    kind_of          contrast code -> contrast kind ([contrast_labels]; "" when unknown)
    aliases          {alias: symbol} of claims/vocab/target_aliases.tsv
    claim_modalities modalities that only experiments may have
    validator        a jsonschema validator for one record (schema.experiment_schema()), or None
    """
    problems = []
    add = lambda item, field, msg: problems.append((item, field, msg))  # noqa: E731
    by_id = {c.get("id"): c for c in claims}
    only = set(claim_modalities)
    aliases = aliases or {}

    # claims: no modality reserved for experiments (rule 4), unless the claim says why it is kept as a claim
    kept = {c.get("id") for c in claims if str(c.get(KEPT) or "").strip()}
    for c in claims:
        mods = set(as_list(c.get("modality")))
        if mods & only and c.get("id") not in kept:
            add(c.get("id"), "modality", f"{', '.join(sorted(mods & only))} belongs in an experiment record, not a claim"
                                         f" (or say in {KEPT} why it stays a claim)")
        elif c.get("id") in kept and not mods & only:
            add(c.get("id"), KEPT, f"set only on a claim that rests on {', '.join(sorted(only)) or 'experiment modalities'}")
    linked_any = set()

    seen_ids, former, quotes, keys = set(), {}, {}, {}
    claim_quotes = {str(c.get("quote") or "").strip().lower(): c.get("id") for c in claims if c.get("quote")}
    for pid, recs in groups:
        if not isinstance(recs, list):
            add(pid, "file", "not a YAML list")
            continue
        for k, r in enumerate(recs, 1):
            if not isinstance(r, dict):
                add(f"{pid}[{k}]", "record", "not a mapping")
                continue
            eid = str(r.get("id") or f"{pid}-E?")
            # 1. schema, id format and numbering
            if validator is not None:
                for e in validator.iter_errors(r):
                    add(eid, ".".join(map(str, e.path)) or "record", e.message[:160])
            if eid != f"{pid}-E{k:02d}":
                add(eid, "id", f"expected {pid}-E{k:02d} (ids are <paper>-E<nn>, numbered in order)")
            if eid in seen_ids:
                add(eid, "id", "duplicate")
            seen_ids.add(eid)
            if r.get("paper") != pid:
                add(eid, "paper", f"{r.get('paper')} != file {pid}")
            q = str(r.get("quote") or "").strip()
            if len(q.split()) > QUOTE_WORDS:
                add(eid, "quote", f"{len(q.split())} words (at most {QUOTE_WORDS})")
            if q and q.lower() in claim_quotes:
                add(eid, "quote", f"same quote as claim {claim_quotes[q.lower()]}: one experiment, stored twice")
            if q and q.lower() in quotes:
                add(eid, "quote", f"same quote as {quotes[q.lower()]}")
            quotes.setdefault(q.lower(), eid)
            key = (pid, str(r.get("figure") or "").strip(), tuple(sorted(as_list(r.get("targets")))),
                   str(r.get("comparison") or "").strip().lower())
            if key in keys:
                add(eid, "figure", f"same paper, figure, targets and comparison as {keys[key]}")
            keys.setdefault(key, eid)
            if r.get("former_claim_id"):
                fid = str(r["former_claim_id"])
                if fid in by_id:
                    add(eid, "former_claim_id", f"{fid} is still a claim: one experiment, stored twice")
                if fid in former:
                    add(eid, "former_claim_id", f"{fid} is also the former id of {former[fid]}")
                former.setdefault(fid, eid)
            # 6. targets are gene symbols
            for f in ("targets", "counterstain"):
                for t in as_list(r.get(f)):
                    if t in aliases:
                        add(eid, f, f"'{t}' is an alias: write the symbol {aliases[t] or '(see target_aliases.tsv)'}")
            # comparison and direction belong together
            comp = str(r.get("comparison") or "").strip()
            direction = str(r.get("direction") or "").strip()
            if comp.lower() == NO_COMPARISON and direction != "NA":
                add(eid, "direction", "comparison none needs direction NA")
            result = str(r.get("result") or "")
            notes = str(r.get("notes") or "").lower()
            linked = as_list(r.get("claims"))
            if not linked:
                add(eid, "claims", "links to no claim")
            linked_any.update(linked)
            for cid in linked:
                c = by_id.get(cid)
                # 2. the linked claim exists and is of the same paper
                if c is None:
                    add(eid, "claims", f"{cid} is not a claim")
                    continue
                if c.get("paper") != pid:
                    add(eid, "claims", f"{cid} is a claim of {c.get('paper')}, not of {pid}")
                # 3. the linked claim rests on sequencing, not only on experiment modalities
                mods = set(as_list(c.get("modality")))
                if mods and mods <= only and cid not in kept:
                    add(eid, "claims", f"{cid} rests only on {', '.join(sorted(mods))}: link a sequencing claim")
                # 5. the experiment agrees with what its result says about the claim
                cdir, ccode = c.get("direction"), claim_contrast.get(cid, "")
                if result in AGREE:
                    if not same_direction(direction, cdir):
                        add(eid, "direction", f"{result}: {direction} does not agree with {cid} ({cdir})")
                    rcode = contrast_of(comp)
                    same_text = comp.lower() == str(c.get("comparison") or "").strip().lower()
                    if not same_text and (not rcode or rcode != ccode) and COMPARISON_NOTE not in notes:
                        add(eid, "comparison", f"{result}: '{comp}' resolves to '{rcode or 'no contrast'}', {cid} to "
                                               f"'{ccode or 'no contrast'}'; explain in notes ('{COMPARISON_NOTE}: ...')")
                elif result == "contradicts":
                    if not opposite_direction(direction, cdir):
                        add(eid, "direction", f"contradicts: {direction} is not opposite to {cid} ({cdir})")
                elif result == "no_contrast":
                    if comp.lower() != NO_COMPARISON or direction != "NA":
                        add(eid, "result", "no_contrast needs comparison none and direction NA")
                    directional = (sign(cdir) != 0 and kind_of(ccode) not in NOT_A_CONTRAST
                                   and c.get("claim_type") not in NO_CONTRAST_TYPES)
                    if directional:
                        add(eid, "claims", f"no_contrast cannot check {cid}, a two-group contrast with a direction")
                elif result == "not_significant":
                    if comp.lower() == NO_COMPARISON:
                        add(eid, "result", "not_significant needs a comparison")
    for cid in sorted(k for k in kept if k and k not in linked_any and set(as_list(by_id[k].get("modality"))) & only):
        add(cid, KEPT, "kept as a claim, but no experiment record documents its experiment")
    return problems


def check_project(root=None, claims=None):
    """`check` on a project's files: claims/claims.yaml (or `claims`), claims/experiments/, the alias table, the
    contexts and config/schema.toml."""
    from oktopy import schema
    from oktopy.contexts import CONTRAST_LABELS, contrast_of
    root = Path(root or ROOT)
    if claims is None:
        f = root / "claims" / "claims.yaml"
        claims = (yaml.safe_load(f.read_text()) or []) if f.is_file() else []
    s = settings()
    return check(load(root / "claims" / "experiments"), claims,
                 claim_contrast=claim_contrasts(claims, root / "claims" / "contexts.tsv"), contrast_of=contrast_of,
                 kind_of=lambda code: (CONTRAST_LABELS.get(code) or ("",))[0], aliases=read_aliases(
                     root / "claims" / "vocab" / "target_aliases.tsv"), claim_modalities=s["claim_modalities"],
                 validator=validator(schema.experiment_schema()))


def validator(sch):
    try:
        import jsonschema
    except ImportError:  # the checks without the schema part
        return None
    return jsonschema.Draft7Validator(sch)


def flat(r):
    """One record as a store row (lists joined by ';')."""
    out = {}
    for k in COLUMNS:
        v = r.get("id") if k == "experiment_id" else r.get(k)
        out[k] = ";".join(as_list(v)) if k in LIST_FIELDS or isinstance(v, list) else ("" if v is None else v)
    return out


def tables(records):
    """(experiment rows, experiment_claim rows) for the store."""
    exp = [flat(r) for r in records if isinstance(r, dict)]
    links = [dict(experiment_id=r.get("id"), claim_id=c) for r in records if isinstance(r, dict)
             for c in as_list(r.get("claims"))]
    return exp, links
