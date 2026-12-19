"""Claim schema of a project: JSON Schema (draft-07) for published claims and for the project's own findings, built
from config/schema.toml (required fields, controlled vocabularies, field descriptions), so a new field changes its
vocabularies without code.

  claim.schema.json     one published claim in claims/<paper_id>.yaml
  finding.schema.json   one finding in claims/findings.yaml (same fields, plus origin and evidence)
  experiment.schema.json one experiment in claims/experiments/<paper_id>.yaml ([experiment] table; oktopy.experiments)
  marker.schema.json     one marker record in claims/markers/<paper_id>.yaml ([markers] table; oktopy.markers)

The schemas' $id points at the project's public repository ([release] public_repository). Claim validation in the
project's merge step uses VOCAB and REQUIRED from here, so the two cannot drift apart.
Standard library only.
"""
import json
import re
import tomllib
from pathlib import Path

from oktopy import config as cfg

SPEC_FILE = cfg.REPO / "config" / "schema.toml"


def load(path=SPEC_FILE):
    with open(path, "rb") as fh:
        return tomllib.load(fh)


SPEC = load() if SPEC_FILE.is_file() else {}
SCHEMA_VERSION = SPEC.get("version", "1.0.0")
REQUIRED = list(SPEC.get("required", []))
LIST_FIELDS = set(SPEC.get("list_fields", []))
VOCAB = {k: list(v) for k, v in SPEC.get("vocab", {}).items()}
TEXT = dict(SPEC.get("text", {}))
FINDING_TEXT = {"id": "F-<short-name>", "paper": "always this-study",
                "test_template": "'finding': estimates come from the finding's own analysis (evidence), not from a "
                                 "re-test template",
                "origin": "record origin", "themes": "themes, ';'-separated", "contrast": "contrast code",
                "null_claim": "true if the finding asserts the absence of an effect",
                "evidence": "where the per-dataset estimates are", "analysis": "how the finding was produced",
                **SPEC.get("finding_text", {})}
BASE = cfg.PUBLIC_REPOSITORY.rstrip("/") + "/blob/main/claims/schema/" if cfg.PUBLIC_REPOSITORY else ""


def list_pattern(values):
    alt = "|".join(re.escape(v) for v in values)
    return rf"^({alt})(\s*[;,]\s*({alt}))*$"


def field(name):
    p = {"description": TEXT[name]}
    if name == "genes":
        p.update(type="array", items={"type": "string", "minLength": 1})
    elif name in LIST_FIELDS:
        p.update(type="string", pattern=list_pattern(VOCAB[name]))
    elif name in VOCAB:
        p.update(type="string", enum=VOCAB[name])
    else:
        p.update(type="string")
    if name in REQUIRED and p.get("type") == "string" and "enum" not in p and "pattern" not in p:
        p["minLength"] = 1
    return p


def claim_schema():
    props = {k: field(k) for k in TEXT}
    props["id"]["pattern"] = r"^[a-z][a-z0-9]*-C[0-9]{2}$"
    return {
        "$schema": "http://json-schema.org/draft-07/schema#",
        "$id": BASE + "claim.schema.json",
        "title": "Published claim",
        "description": f"One conclusion of a published study, as extracted for re-testing (schema {SCHEMA_VERSION}). "
                       "Field meanings: claims/SCHEMA.md.",
        "version": SCHEMA_VERSION,
        "type": "object",
        "required": REQUIRED,
        "properties": props,
        "additionalProperties": False,
    }


def finding_schema():
    s = claim_schema()
    props = s["properties"]
    t = FINDING_TEXT
    props["id"] = {"description": t["id"], "type": "string", "pattern": r"^F-[A-Za-z0-9][A-Za-z0-9-]*$"}
    props["paper"] = {"description": t["paper"], "type": "string", "enum": ["this-study"]}
    props["test_template"] = {"description": t["test_template"], "type": "string",
                              "enum": VOCAB.get("test_template", []) + ["finding"]}
    props.update({
        "origin": {"description": t["origin"], "type": "string", "enum": ["finding"]},
        "themes": {"description": t["themes"], "type": "string"},
        "contrast": {"description": t["contrast"], "type": "string"},
        "null_claim": {"description": t["null_claim"], "type": "boolean"},
        "evidence": {"description": t["evidence"], "type": "object", "required": ["table"],
                     "properties": {"table": {"type": "string", "minLength": 1}}},
        "analysis": {"description": t["analysis"], "type": "object"},
    })
    s.update({"$id": BASE + "finding.schema.json", "title": "Finding of this study",
              "description": f"A result of this study's own analyses, in the claim format (schema {SCHEMA_VERSION}).",
              "required": REQUIRED + ["origin", "evidence"]})
    return s


EXP = SPEC.get("experiment", {})
EXP_REQUIRED = list(EXP.get("required", ["id", "paper", "claims", "statement", "quote", "figure", "assay", "readout",
                                         "targets", "region", "cell_type", "comparison", "direction",
                                         "unit_of_analysis", "tissue_source", "result"]))
EXP_VOCAB = {k: list(v) for k, v in EXP.get("vocab", {}).items()}
EXP_TEXT = dict(EXP.get("text", {}))


def experiment_schema():
    """One experiment record in claims/experiments/<paper_id>.yaml (oktopy.experiments); regions, cell types and
    directions use the claims' vocabularies, assay, readout, unit of analysis, tissue source and result the
    [experiment.vocab] table."""
    text = {k: EXP_TEXT.get(k, "") for k in ("id", "paper", "claims", "statement", "quote", "figure", "figure_url",
                                             "assay", "readout", "targets", "counterstain", "marker_check", "region",
                                             "cell_type", "cell_state", "comparison", "direction", "n_case", "n_ref",
                                             "n_units", "unit_of_analysis", "tissue_source", "result",
                                             "reported_stat", "former_claim_id", "notes")}
    props = {}
    for k, desc in text.items():
        p = {"description": desc}
        if k in ("claims", "targets", "counterstain"):
            p.update(type="array", items={"type": "string", "minLength": 1})
            if k in EXP_REQUIRED:
                p["minItems"] = 1
        elif k in ("n_case", "n_ref", "n_units"):
            p.update(type=["integer", "string"])
        elif k in EXP_VOCAB:
            p.update(type="string", enum=EXP_VOCAB[k])
        elif k in ("region", "cell_type") and k in VOCAB:
            p.update(type="string", pattern=list_pattern(VOCAB[k]))
        elif k == "direction" and "direction" in VOCAB:
            p.update(type="string", enum=VOCAB["direction"])
        else:
            p.update(type="string")
            if k in EXP_REQUIRED:
                p["minLength"] = 1
        props[k] = p
    props["id"]["pattern"] = r"^[a-z][a-z0-9]*-E[0-9]{2}$"
    props["claims"]["items"]["pattern"] = r"^[a-z][a-z0-9]*-C[0-9]{2}$"
    props["former_claim_id"]["pattern"] = r"^[a-z][a-z0-9]*-C[0-9]{2}$"
    return {
        "$schema": "http://json-schema.org/draft-07/schema#",
        "$id": BASE + "experiment.schema.json",
        "title": "Experiment",
        "description": f"An orthogonal experiment the authors ran to check one or more of their claims (schema "
                       f"{EXP.get('version', SCHEMA_VERSION)}). Shown with the claims, never rated. Field meanings: "
                       "claims/SCHEMA.md.",
        "version": EXP.get("version", SCHEMA_VERSION),
        "type": "object",
        "required": EXP_REQUIRED,
        "properties": props,
        "additionalProperties": False,
    }


MARKER_FIELDS = ("id", "paper", "datasets", "level", "label", "data_label", "class", "parent", "descriptor", "genes",
                 "quote", "location", "species", "notes")


def marker_schema():
    """One marker record in claims/markers/<paper_id>.yaml (oktopy.markers): the genes a paper's text says it used to
    identify a cell class or subclass. Levels and species come from the [markers] table; classes, dataset ids and
    descriptors are checked against the project's files by oktopy.markers.check."""
    from oktopy import markers
    m = markers.settings(SPEC)
    props = {}
    for k in MARKER_FIELDS:
        p = {"description": m["text"].get(k, "")}
        if k in ("datasets", "genes"):
            p.update(type="array", items={"type": "string", "minLength": 1})
            if k in m["required"]:
                p["minItems"] = 1
        elif k == "level":
            p.update(type="string", enum=m["levels"])
        elif k == "species":
            p.update(type="string", enum=m["species"])
        else:
            p.update(type="string")
            if k in m["required"]:
                p["minLength"] = 1
        props[k] = p
    props["id"]["pattern"] = r"^[a-z][a-z0-9]*-M[0-9]{2}$"
    return {
        "$schema": "http://json-schema.org/draft-07/schema#",
        "$id": BASE + "marker.schema.json",
        "title": "Marker record",
        "description": f"The marker genes a paper's text says it used to identify one cell class or subclass (schema "
                       f"{m['version']}). Shown in the atlas, never rated. Field meanings: claims/SCHEMA.md.",
        "version": m["version"],
        "type": "object",
        "required": m["required"],
        "properties": props,
        "additionalProperties": False,
    }


def write(out_dir=None):
    """Write claim.schema.json, finding.schema.json, experiment.schema.json and marker.schema.json (default:
    claims/schema/ of the project)."""
    out_dir = Path(out_dir or cfg.REPO / "claims" / "schema")
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for name, s in (("claim", claim_schema()), ("finding", finding_schema()), ("experiment", experiment_schema()),
                    ("marker", marker_schema())):
        out = out_dir / f"{name}.schema.json"
        out.write_text(json.dumps(s, indent=2, ensure_ascii=False) + "\n")
        paths.append(out)
    return paths


def main():
    for p in write():
        print(p)


if __name__ == "__main__":
    main()
