"""Validate per-paper claim files and merge them into claims/claims.yaml and claims/claims.tsv; validate the
experiment records (claims/experiments/<paper_id>.yaml) and merge them into claims/experiments.yaml; validate the marker
records (claims/markers/<paper_id>.yaml) and merge them into claims/markers.yaml.

Usage: oktopy merge
Checks every claim against the project's claim schema (config/schema.toml): required fields, controlled
vocabularies, id format, unique ids; and every experiment against the rules of oktopy.experiments (schema, links to
claims of the same paper, no experiment stored also as a claim, agreement with the linked claim, gene symbols); and every
marker record against the rules of oktopy.markers (schema, ids, class vocabulary, dataset ids, gene symbols,
descriptors). Problems are listed in claims/validation.tsv (claim, experiment or marker id, field, problem); values are
not changed here.
"""
from pathlib import Path
import re
import pandas as pd
import yaml

from oktopy import config as cfg
from oktopy import experiments
from oktopy import markers
from oktopy import schema  # config/schema.toml: the same vocabularies as the JSON Schema

CL = cfg.REPO / "claims"
REQUIRED = schema.REQUIRED
# fields checked here against their vocabulary (regions and cell types are checked by the JSON Schema and the contexts)
VOCAB = {k: set(schema.VOCAB[k]) for k in ("centrality", "claim_type", "direction", "testable_with", "test_template",
                                           "modality")}
LISTY = {"genes", "region", "cell_type", "modality"}


def as_list(v):
    if v is None:
        return []
    return v if isinstance(v, list) else [x.strip() for x in str(v).replace(";", ",").split(",") if x.strip()]


def main():
    claims, problems = [], []
    for f in sorted(CL.glob("*.yaml")):
        if f.stem in ("claims", "findings", "background", "questions", "synthesis", "experiments",
                      "markers"):  # not per-paper claim files
            continue
        pid = f.stem
        data = yaml.safe_load(f.read_text()) or []
        if not isinstance(data, list):
            problems.append((pid, "file", "not a YAML list")); continue
        for c in data:
            cid = c.get("id", f"{pid}-?")
            for k in REQUIRED:
                if c.get(k) in (None, "", []):
                    problems.append((cid, k, "missing"))
            if not re.fullmatch(rf"{re.escape(pid)}-C\d\d", str(cid)):
                problems.append((cid, "id", f"expected {pid}-Cnn"))
            if c.get("paper") != pid:
                problems.append((cid, "paper", f"{c.get('paper')} != file {pid}"))
            for k, allowed in VOCAB.items():
                for v in (as_list(c.get(k)) if k in LISTY else [c.get(k)]):
                    if v not in (None, "") and str(v) not in allowed:
                        problems.append((cid, k, f"'{v}' not in vocabulary"))
            claims.append(c)
    ids = [c.get("id") for c in claims]
    for d in {i for i in ids if ids.count(i) > 1}:
        problems.append((d, "id", "duplicate"))

    exp = experiments.load(CL / "experiments")
    problems += experiments.check_project(cfg.REPO, claims=claims)
    records = [r for _, recs in exp if isinstance(recs, list) for r in recs]
    if records or (CL / "experiments.yaml").exists():
        (CL / "experiments.yaml").write_text(yaml.safe_dump(records, sort_keys=False, allow_unicode=True, width=120))

    mk = [r for _, recs in markers.load(CL / "markers") if isinstance(recs, list) for r in recs]
    problems += markers.check_project(cfg.REPO)
    if mk or (CL / "markers.yaml").exists():
        (CL / "markers.yaml").write_text(yaml.safe_dump(mk, sort_keys=False, allow_unicode=True, width=120))

    (CL / "claims.yaml").write_text(yaml.safe_dump(claims, sort_keys=False, allow_unicode=True, width=120))
    flat = pd.DataFrame([{k: "; ".join(map(str, v)) if isinstance(v, list) else v for k, v in c.items()} for c in claims])
    flat.to_csv(CL / "claims.tsv", sep="\t", index=False)
    pd.DataFrame(problems, columns=["claim", "field", "problem"]).to_csv(CL / "validation.tsv", sep="\t", index=False)
    print(f"{len(claims)} claims from {flat.paper.nunique() if len(flat) else 0} papers, {len(records)} experiments, "
          f"{len(mk)} marker records; {len(problems)} problems")
    if len(flat):
        print(flat.groupby("paper").size().to_string())
        for col in ["centrality", "claim_type", "test_template", "testable_with", "unit_of_analysis"]:
            print("\n" + flat[col].value_counts().to_string())


if __name__ == "__main__":
    main()
