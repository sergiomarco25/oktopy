"""Checks of this project (run by CI): the config, the contrasts, the claim schema, every claim file, every
experiment record and every marker record.

Needs oktopy (with pyyaml, jsonschema, pandas) and pytest:  pytest tests
"""
import json
import os
import sys
from pathlib import Path

import jsonschema
import yaml

ROOT = Path(__file__).resolve().parents[1]
os.environ["OKTOPY_PROJECT"] = str(ROOT)  # the engine reads this project, wherever pytest runs from
sys.path.insert(0, str(ROOT / "src"))  # this field's package (loaders)
import oktopy  # noqa: E402
from oktopy import config as cfg  # noqa: E402
from oktopy import schema  # noqa: E402

NOT_PAPERS = {"claims", "findings", "background", "questions", "synthesis", "experiments", "markers"}


def test_oktopy_version_matches_the_pin():
    pin = str(cfg.PROJECT.get("oktopy", ""))
    assert not pin or pin == oktopy.__version__, f"made for oktopy {pin}, installed {oktopy.__version__}"


def test_config_describes_the_project():
    about = cfg.describe()
    assert cfg.CONFIG_FILE == ROOT / "config" / "project.toml"
    assert about["name"] and about["server_name"] and cfg.ENV_PREFIX
    assert isinstance(cfg.DATASETS, list) and cfg.PRIVATE_DATASETS <= set(cfg.DATASETS) | cfg.PRIVATE_DATASETS


def test_contrasts_load():
    import pandas as pd
    from oktopy import contrasts
    assert contrasts.CONTRASTS, "define at least one contrast in config/contrasts.toml"
    m = pd.DataFrame({"disease": ["case", "control", "other"]})
    g = contrasts.unit_groups(m)
    assert list(g.columns) == list(contrasts.CONTRASTS)


def harmonise_problems(root):
    """Inconsistencies of config/harmonise.toml with itself and with the stage of config/contrasts.toml."""
    import tomllib
    h = tomllib.loads((root / "config" / "harmonise.toml").read_text())
    st = tomllib.loads((root / "config" / "contrasts.toml").read_text()).get("stage", {})
    lab, classes, markers = h.get("labelling", {}), set(h.get("cell_classes", [])), set(h.get("markers", {}))
    regions, cols = set(h.get("regions", [])), set(h.get("obs", [])) | set(h.get("donor_extras", []))
    subtypes = set(lab.get("neuron_subtypes", []))
    out = [f"obs lacks {c}" for c in ("dataset", "donor", "region", "disease", "author_cell_type", "cell_class")
           if c not in h.get("obs", [])]
    out += [f"cell_classes lacks {c}" for c in sorted(markers | set(h.get("sorted_classes", [])) | {"Unknown"})
            if c not in classes]
    out += [f"neuron subtype {c} has no markers" for c in sorted(subtypes - markers)]
    if subtypes and lab.get("pan_neuronal") not in markers:
        out.append("pan_neuronal must be a class with markers when there are neuron subtypes")
    for key in ("region_only", "require_detect"):
        out += [f"{key}: {c} has no markers" for c in sorted(set(lab.get(key, {})) - markers)]
    out += [f"region_only: {r} not in regions" for v in lab.get("region_only", {}).values() for r in v if r not in regions]
    out += [f"precedence: {a} > {b} not both neuron subtypes" for a, b in lab.get("precedence", {}).items()
            if not {a, b} <= subtypes]
    out += [f"stage column {c} is not in obs or donor_extras" for c in st.get("columns", []) if c not in cols]
    return out


def test_harmonise_config_is_consistent():
    assert not harmonise_problems(ROOT), harmonise_problems(ROOT)


def test_regions_have_glossary_rows():
    """Every region code of the claim schema has a row in claims/REGIONS.md, so claims and datasets agree on it."""
    import re
    import tomllib
    f = ROOT / "claims" / "REGIONS.md"
    codes = set(tomllib.loads((ROOT / "config" / "schema.toml").read_text())["vocab"]["region"]) - {"multiple"}
    rows = set(re.findall(r"^\| `([^`]+)` \|", f.read_text(), re.M)) if f.exists() else set()
    assert codes <= rows, f"regions without a row in claims/REGIONS.md: {sorted(codes - rows)}"


def test_schema_files_are_current():
    for name, built in (("claim", schema.claim_schema()), ("finding", schema.finding_schema()),
                        ("experiment", schema.experiment_schema()), ("marker", schema.marker_schema())):
        f = ROOT / "claims" / "schema" / f"{name}.schema.json"
        assert json.loads(f.read_text()) == built, "run `oktopy schema`"
        jsonschema.Draft7Validator.check_schema(built)


def test_claim_files_validate():
    v = jsonschema.Draft7Validator(schema.claim_schema())
    problems, ids = [], []
    for f in sorted(p for p in (ROOT / "claims").glob("*.yaml") if p.stem not in NOT_PAPERS):
        recs = yaml.safe_load(f.read_text()) or []
        for r in recs:
            problems += [f"{f.name} {r.get('id')}: {e.message[:120]}" for e in v.iter_errors(r)]
            if r.get("paper") != f.stem or not str(r.get("id", "")).startswith(f.stem + "-C"):
                problems.append(f"{f.name} {r.get('id')}: id/paper do not match the file name")
            ids.append(r.get("id"))
    assert len(ids) == len(set(ids)), "duplicate claim ids"
    assert not problems, "\n".join(problems[:30])


def test_findings_validate():
    v = jsonschema.Draft7Validator(schema.finding_schema())
    recs = yaml.safe_load((ROOT / "claims" / "findings.yaml").read_text()) or []
    assert not [e.message for r in recs for e in v.iter_errors(r)]


def _claims():
    return [c for f in sorted(p for p in (ROOT / "claims").glob("*.yaml") if p.stem not in NOT_PAPERS)
            for c in (yaml.safe_load(f.read_text()) or [])]


def test_experiments_follow_the_rules():
    """claims/experiments/<paper>.yaml (oktopy.experiments): each record validates against the schema, has an id
    <paper>-E<nn> in order, links to sequencing claims of its paper, is not also stored as a claim, agrees with its
    claims in direction and comparison as its result says, and names its targets by gene symbol."""
    from oktopy import experiments
    problems = experiments.check_project(ROOT, claims=_claims())
    assert not problems, "\n".join(f"{i} {f}: {m}" for i, f, m in problems[:30])


def test_markers_follow_the_rules():
    """claims/markers/<paper>.yaml (oktopy.markers): each record validates against the schema, has an id
    <paper>-M<nn> in order, names a paper of the inventory, a class of config/harmonise.toml, datasets of the project
    and genes by symbol, and a descriptor of the descriptor vocabulary."""
    from oktopy import markers
    problems = markers.check_project(ROOT)
    assert not problems, "\n".join(f"{i} {f}: {m}" for i, f, m in problems[:30])
