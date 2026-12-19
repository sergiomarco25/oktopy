"""oktopy: re-test published claims of a field at donor level in every harmonised dataset, rate them and serve them.

Usage: oktopy [--project DIR] COMMAND [ARGS...]      (oktopy COMMAND --help for a command's options)

Start a project
  new         DIR --name NAME --title TITLE: a new project for your field (its checks run at once)
  example     DIR: a worked example project with two small synthetic datasets and two papers' claims
  run         every step below in order for the project's datasets ([pipeline] datasets); --from / --to STEP
Claims
  schema      write claims/schema/*.json from config/schema.toml
  merge       validate the per-paper claim, experiment and marker files and merge them (claims/claims.yaml,
              claims.tsv, experiments.yaml, markers.yaml, validation.tsv)
  markers     check | fetch [PAPER...] | quotes [--texts DIR] [PAPER...]: the marker records' rules, PMC full texts
              (raw/fulltext/), every marker quote found verbatim in its paper's full text
  contexts    map every claim to its dataset, regions, cell classes and contrast (claims/contexts.tsv)
  supplements [--list] [--only REGEX] [PAPER...]: list (--list) or download the papers' supplementary files
              (raw/supplements/); --only: file names matching REGEX in full (re.fullmatch)
  signatures  claim gene signatures for the re-tests: curated claims/signatures/*.tsv plus the genes each claim names
Data, per dataset
  harmonise   DATASET: run the dataset's loader, check the schema, label cell classes, write harmonised files
  relabel     DATASET...: re-run labelling checks, donor table and pseudobulk after a change to the rules
  pseudobulk  DATASET: export counts per region x cell class and the unit table for edgeR
  de-cache    DATASET...: edgeR fits per region x class x contrast and for the stage (R: [envs] r_env)
  de-log      DATASET...: rebuild de_log.tsv from written fit files
  celltypes   [DATASET...|all] [--force] [--out DIR]: cell-type report per dataset (DEGs, annotation vs
              marker call, embedding; results/celltypes, results/umaps)
Re-tests, rating, store
  tests       internal|cross DATASET [gwas|nogwas]: re-test claims in one dataset (results/tests/)
  genesets    suggest|check: named gene sets for claims that name a process ([tests] genesets)
  meta        combine every claim's tests across datasets (results/meta/claim_meta.tsv)
  store       build the claim store (results/store/claim_store.sqlite, claims/store/)
  rating      rate every claim of the store (claims/store/claim_rating.tsv); --db / --out
  synthesis   check the synthesis statements and landing narrative against the store ([synthesis]); --draft
  survey      across-dataset composition, consensus DEGs and recurring gene modules without claims (results/survey/,
              atlas tab "Across datasets"); --out DIR --jobs N
  atlas       the browsable atlas page of the store (reports/atlas.html); --public --db STORE for a release
  manuscripts each paper's text with its claims highlighted and rated (reports/papers/); --fetch: licences and
              openly licensed full texts (Europe PMC); --public --db STORE --out DIR for a release
Built on the claims
  timeline    studies in publication order: what each added (new / repeat / contradicting, contribution score),
              saturation and blind spots (results/timeline/); --out DIR, --dates TSV, --equivalence TSV
  translation do the human findings that hold reproduce in each animal model (results/translation/); context only
  repurpose   drug candidates from the findings that hold (results/repurpose/); [repurpose] efo; owner-only in atlases
Robustness
  registry    validate the method registry (oktopy/methods.toml); --md OUT writes it as a page
  calibrate   de|sets|scores|composition|state|summary DATASET...: null checks of the current tests (results/robustness/)
  power       detectability per claim x dataset and reasons for Inconclusive, from the store (results/robustness/)
  multiverse  sets|fit|null|tests|summary: claims re-tested with the registry's sensitivity methods (results/multiverse/)
  perturb     DATASET...|summary: leave one donor out and donor downsampling of the claim tests (results/perturbation/)
Release and serving
  release     build a public release (VERSION ...);  diff OLD NEW: per-claim changes;  linked-data RELEASE_DIR
  audit       PAGE: check a public atlas page for private names
  serve       MCP server over stdio;  http: MCP + REST server over HTTP
  config      print paths (--show, --env, NAME)

The project folder is --project DIR, else $OKTOPY_PROJECT, else the nearest folder at or above the working directory
holding config/project.toml. Steps from `contexts` on need pandas; harmonise, relabel and pseudobulk also anndata and
scanpy (pip install "oktopy[analysis]"); de-cache needs R with edgeR and data.table.
"""
import importlib
import os
import sys

from oktopy import __version__

COMMANDS = {"schema": "schema", "merge": "claims", "contexts": "contexts", "signatures": "signatures",
            "supplements": "supplements", "markers": "markers", "harmonise": "harmonise", "relabel": "harmonise:relabel_main",
            "pseudobulk": "pseudobulk", "de-cache": "de_cache", "de-log": "de_cache:rebuild_main", "tests": "retest", "genesets": "genesets",
            "meta": "claim_meta", "store": "build_store", "rating": "rating", "synthesis": "synthesis", "registry": "registry",
            "calibrate": "calibration", "power": "power", "multiverse": "multiverse", "perturb": "perturbation", "states": "states", "atlas": "atlas",
            "manuscripts": "manuscripts", "celltypes": "celltypes", "datasets-report": "datasets_report",
            "survey": "survey", "timeline": "timeline", "translation": "translation", "repurpose": "repurpose",
            "release": "release", "serve": "mcp_server", "http": "mcp_http", "config": "config",
            "diff": "release_diff", "linked-data": "linked_data", "audit": "audit",
            "new": "newproject", "example": "example", "run": "runner"}
# commands that make or drive a project rather than read one: no version check against the project's pin
NO_PIN_CHECK = {"new", "example", "config"}


def _pin_warning():
    """Warn when the project pins another oktopy version ([project] oktopy in config/project.toml)."""
    from oktopy import config as cfg
    pin = str(cfg.PROJECT.get("oktopy", "")).strip()
    if pin and pin != __version__:
        print(f"oktopy: this project was made for oktopy {pin}, installed is {__version__} "
              f"(pin it: pip install oktopy=={pin}, or update [project] oktopy after checking the changes)",
              file=sys.stderr)
    for need in newer_features(cfg.CONFIG, pin):
        print(f"oktopy: config/project.toml uses {need}, which the pinned oktopy {pin} does not have",
              file=sys.stderr)


# switches and the version that introduced them: a project pinning an older version runs them only on a newer engine
FEATURES = [(("tests", "match_species"), None, "0.3.3"), (("tests", "states"), None, "0.4.0"),
            (("synthesis",), None, "0.5.0"), (("tests", "cross_species"), None, "0.6.0"), (("groups",), None, "0.6.0"),
            (("rating", "scheme"), "score", "0.7.0"), (("tests", "designs"), None, "0.7.0"),
            (("rating", "region_scope"), "claimed", "0.7.0"), (("tests", "genesets"), None, "0.8.0"),
            (("tests", "communication"), None, "0.8.0"), (("tests", "landscape"), None, "0.8.0"),
            (("tests", "share_along_stage"), None, "0.8.0"), (("rating", "indirect_organisms"), None, "0.8.0")]


def _vtuple(v):
    try:
        return tuple(int(x) for x in str(v).split(".")[:3])
    except ValueError:
        return None


def newer_features(config, pin):
    """'[table] key' descriptions of switches in `config` that are newer than the version `pin` (empty when the pin
    is missing or unreadable). A switch counts when its key is present and truthy (or equals the value listed)."""
    pv = _vtuple(pin)
    if pv is None:
        return []
    out = []
    for path, value, since in FEATURES:
        node = config
        for k in path:
            node = node.get(k) if isinstance(node, dict) else None
        on = node is not None and node is not False and (value is None or node == value)
        if on and pv < _vtuple(since):
            out.append(f"[{path[0]}]" + (f" {path[1]}" if len(path) > 1 else "") +
                       (f" = \"{value}\"" if value else "") + f" (oktopy {since})")
    return out


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ["--version"]:
        print(f"oktopy {__version__}")
        return 0
    if argv[:1] == ["--project"]:
        if len(argv) < 2:
            print("--project needs a folder", file=sys.stderr)
            return 2
        os.environ["OKTOPY_PROJECT"] = os.path.abspath(argv[1])
        argv = argv[2:]
    elif argv and argv[0].startswith("--project="):
        os.environ["OKTOPY_PROJECT"] = os.path.abspath(argv[0].split("=", 1)[1])
        argv = argv[1:]
    if not argv or argv[0] in ("-h", "--help") or argv[0] not in COMMANDS:
        print(__doc__)
        if argv and argv[0] not in ("-h", "--help"):
            print(f"unknown command {argv[0]!r}", file=sys.stderr)
        return 0 if argv and argv[0] in ("-h", "--help") else 2
    if argv[0] not in NO_PIN_CHECK:
        _pin_warning()
    name, _, fn = COMMANDS[argv[0]].partition(":")
    mod = importlib.import_module(f"oktopy.{name}")
    sys.argv = [f"oktopy {argv[0]}", *argv[1:]]
    out = getattr(mod, fn or "main")()
    return out if isinstance(out, int) else 0


if __name__ == "__main__":
    sys.exit(main())
