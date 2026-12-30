# Config reference

A project is a folder with `config/project.toml`. oktopy finds it from `--project DIR`, else `$OKTOPY_PROJECT`,
else the nearest folder at or above the working directory that holds `config/project.toml`
(`oktopy config --show` prints what it found). Every file below is made by `oktopy new` with comments; this page
says what each setting does and which command reads it.

| file | what | read by |
|---|---|---|
| `config/project.toml` | paths, pipeline, release rules, facts about the field | every command |
| `config/schema.toml` | the claim schema: required fields, vocabularies, field descriptions | `schema`, `merge`, project tests |
| `config/contrasts.toml` | which donors are case and reference in each contrast; the stage | `pseudobulk`, `de-cache`, `tests` |
| `config/harmonise.toml` | the harmonised data schema, cell classes, marker genes, labelling rules | `harmonise`, `pseudobulk`, `tests` |
| `config/contexts.toml` | how claim text maps to contrasts, cell classes and regions | `contexts`, `store` |
| `config/server_instructions.md` | what the MCP server tells AI clients | `serve`, `http` |
| `config/methods.toml` (optional) | methods of the registry this project switches off | `registry`, `multiverse` |

## `config/project.toml`

### `[project]`
| key | meaning |
|---|---|
| `name`, `title`, `description`, `keywords` | how releases, the atlas, the server and linked-data exports name the store |
| `server_name` | the MCP server's name |
| `licence` | licence statement of releases |
| `env_prefix` | prefix of the environment variables that override paths (`<PREFIX>_DATA_ROOT`, `<PREFIX>_STORE_DB`, ...) |
| `oktopy` | the oktopy version the project was made and checked with; commands warn when another version runs |

### `[paths]` and `[envs]`
| key | meaning |
|---|---|
| `data_root` | large files, out of git (default `data`); relative paths are relative to the project folder |
| `work` | where `raw/`, `harmonised/`, `results/` and `scratch/` go (default `{data_root}`) |
| `python` | another Python for steps run by a separate interpreter (the release's re-rating) |
| `r_env` | an R environment folder whose `bin/Rscript` has edgeR and data.table (empty: `Rscript` on the PATH) |

Values may use `{repo}` (the project folder) and `{data_root}`, `~` and environment variables. Each can be overridden
by `<PREFIX>_<NAME>` (for example `MY_FIELD_DATA_ROOT=/fast/disk/my-field`). On a cluster, put `data_root` on a shared
file system all nodes can read; keep the project folder (config, claims, code) in git.

### `[pipeline]`
| key | meaning |
|---|---|
| `loaders` | the package holding one loader module per dataset (default `<package>.build`) |
| `datasets` | the datasets `oktopy run` and the Snakefile build and test |
| `default_mem_gb`, `mem_gb` | memory of per-dataset cluster jobs (Snakefile), default and per dataset |
| `bulk` | datasets of whole-sample RNA (opt-in, 0.13.0; default none): one row per sample, not cells. See below |

#### Bulk datasets (`[pipeline] bulk`)
```toml
[pipeline]
bulk = ["goya_553"]
```
A bulk loader returns one row per sample with raw integer counts, and maps its one author label to a class
(`AUTHOR_TO_CLASS = {"bulk tissue": "All"}`; harmonise stops without it). For these datasets:
- harmonise skips the marker label check (a sample's marker scores mix every cell type) and keeps every sample as a
  unit (no floor of 10 cells; replicate libraries of one donor and region are summed);
- the pseudobulk export writes only the whole-sample block, `ALL`;
- re-tests: claims that need cells are not testable, with the reason (cell-type composition, comparisons within the
  biopsy, subpopulation labels, which cell type changes most, communication without genes); every other claim is
  tested on the whole sample. Survival claims reach the Cox score test as in single-cell data;
- a gene-based claim about named cell types tested on the whole sample is a proxy: its row carries
  `bulk_proxy = "cell type"` and the note "bulk sample stands in for ...", and the rating counts it as indirect
  evidence ("bulk sample for a cell type"), like a test in another region.
Microarray data are not counts and stay out (harmonise stops on non-integer values).

### `[claims]`
| key | meaning |
|---|---|
| `paper_to_dataset` | papers whose claims were made on another paper's cohort: paper id -> dataset id |
| `sample_type` | how the store describes samples ("post-mortem tissue", "biopsy", "organoid") |
| `heritability_label` | subject of genetic-enrichment claims |
| `stage_available_column`, `staging_field` | the store's dataset columns for "any donor staged" and the staging description (cohort file) |

### `[tests]`
| key | meaning |
|---|---|
| `gene_aliases` | gene symbols renamed since publication: `old = "new"` (MARCH*/SEPT* renames are built in) |
| `concordance` | contrast codes comparing two contrasts' fold changes: `code = {contrasts = ["a", "b"], template = "name"}` |
| `genetic_test` | `"module:function"` of the project's package testing `genetic_enrichment` claims (empty: not testable) |
| `signatures_per_class` | apply a curated signature per cell class when its rows name classes (recommended: true) |
| `min_score_genes` | smallest gene set tested with the donor score (default 2) |
| `unit_columns` | cell metadata the composition test reads (default: the harmonised schema's donor columns) |
| `sex` | `{column = "sex", contrast = "<code>"}`: claims with the contrast `sex` are tested within each sex (`claims/sex_claims.tsv`) |
| `match_species` | `true`: a claim is tested only in datasets of its species (`claims/claim_species.tsv` claim_id/species, else the paper's `species` in `inventory/papers.tsv`; datasets: `species` in `inventory/datasets.tsv`); other pairs are not testable. Default false |
| `cross_species` | with `match_species`: `{contrasts = {CLAIM_CONTRAST = OTHER_SPECIES_CONTRAST or [one per model]}}`; a list tests each model the dataset holds, kept apart; `oktopy tests species DATASET` tests each claim in the other species' datasets on the counterpart contrast (`within` keeps `within`). Never in the claim's own rating (docs/groups.md); with `[rating] scheme = "score"` they get a rating of their own per target model (`claim_rating_scope.tsv`, facet `species`; claims/RATING.md section 7). Optional `orthology` (a table of orthologues, e.g. MGI HOM_MouseHumanSequence.rpt): genes are translated by one-to-one orthologue instead of matched by spelling; `states` (TSV state, species, counterpart, counterpart_species, relation, reference, note): each state claim is tested on its curated counterpart, unlisted states not at all (oktopy.orthology) |
| `states` | `true`: claims about subpopulations are tested on state labels (`config/states.toml`, `claims/state_claims.tsv`; [states.md](states.md)). Default false |
| `designs` | `true`: claims listed in `claims/design_tests.tsv` are tested by a curated design (spatial niches and neighbourhoods, pathology measures, pseudotime, paths between states, gene correlation, ranking, co-expression, presence in one group, classifier; `oktopy.designs`, `claims/CURATED_TESTS.md`). Default false |

### `[survival]`

Only read when `[tests] survival = true`. Survival claims then route to the Cox score test
(`oktopy.survival`) instead of a group comparison or a correlation along the stage.

```toml
[tests]
survival = true

[survival]
contrast = "survival"        # the contrast code claims carry (config/contexts.toml maps comparison text to it)
time = "os_time"             # unit-table column: follow-up time, > 0
event = "os_event"           # unit-table column: 1 = event, 0 = censored
event_values = ["deceased"]  # optional: strings in `event` that count as an event, for a text column
label = "overall survival"   # what the test is called in the result
```

Both columns must reach the unit table, so a dataset's loader has to carry them through harmonisation. A
dataset without them is not a failure: the claim is simply not testable there, and says so.

Why this is a test of its own rather than a correlation: survival is time-to-event with censoring. A donor
still alive at last follow-up has a time that is a lower bound, not a measurement. Correlating a score with
follow-up time treats those bounds as observations, which produces a confident wrong answer instead of no
answer. For a two-group covariate the score test is exactly the log-rank test.

### `[rating]`
| key | meaning |
|---|---|
| `effect_templates`, `pattern_templates` | test templates of each rating family (`claims/RATING.md` section 2) |
| `enriched_sort` | datasets of sorted nuclei or cells, whose composition is not tissue composition |
| `shared_banks`, `shared_bank_caveat` | datasets that may share donors (a caveat on the rating, not merged) |
| `not_assessed` | what the rating does not assess, stated on every rating |
| `scheme` | `"score"`: verdicts from the support score and its leave-one-dataset-out range (rules 3.0.0, `claims/RATING.md` section 7; adds "Likely supported" and "Likely not"). Default `"interval"` (section 3) |
| `region_scope` | `"claimed"`: a claim that names a region is rated on its tests in that region only; its tests in other regions (`oktopy tests regions DATASET`: each other region of a multi-region dataset singly; cross tests of datasets without the region) are rated apart per other region (`claim_rating_scope.tsv`, facet `region`) and the claim rating gains `extends_to` / `not_extends_to` (claims/RATING.md section 7). Default `"pooled"`: other regions count in the claim's rating as indirect evidence |
| `region_targets` | with `region_scope`: `{label = [dataset regions]}` rated together as one other region (e.g. `PFC = ["PFC", "DLPFC"]`); unlisted regions are rated each on its own |
| `robustness` | `true` lets the method multiverse lower certainty: the robustness domain and the age-confounding flag (`claims/RATING.md` 2.1.0, section 4). Needs `results/multiverse/agreement.tsv`; default `false` (rules 2.0.0) |

### `[atlas]` (all optional)
`title`, `headline`, `lead`, `crumb` (page wording; default the project's title and description), `disease`,
`case_label` (names for the case group), `scope` (what the records are about, for "Ask the atlas"), `examples`,
`ask_placeholder`, `stop_words`, `region_groups` / `region_group_of` (columns of the data landscape), `key_findings`
(`[{label, title, text, href}]` cards), `graph_start` (node ids), `template` (a page of the project's own), `extras`
(`"module:function"` adding tables), `out` (default `reports/atlas.html`), `celltypes_dir` (a folder holding
`celltypes/` and `umaps/` read for the dataset pages instead of `results/`, e.g. a trial `oktopy celltypes --out`).
`repo_url`, `data_url` (links on the home page; `repo_url` defaults to `[release] public_repository`). The
glossary page (`#glossary`, `oktopy.glossary`) can be reworded or extended per project with `claims/glossary.tsv`
(columns `term`, `label`, `group`, `short`, `definition`, `computed`, `example`; empty cells keep the engine's text).

### `[celltypes]` (all optional; `oktopy celltypes`, see [celltypes.md](celltypes.md))
`n_sub` (cells subsampled by class, 50000), `n_deg` (cells per class for the DEG test, 1500), `n_show` (points in the
embedding, 6000), `min_cells` (classes shown, 20), `top_genes` (DEGs per class; default 8, 6 with more than 8 classes, 5
with more than 16), `notes` (TSV with `dataset`, `label_source`, `notes`; default `inventory/celltypes_notes.tsv`).

### `[server]`
`instructions` (a file next to `project.toml`) and `examples` (ids quoted in the tool descriptions: a claim, gene,
cell type, region, dataset, paper of this store).

### `[release]`
| key | meaning |
|---|---|
| `public_repository` | where releases and the public atlas are published |
| `private_datasets`, `private_papers` | kept out of every public export (unpublished data) |
| `separable_findings` | findings that keep their public datasets when private ones are removed |
| `rederived_findings` | findings recomputed without private data: `id = {table, script}` |
| `private_modules` | names (of programmes, states) that must not appear in public exports |

## `config/schema.toml`
`required` and `list_fields` (fields that may hold a list), `[vocab]` (allowed values; set `region` and
`cell_type` for the field and keep the others), `[text]` and `[finding_text]` (field descriptions, written into the
JSON Schemas). After a change: `oktopy schema`, and give every region code a row in `claims/REGIONS.md`.

## `config/contrasts.toml`
`[contrasts.<code>]` with `case` and `ref` tables of conditions on the unit metadata; a unit belongs to a side when
all conditions hold: `column = "value"`, `column = ["a", "b"]`, `column = {contains = "x"}`, a stage range
`stage = {min = 2, max = 4}`, or a numeric range on any other column, `age = {min = 0.5}` (a unit without a number
there matches nothing). `[stage]`: `name`, `columns` (the first with values is the stage), `group_column` and
`zero_group` (that group counts as stage 0), `contrast` (the code claims use for a continuous association) and
`label`. Top-level lists are named groups.

## `config/harmonise.toml`
`obs` (cell metadata every harmonised dataset carries), `donor_extras` (more donor-level columns for the unit
table), `regions`, `diseases`, `cell_classes` (with `Unknown`), `sorted_classes` (classes tested on sorted nuclei in
datasets mixing sorted and unsorted nuclei), `[markers]` (canonical genes per class, at least 2 detected), and
`[labelling]`: a two-step call (lineage, then neuron subtype: `neuron_subtypes`, `pan_neuronal`, `subtype_min_z`,
`precedence`; leave empty for a one-step call), `min_raw`, `[labelling.region_only]` (classes plausible only in some
regions), `[labelling.require_detect]` (classes a cluster takes only when a gene is detected in enough nuclei).

## `config/contexts.toml`
`null_pattern` (regex recognising no-difference statements), `rules` (ordered `[regex, contrast]` pairs on the
lower-cased comparison text), `[cell_class_expand]` (claim cell type -> tested classes), `[region_map]` (claim region
-> dataset regions), `[contrast_labels]` (code -> `[kind, case group, reference group]`; kinds: case_control, stage,
continuous, covariate, within, not_available, unassigned).

## Files that set tests of single claims
`claims/contrast_overrides.tsv` (claim_id, contrast, note), `claims/state_labels.tsv` (a state's share from the
authors' labels), `claims/sex_claims.tsv` (claims about one sex) and `claims/design_tests.tsv` (curated designs, with
`[tests] designs`): `claims/CURATED_TESTS.md` in every project. Since 0.9.0 also `claims/communication_within.tsv`
(communication inside one group, with `[tests] communication`), dataset `*` in `claims/state_labels.tsv`, and
`claims/untested_reasons.tsv` (claim_id, category or code, reason, fix: why a claim is untested, where the rules of
`oktopy.untested` cannot judge).
Curated gene signatures: `claims/signatures/<paper>.tsv` (`claims/SIGNATURES.md`).

## Environment variables
| variable | meaning |
|---|---|
| `OKTOPY_PROJECT` | the project folder (`oktopy --project DIR` sets it) |
| `OKTOPY_CONFIG` | a config file other than `<project>/config/project.toml` |
| `<PREFIX>_DATA_ROOT`, `<PREFIX>_WORK`, `<PREFIX>_PYTHON`, `<PREFIX>_R_ENV` | override `[paths]` and `[envs]` |
| `<PREFIX>_STORE_DB` | the store the server opens |
| `<PREFIX>_CELLTYPES_DIR` (or `OKTOPY_CELLTYPES_DIR`) | the folder the atlas reads `celltypes/` and `umaps/` from (overrides `[atlas] celltypes_dir`) |
| `<PREFIX>_MCP_READONLY=1`, `<PREFIX>_MCP_ALLOW_WRITE=1` | stdio server without `add_question`; HTTP server with it |
| `<PREFIX>_HTTP_HOST`, `PORT`, `<PREFIX>_PUBLIC_URL`, `<PREFIX>_MCP_TOKEN`, `<PREFIX>_ALLOWED_ORIGINS`, `<PREFIX>_RATE_PER_MIN`, `<PREFIX>_SQL_SECONDS` | the HTTP server (`oktopy.mcp_http`) |

## `[groups]`
Each claim's result per group of datasets and a test of whether the groups differ (`oktopy.groups`, docs/groups.md);
off when absent. Context only: the rating does not read it.

| Key | Meaning |
|---|---|
| `by` | `{name = column}`: a grouping per dataset attribute, from the column of `inventory/datasets.tsv`; `"region"` groups by the regions each test used |
| `labels.<name>` | `{regex = label}`: map the column's values to group labels, first match wins (case-insensitive) |
