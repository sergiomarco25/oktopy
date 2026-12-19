# Concepts

What oktopy does with a field's papers and datasets, and what each result means. The [tutorial](tutorial.md) shows
the same steps on the worked example; the [config reference](config.md) lists every setting.

## 1. Claims

A **claim** is one conclusion a paper draws from its own data, written so that another dataset can test it: a group
difference, an association, a subpopulation, a gene's change in a cell type, a pathway's change, a relation to
pathology or a clinical measure. Each paper's claims are a YAML list in `claims/<paper_id>.yaml`.

| field | meaning |
|---|---|
| `id`, `paper` | `<paper_id>-C<nn>`, numbered in order of appearance; the paper id is the file name |
| `statement` | the conclusion in one self-contained sentence (cell type, region, groups, direction) |
| `quote`, `location` | the authors' words supporting it (at most 15 words) and where (figure, section) |
| `centrality` | headline (abstract or title), main (Results heading or main figure) or secondary |
| `modality`, `region`, `cell_type`, `cell_state` | what the claim is about, from the project's vocabularies; several values `;`-separated (`Immune; Epithelial`) |
| `claim_type` | composition, de_gene, de_pathway, state_existence, pathology_association, ... |
| `direction` | up, down, enriched, depleted, exists, associated_pos, associated_neg, or NA |
| `comparison` | the groups or variable in the authors' words ("case vs control", "along disease stage") |
| `genes`, `gene_source` | the genes the claim names, and where its full gene list is |
| `reported_stat`, `unit_of_analysis`, `method` | what the authors reported and how they tested it (cells, donors, ...) |
| `testable_with`, `test_template` | the data a re-test needs and the template that runs it (section 3) |

The project's `config/schema.toml` holds the required fields and the vocabularies; `oktopy schema` writes the JSON
Schemas that `pytest tests` and `oktopy merge` check every file against. Only `region` and `cell_type` are the
field's own; the other vocabularies are shared by every oktopy project, so claims stay comparable across fields.
A claim that asserts *no* difference (direction NA, "do not differ", "unchanged") is a claim too: `null_pattern` in
`config/contexts.toml` recognises it and the rating judges it on equivalence.

**Findings** (`claims/findings.yaml`) are claims made by the project's own analyses, rated the same way;
**reference knowledge** (`claims/background.yaml`) records evidence of other kinds (genetics, imaging, animal work)
that can support a claim; **questions** (`claims/questions.yaml`) are what users asked of the store.

### Experiments

An **experiment** is an orthogonal wet-lab experiment that the authors ran to check one of their own sequencing
claims: in situ hybridisation (RNAscope, smFISH), immunostaining (IHC, IF), RT-qPCR, western blot, a cell or animal
model. Each paper's experiments are a YAML list in `claims/experiments/<paper_id>.yaml`, with ids
`<paper_id>-E<nn>`. A record names the claims it checks (`claims`), what was measured (`assay`, `readout`, `targets`
as gene symbols), the groups and direction (`comparison`, `direction`), the donors per group and the unit the test
treated as independent, whose tissue was used, the figure panel and a quote. Its `result` says how it bears on the
claim: `confirms` (significant, same direction), `direction_only` (same direction, no test or a failed one),
`not_significant`, `contradicts` or `no_contrast` (no group comparison, e.g. two markers detected in the same cells).
Field meanings are in `claims/SCHEMA.md`.

Experiments are shown, never rated. The rating asks whether other datasets reproduce a claim, and an experiment is
part of the claim's own paper: often on the same donors, often with few of them, often tested on cells rather than
donors. Counting it as independent support would count the same study twice. The store keeps experiments in their
own tables, the rating does not read them, and a test checks that every verdict, certainty and score is the same
with and without them. The atlas shows them on the claim pages, lets readers filter claims by "with experimental
validation", and lists them on the gene pages.

An experiment is never also a claim. A project lists in `[experiment] claim_modalities` the modalities that only
experiments have (e.g. `imaging`); a claim with one of them fails the checks, unless its `kept_as_claim` field says
why it stays a claim (a conclusion of the paper that no sequencing claim states) and a record documents its
experiment. A claim that was converted to an
experiment keeps its old id in `former_claim_id`: the atlas sends links to the old id to the experiment, and the
release diff reports the old id as moved, not removed. `oktopy merge` and the project tests check every record
(`oktopy.experiments.check`): the schema, the id order, links to sequencing claims of the same paper, no experiment
stored twice, gene symbols rather than protein names (`claims/vocab/target_aliases.tsv`), and that a record agrees
with each claim it links to as its result says. A `confirms` or `direction_only` record must have the claim's
direction and a comparison that resolves to the claim's contrast; a record that tests another grouping says so in
its notes ("comparison differs: ...").

### Marker records

A **marker record** holds the genes a paper's text says it used to identify one cell class or subclass: "clustered
into seven cell types: oligodendrocytes (gene A, gene B), ..." in the first Results section, or the annotation and
subclustering paragraphs of the Methods. Each paper's records are a YAML list in `claims/markers/<paper_id>.yaml`, with
ids `<paper_id>-M<nn>`. A record gives the level (`class` or `subclass`), the label as written, the harmonised class,
the genes as symbols in the paper's order, the datasets whose labels come from this annotation, a verbatim quote of at
most 40 words and its location. Figures and supplementary tables are not read: a record states only what the text
states. Field meanings are in `claims/SCHEMA.md`.

Marker records are shown, never rated. They describe how a paper defined its cell populations, not a conclusion that
another dataset could reproduce, so there is nothing to rate; and the rating must not change when a project adds them.
The store keeps them in their own tables (`marker`, `marker_gene`, `marker_subclass_similarity`), the rating does not
read them, and a test checks that every verdict, certainty and score is the same with and without them. A project
without `claims/markers/` gets the three tables empty. `oktopy merge` and the project tests check every record
(`oktopy.markers.check`): the schema, the id order, a paper of the inventory, a class of the class vocabulary
(`config/harmonise.toml cell_classes`), dataset ids of the project, gene symbols rather than aliases
(`claims/vocab/target_aliases.tsv`) and descriptors of the descriptor vocabulary. `oktopy markers quotes` finds every
quote in the paper's full text. The atlas shows the records on the dataset and cell-type pages
([celltypes.md](celltypes.md)).

A paper whose data a project uses but whose conclusions it did not extract can still be a source of marker records: it
gets a row in `inventory/papers.tsv` and no claim file. Claim counts, paper counts and pages count only papers with
claims.

## 2. Contexts: from a claim's words to a test

`oktopy contexts` maps every claim to the data that can test it (`claims/contexts.tsv`):

- **contrast**: the comparison text is matched against ordered rules in `config/contexts.toml` (`rules`); a contrast
  code is either a group contrast of `config/contrasts.toml` (which donors are case and which are reference), the
  stage (a continuous covariate), `within` (a structure inside one group) or `not_available` (no dataset can make
  that comparison). `claims/contrast_overrides.tsv` sets it per claim when the rules cannot.
- **cell classes and regions**: claim cell types expand to the harmonised cell classes (`[cell_class_expand]`;
  `All` is the pseudobulk of all cells, `ALL`), claim regions to dataset regions (`[region_map]`).
- **status**: `ok`, `no dataset` (the claim's own data are not harmonised here: it is still tested in every other
  dataset), `not_testable` (template `not_testable`), `not_available`, or `no contrast` (no rule matched: fix the
  rules or add an override; such a claim is never tested).

Direction is always relative to the contrast's case group. Check the orientation of every claim whose comparison
mentions a second variable ("along decline" and "along function" have opposite signs).

## 3. Data: harmonise, pseudobulk, differential expression

- **Harmonise** (`oktopy harmonise DATASET`): the dataset's loader (`src/<package>/build/<dataset>.py`) returns raw
  integer counts and the schema's cell metadata (donor, sample, region, disease, sex, age, pmi, stage, the authors'
  cell label). Harmonisation maps the authors' labels to the project's cell classes and checks them against marker
  genes (`harmonised/<dataset>_label_check.tsv`: agreement, and each label's most common marker class), or labels
  clusters by markers when there are no author labels. It stops on missing donors or regions, unknown regions,
  diagnoses or cell classes, and non-integer counts.
- **Pseudobulk** (`oktopy pseudobulk DATASET`): counts summed per donor x region x cell class (and `ALL`), units
  with at least 10 nuclei, and a unit table with one column per contrast (case, ref or empty).
- **DE cache** (`oktopy de-cache DATASET`, R): edgeR quasi-likelihood fits for every region x class x contrast with
  at least 3 case and 3 reference units, and along the stage; covariates age, sex and PMI when known for every unit
  and estimable. Each fit is a table of genes (`results/de_cache/<dataset>/de/`), logged in `de_log.tsv`.

**The donor is the unit.** Every test compares donors (or donor x region units), never cells; cell-level p values
treat thousands of nuclei from a few people as independent and are not used.

## 4. Re-tests and outcomes

`oktopy tests internal DATASET` tests the claims whose source data the dataset is (internal replication);
`oktopy tests cross DATASET` tests every other claim in it, with the claim's regions retargeted to the dataset's
(cross-dataset replication). The test template decides how. The claim's template (`test_template`, set at extraction)
is not always the name the result row carries (`template_used`, what actually ran):

| claim template | `template_used` in the tests, store and rating |
|---|---|
| `composition_donor` | `composition_clr`; `composition_labels` (authors' labels); `composition_clr_sex` (one sex); `state_share` (states) |
| `de_pseudobulk` | `de_genes`; `state_expression` (states) |
| `geneset_shift` | `geneset_shift`; `state_expression`, `state_versus` (states) |
| `state_signature` | `state_genes_shift`; `state_existence` (contrast `within`) |
| `pathology_correlation` | `state_genes_shift`; `composition_clr` (share along the stage); `sex_pathology_shift` |
| `communication_liana` | `communication_genes` (named genes only); `communication_lr` (`[tests] communication`) |
| `trajectory` | `trajectory_genes` (named genes only) |
| `genetic_enrichment` | the field's own names (e.g. `gwas_magma`, `twas_de_enrichment`) |
| any, in `claims/landscape.tsv` | `de_landscape` |
| any, in `claims/design_tests.tsv` | `design_<name>` |


| template | test | unit |
|---|---|---|
| `composition_donor` | centred log-ratio share of the class per unit; Mann-Whitney case vs reference, or Spearman with the stage | donor x region |
| `de_pseudobulk` (one gene) | the gene's edgeR result, FDR < 0.05 | donor x region (edgeR fit) |
| `de_pseudobulk`, `geneset_shift`, `state_signature` (2+ genes) | donor signature score: mean of the genes' z-scored log CPM, each with its expected sign; Mann-Whitney or Spearman | donor x region |
| `pathology_correlation` | the same, along the stage or a measure | donor x region |
| `state_signature` with `within` | state existence: the genes' co-expression in nuclei against random genes, with donor spread | nuclei, checked across donors |
| `genetic_enrichment` | the field's own test (`[tests] genetic_test`, a function of the project's package) | |
| labels, sex (curated) | a state's share from the authors' own labels (`claims/state_labels.tsv`); claims about one sex (`claims/sex_claims.tsv`) | donor x region |
| `geneset_shift` etc. with a named set (opt-in, 0.8.0) | a claim that names a process but no genes gets the genes of GO / Reactome / Hallmark sets (`[tests] genesets`, `claims/geneset_claims.tsv`); then the donor signature score | donor x region |
| `communication_liana` (opt-in, 0.8.0) | ligand-receptor score per unit: ligand in the sender's pseudobulk with receptor in the receiver's, over the pairs the claim names (or all consensus pairs); Mann-Whitney or Spearman (`[tests] communication`) | donor x region |
| DE landscape (curated, opt-in, 0.8.0) | the shape of the DE result: DEG specificity across classes, the class with most DEGs, share of DEGs down, overlap of two contrasts (`[tests] landscape`, `claims/landscape.tsv`); a pattern test | DEGs of the edgeR fits |
| `pathology_correlation`, a class's share (opt-in, 0.8.0) | the centred log-ratio share along the stage (`[tests] share_along_stage`) | donor x region |
| `communication_liana` with `within` (curated, opt-in, 0.9.0) | one sender/receiver (class or state) against another in the same units, or one pair set against another: per unit the mean log CPM (or share of pairs expressed), Wilcoxon signed-rank (`[tests] communication` plus `claims/communication_within.tsv`; `communication_within`) | donor x region, paired |
| a merged class or an author label in every dataset (curated, 0.9.0) | `claims/state_labels.tsv` with dataset `*`: the share of the labels (e.g. `cell_class` "Endothelial;Pericytes") in every dataset that has them | donor x region |
| a subpopulation without references (opt-in, 0.9.0) | `[tests] states` with `gate = true`: cells in the top 10% of the group for the state's markers (`docs/states.md`), then the usual state tests; indirect evidence in the rating | donor x region |
| `chromatin_da`, `spatial_neighbourhood`, `trajectory` | no engine test: not testable unless a curated design covers the claim | |
| `design_*` (curated, opt-in) | a design named per claim in `claims/design_tests.tsv`: niche shares, neighbour enrichment in spatial sections, association with a per-section pathology measure or the authors' pseudotime, order and gene trends along a diffusion pseudotime between labelled states, gene-gene correlation, class ranking, co-expression, presence within one group, composition classifier | donors (sections pooled or donor x grade) |

Regions and cell classes a claim covers are tested separately and combined by a weighted Stouffer z (weights the
square root of the units). Every result row has an **outcome**:

| outcome | meaning |
|---|---|
| `reproduced` | significant in the claimed direction (FDR < 0.05 for a single gene, p < 0.05 for a set or share) |
| `direction_only` | the claimed direction, not significant |
| `not_reproduced` | the opposite direction, not significant (or no expected direction and not significant) |
| `contradicted` | significant in the opposite direction |
| `not_testable` | the data, groups or genes are missing (the reason is in `note`) |

A no-difference claim is `reproduced` when its test is not significant and `contradicted` when it is; the rating then
asks for equivalence, which needs far more donors than detecting a difference.

**Gene signatures.** Gene-based claims are tested on the genes they name (`oktopy signatures`). A paper's full
gene list, curated from its supplementary tables into `claims/signatures/<paper>.tsv` (rules in
`claims/SIGNATURES.md`), replaces the named genes. Curate before trusting gene-level verdicts: three to five named
genes can disagree with the paper's full table.

## 5. Pooling across datasets

`oktopy meta` combines each claim's tests in every other dataset (`results/meta/claim_meta.tsv`): a weighted
Stouffer z and I² heterogeneity, by scope (all other datasets, same region, other regions, datasets published after
the paper) and a robustness class (robust, supported, contradicted, inconsistent, not_replicated, insufficient).

## 6. Rating: verdict and certainty

`oktopy rating` rates every claim from its informative tests (outcome other than `not_testable`), GRADE-style. The
rules are versioned in `claims/RATING.md`; in short:

- **Effect family** (composition, DE genes, gene-set and state shifts): each test's oriented z becomes an approximate
  standardised mean difference, pooled across datasets by random effects. **Pattern family** (state existence,
  genetic enrichment, concordance): detection across datasets and a combined z.
- **Verdict**: Supported (CI excludes 0 on the claimed side), Contradicted (on the opposite side), No effect (CI inside
  ±0.2), Inconclusive (anything else), Untested (no informative test: not the same as false). A no-difference claim
  is "Supported (no effect)" when the CI lies inside ±0.2.
- **Certainty**: starts from the number of independent cohorts (3+ High, 2 Moderate, 1 Low), then loses a level for
  each serious problem: risk of bias (sorted nuclei), inconsistency (I², disagreeing datasets), indirectness (other
  region, partial proxy, a claim about an organism in `[rating] indirect_organisms`), imprecision (wide CI, fewer than 200 donor units; two levels below 30
  or a single test), dependence (most weight from the paper's own cohort). Large effects and support from other
  evidence types can raise it.

Every rating carries its reasons, the regions tested and those where the evidence held, and caveats (datasets that
may share donors).

### Why a claim is untested (0.9.0)

`oktopy rating` gives every Untested claim one category, so the counts add up to the untested total
(`claims/store/claim_untested.tsv`, `untested_counts.tsv`, column `untested_category` of `claim_rating.tsv`, store
tables `claim_untested` and `untested_counts`, a panel in the atlas's methods page and a line on each claim page):

| category | meaning | examples |
|---|---|---|
| `data` | not enough data of the same kind | no dataset has the comparison, the claimed region or species; too few donors or nuclei |
| `modality` | needs another kind of data | chromatin (ATAC), spatial, protein / histology / imaging, GWAS or eQTL, bulk or another cohort |
| `publication` | the paper does not give what a test needs | no gene list and no named set fits; a subpopulation without labels or markers; a score of its own |
| `resource` | needs an outside resource not yet added | a gene-set library, regulons (TF targets), another study's gene list |
| `engine` | needs a test the engine does not have yet | trajectories, networks and rankings, comparisons within a group or by sex for some templates, DE inside subpopulations |
| `curation` | needs curation in the project | a mapping row (gene set, DE landscape, communication), subpopulation labels, a contrast, a switch that is off |
| `by_design` | cannot be tested with these data | in vitro or in vivo experiments, lineage tracing, perturbations, method or annotation statements |
| `unclear` | no rule fits | to look at; a curated row settles it |

The category comes from the engine's own evidence: the claim's template, context status and `requires`, and the notes
of its not-testable rows counted over datasets (`evidence`, e.g. "no signature genes (19 datasets)"). Whether a
comparison is missing everywhere or only underpowered is read from the DE cache's unit tables. A curated row in
`claims/untested_reasons.tsv` (claim_id, category or code, reason, fix) wins where only a person can judge; each row
records its `source` (derived or curated) and what would make the claim testable (`fix`).

## 7. Robustness and the method multiverse

The verdict rests on one primary method per task. oktopy checks that choice in the ways below. None of them changes a
verdict; the multiverse can lower certainty where a project switches it on:

- **Method registry** (`oktopy registry`, `src/oktopy/methods.toml`): for every task (DE case-control, DE along the
  stage, small and large gene sets, composition, author labels, ...) the methods that could run, ranked into tiers
  (primary, sensitivity, exploratory, excluded) by recommended practice (the single-cell best-practices book),
  donor-level units, calibration and benchmarks, each with its evidence and reason. A project can switch methods off
  in its own `config/methods.toml`, never promote one.
- **Calibration** (`oktopy calibrate`): each test on shuffled case/reference labels, where no difference is real; a
  calibrated test gives p < 0.05 in 2.5-7.5% of null tests (`results/robustness/calibration_summary.tsv`).
- **Power** (`oktopy power`): for every informative test, the power it had to detect a trivial (0.2), important (0.5)
  and the pooled effect, and why each Inconclusive claim is inconclusive (underpowered, heterogeneous, small if any).
- **Multiverse** (`oktopy multiverse`): every claim re-tested with the registry's sensitivity methods in place of its
  primary (limma-voom, DESeq2, Wilcoxon or Spearman per gene; camera and the covariate-adjusted donor score for sets;
  propeller for composition). A method counts in a dataset only after passing the same shuffled-label check there.
  `results/multiverse/agreement.tsv` lists, per claim and dataset, whether the methods agree with the primary.
- **Perturbations** (`oktopy perturb DATASET...`, report only): every donor-score and CLR-composition test row
  re-run leaving out one donor at a time (datasets with at most 150 donors) and on random subsets of 25%, 50% and
  75% of the donors. `results/perturbation/<dataset>/lodo.tsv` flags reproductions that a single donor carries
  (`fragile`); `downsample.tsv` shows how often a reproduction survives with fewer donors. Single-gene rows would
  need a DE refit per donor and are not perturbed.
- **Robustness in the rating** (`[rating] robustness = true`, rules 2.1.0): certainty drops one level when a calibrated
  method asking the primary's question reproduces the claim in none of the datasets where the primary does, and risk
  of bias drops when most of the weight comes from datasets whose contrast is confounded with age (0.5 ≤ |r| < 0.9) and
  where the covariate-adjusted donor score loses the reproduction. camera is reported, never counted; a method that
  reproduces what the primary does not never raises anything. Compare verdicts with and without the switch before
  turning it on.

## 8. The store and how it is served

`oktopy store` builds `results/store/claim_store.sqlite`: claims with their structure (subject, predicate, contrast,
context) and rating, datasets and donor groups, every test (`claim_dataset`), signatures, papers, relations between
claims, consensus statements, reference knowledge, questions, experiments (`experiment`, `experiment_claim`), marker
records (`marker`, `marker_gene`, `marker_subclass_similarity`), donor metadata (`donor_meta`) and vocabularies.

`donor_meta` (`oktopy.donors`) summarises what each dataset reports about its donors, for all donors and per
diagnosis group: the donor-level columns of `config/harmonise.toml` `obs` (sex, age, the stage column) and its
`donor_extras`, read from the cell obs of each harmonised file. Counts per value for categories and for numbers with
few values (stages, scores), otherwise median and range; never a donor's row. The atlas shows them on each dataset
page and in a table on the Datasets page; the rating does not read them. Run it, then `oktopy rating`, then
`oktopy store` again to load the ratings.

- **Knowledge graph** (`oktopy.kg`): the store as nodes (claims, genes, cell types, regions, datasets, papers,
  experiments) and edges (an experiment `checks` a claim and `measures_gene` its targets), exported with a release (GraphML, JSON) and traversed by the server.
- **Atlas** (`oktopy atlas`): one self-contained HTML page (`reports/atlas.html`, works offline) to browse claims,
  ratings, tests, datasets, genes and the graph, with an "Ask the atlas" box. Wording comes from `[atlas]`.
- **MCP server**: `oktopy serve` (stdio) and `oktopy http` (MCP Streamable HTTP plus REST and OpenAPI) give AI tools
  read-only access: `overview`, `search`, `search_claims`, `get_claim`, `get_dataset`, `get_statement`, `gene`,
  `get_markers`, `neighbours`, `connect`, `sql`, `schema`, `list_questions` (and `add_question` when writing is
  allowed). `get_claim` returns the claim's experiments, `search_claims` filters by `has_experiment` and `assay`, and
  `gene` lists the experiments that measured the gene and the marker records that name it. `get_markers` returns the
  marker records of a cell class, its class markers across papers with their consensus, and the closest subclasses of
  other papers.

## 9. Releases and private data

`oktopy release VERSION` writes a public release (`results/releases/v<VERSION>/`): the store without private
datasets and papers (`[release]` in `config/project.toml`), every claim re-rated on what remains, TSV tables, the
knowledge graph, schema.org ClaimReview JSON-LD, an RO-Crate description, the rating rules, a changelog against the
previous release and checksums. `oktopy atlas --public --db <release store>` makes the public atlas and
`oktopy audit PAGE` checks it for private names. Unpublished data stay listed under `[release]` and out of every
export until they are published.
