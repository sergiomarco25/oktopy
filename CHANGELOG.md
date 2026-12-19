# Changelog

## 0.13.0 (unreleased): the authors' cell-type markers

Marker records: the marker genes each paper says, in its text, that it used to identify its cell classes and
subclasses, stored as records, shown in the atlas and never rated. No verdict, certainty or score changes: the rating
does not read the new tables, and a test rates the worked example with and without its marker records and finds every
rating equal. A project without `claims/markers/` gets three empty tables and is otherwise built and rated exactly as
by 0.12.0.

- Records: `claims/markers/<paper_id>.yaml`, ids `<paper_id>-M<nn>`; fields in `claims/SCHEMA.md` and
  `config/schema.toml [markers]` (levels, species, the descriptor vocabulary `claims/vocab/subclass_descriptors.tsv`,
  required fields; every key has a default). `oktopy schema` writes `claims/schema/marker.schema.json`; `oktopy merge`
  checks the records and writes `claims/markers.yaml`, with problems in `claims/validation.tsv`: schema, id order and
  duplicates, a paper of the inventory, a class of `config/harmonise.toml cell_classes`, dataset ids of the project, no
  gene alias (`claims/vocab/target_aliases.tsv`), a parent for each subclass, descriptors of the vocabulary.
- `oktopy markers check | fetch | quotes`: the rules; PMC full texts by NCBI efetch into `raw/fulltext/` (outside
  git); every quote found verbatim in its paper's full text.
- Store: tables `marker`, `marker_gene` and `marker_subclass_similarity` (pairs of subclass records of the same class
  and species with the Jaccard of their gene sets, `n_shared` and the shared genes), in SQLite and as
  `claims/store/*.tsv`. Public releases drop the records of private papers and take private datasets out of each
  record's `datasets`.
- MCP: `get_markers(cell_type, paper, level)`, read-only; `gene` lists the marker records that name the symbol.
- Atlas, dataset pages: in "Genes that mark each class" the authors' markers are bold and green in the heatmap and the
  dot plot (a gene a record of the dataset names for the class its column is grouped under), with a switch
  "Authors' markers: on / off"; below, "Markers the authors used" lists each class and subclass record, every gene
  bold, bold green when it is also a top DEG of that class in the dataset. A dataset without records says so.
- Atlas, cell-type pages: a card "Markers used to identify ..." with the class markers across papers and their
  consensus (named by at least half of the papers that annotate the class, and by at least 2), each paper's
  subclasses, and a heatmap of the class's subclass records across datasets (Jaccard), ordered by dataset or by
  descriptor, with a select that lists a subclass's closest subclasses in other datasets.
- The claim-replication skill extracts markers with the claims (`references/extraction.md` section 10), including
  for datasets' source papers that have no claims. The project test template checks the records
  (`test_markers_follow_the_rules`) and no longer reads `claims/markers.yaml` as a claim file.
- The worked example has eleven marker records of its two papers.
- Fixed: `oktopy store` reads the `pmid` column of `inventory/papers.tsv` as text. A row without a PMID, such as a
  preprint added as a marker-only source, made every PMID a float, shown as "31042697.0" on the papers page.

## 0.12.0 (unreleased): experiment records and donor metadata

Experiments: the orthogonal wet-lab experiments (in situ hybridisation, immunostaining, RT-qPCR, western blot, cell
or animal models) that a paper's authors ran to check its sequencing claims, stored as records linked to those
claims, shown in the atlas and never rated. No verdict, certainty or score changes: the rating does not read the new
tables, and a test rates the worked example with and without its experiments and finds every rating equal. A
project without experiment files is built and rated exactly as by 0.11.0.

- Records: `claims/experiments/<paper_id>.yaml`, ids `<paper_id>-E<nn>`, linked to claims of the same paper
  (`claims`); fields, vocabularies and rules in `claims/SCHEMA.md` and `config/schema.toml [experiment]` (template
  defaults; `claim_modalities` lists the modalities only experiments may have). `oktopy schema` writes
  `claims/schema/experiment.schema.json`; `oktopy merge` checks the records and writes `claims/experiments.yaml`.
  Protein and antibody names map to gene symbols in `claims/vocab/target_aliases.tsv`.
- Checks (`oktopy.experiments.check`, run by `oktopy merge`, the project tests and the engine tests): schema and id
  order; links to existing sequencing claims of the same paper; no experiment stored also as a claim (modality,
  former claim id, quote, same panel, targets and comparison); a `confirms` or `direction_only` record agrees with
  its claim in direction and contrast (another grouping only with a "Comparison differs:" note), `contradicts` is
  opposite, `no_contrast` links no two-group directional claim; targets are gene symbols. A record whose comparison
  is the claim's own text needs no contrast rule. A claim that rests only on an experiment modality may stay a claim
  when its new optional field `kept_as_claim` says why and a record documents its experiment.
- Store: tables `experiment` and `experiment_claim` (SQLite, and `claims/store/experiment.tsv`,
  `experiment_claim.tsv`). Knowledge graph: node type `experiment`, edges `checks`, `measures_gene`, `reports`.
  MCP: `get_claim` returns the claim's experiments, `search_claims` takes `has_experiment` and `assay`, `gene`
  lists the experiments that measured the gene.
- Release diff: a claim id that an experiment replaced (`former_claim_id`) is reported as "moved to experiment
  <id>", not as removed.
- Atlas: the Claims page filter "With / Without experimental validation" with an assay filter; one filter bar
  shared by the Claims page and the dataset pages' "Claims drawn from this dataset" (each page keeps its own
  filters; the dataset page has no source-dataset select); a ◆ marker on validated claims; cards on the claim page
  (assay, targets, donors per group, unit of analysis with a warning when unclear or at most 4 donors per group,
  tissue, result, statistic, a link to the figure, quote, notes); a section on the gene pages; `#claim/<former id>`
  opens the claim at its experiment; search and "Ask" include the records.
- Donor metadata (`oktopy.donors`, store table `donor_meta`): what each dataset reports about its donors, for all
  donors and per diagnosis group, from the donor-level `obs` columns and the `donor_extras` of
  `config/harmonise.toml` (read from each harmonised file's cell obs). Counts per value for categories, stages and
  scores, otherwise median and range; aggregates only. The atlas shows a "Donors: what this dataset reports" panel on
  each dataset page and a donor table on the Datasets page (`[atlas.donors]` labels, hide, table). Not read by the
  rating.
- Public release: experiment records of private papers are removed with the papers' claims.
- Worked example: four experiments (one confirms, one contradicts, one not significant, one converted from a
  former imaging claim). Skill: how to extract experiments (`references/extraction.md` section 9).
- Tests: the check for repeated top-level names in the page script skips regex literals inside template expressions
  (`.replace(/"/g, ...)` in the glossary helper opened a string there, so the scan lost count of the names).

## 0.11.0 (2026-12-17)

- **The drug-candidate score stops saturating** (`oktopy repurpose`). An item of a disease-vs-control expression
  claim naming one or two genes, or of a survey DE gene, rated Supported with High certainty, had weight exactly 1,
  and `1 - (1 - 1) = 1` pinned its target at `evidence = 1`: no further evidence, for or against, could move it. The
  drug score inherited the ceiling, since `S` was a noisy-or over the best three targets, so a drug on one such
  target tied with a drug on three, and `score = S x M x N` collapsed onto the handful of values `M x N` takes. In
  the diabetes type 2 run 38 of 219 targets sat at `evidence = 1`, 21 drugs tied at `score = 1.00`, and `SCN3A`
  alone — one survey finding, 49 interchangeable ligands — carried 41 of the top 60 candidates, which were sodium-
  channel blockers and opioid agonists; in the lung run 541 of 2588 targets sat at 1 and 19 of the top 20 candidates
  tied at 1, 16 of them riding `ADRB2`. Three changes, none of which depends on where an item came from:
  - every evidence item now enters capped at `0.7 x weight` (no single observation is conclusive), and the items of
    one **source** — the paper of a claim, the consensus statement, the survey, a genetics source — combine with the
    i-th counting `0.5 ** i` before the sources combine as a noisy-or. `evidence` therefore stays below 1 and rises
    with every independent observation: 0.70 for one Supported / High item, 0.81 for two of one source, 0.91 for two
    sources, 0.97 for three. `targets.tsv` gains `n_sources`;
  - a target's evidence is tempered for a drug by its **selectivity** `1/sqrt(max(1, n_drugs/20))`: a target with
    dozens of interchangeable ligands says less about any one of them (1 up to 20 drugs, 0.63 at 50). `targets.tsv`
    gains `selectivity`;
  - `S` combines **all** the drug's fitting targets, the i-th counting `0.7 ** i`, so a drug on several supported
    targets strictly beats one on a single target of the same strength. `candidates.tsv` gains `n_targets`, and the
    tie-break after `support_sum` is now the number of fitting targets.

  On the same inputs and caches: diabetes type 1 keeps the gliptins at the top (saxagliptin first, 8 DPP4 drugs in
  the top 20) with 9 distinct scores in the top 20 instead of 6; diabetes type 2 drops from 4 drugs tied at 1.00 to
  2 tied at 0.70 with 10 distinct scores in the top 20, `SCN3A` falls from 17 of the top 20 to 4, and HGF and CHRNA3
  antagonists enter; lung drops from 19 tied at 1.00 to one drug at 0.875 with 14 distinct scores in the top 20,
  `ADRB2` bronchodilators leave the top entirely and MMP inhibitors (marimastat, andecaliximab), the integrin αv
  antagonist cilengitide, cathepsin K inhibition and PTGER2 agonists take their place.

  The ranking changes in every field; projects should diff their verdicts and candidate lists before bumping the pin.

- The gene -> Ensembl lookup batches its genes in sorted order, so its cache key no longer depends on the order the
  targets came in — an order that follows the evidence, and so changed whenever the scoring did.

## 0.10.1 (2026-12-17)

- Private data in public releases and pages, found while releasing a field with a private dataset on 0.10.0.
  `oktopy release` re-rated the public store but kept the owner's `claim_rating_scope` table, whose score pivot and
  reasons name the private dataset and paper, so the release audit failed and the release was marked not public; the
  public rating's scope rows now replace it (the table is dropped when the public rating has none). In the public
  atlas, the "Models vs human" statement rows listed and counted the member claims of private papers; they are now
  recomputed from the claim rows the public page keeps. `oktopy atlas --public` runs the private-name audit on the
  page data and stops before writing if any private dataset, paper or gene module is named. No rating changes.

## 0.10.0 (2026-12-16)

- Fixes found in the release review: `oktopy translation` read the DE cache with the cell class as it is written in
  the data, while the cache names its files with spaces and brackets replaced, so every class whose name has a space
  (T cells, Dendritic cells, Smooth muscle...) was "not testable" in every model and the published share reproduced
  counted only the single-word classes. The atlas is byte-reproducible again (the gene index came out of a set, so
  the page depended on PYTHONHASHSEED and a release checksum changed between builds). `oktopy atlas --public` stops
  if the store still holds a dataset named in `[release] private_datasets`, instead of publishing it (the public page
  is built from a release store). The public model-fidelity shares are recomputed from the features the public page
  shows. The survey tiles count the comparison on screen only, composition similarity and its outlier flag compare
  inside one species/model group, and the sex and stage blind spots are per model, so no mouse model is pooled with
  another or with human. The home page counts the genes a claim names (not every gene of a signature) and picks its
  examples in a fixed order. The timeline counts donors whose diagnosis is outside a comparison as "not in this
  comparison" instead of dropping them. The page parts under `atlas/` are covered by the packaging test, so a part
  that the build never joins fails the suite.

- Story and consensus pages (atlas): the Story uses the full width with its prose in two balanced columns and says
  its order at the top: human tissue first by stratum, then every model on its own, then the comparison across
  species; within each part, paragraphs (by the statements they cite; the prose is not changed) and statements run
  strongest first (supported with high certainty, partly supported, contested, inconclusive, contradicted, not yet
  tested), with the clearest human findings first. Statement strips draw only the comparisons their statements were
  tested in, at a fixed width with abbreviated headers (full name on hover), scroll inside the figure instead of
  wrapping, clamp the statement to two lines and show ten rows before "show all". The consensus page explains how a
  statement is built (members, weights, thresholds, certainty, why the comparison dots are context only, a worked
  example from the field's own statements), puts the consistent statements first, then partly supported (light
  green), contested (amber), inconclusive, not holding and not yet tested. The store's synthesis data carry the rule
  (`synthesis.rules()`). No statement or claim is rated differently.
- Atlas pages (papers, cell types, genes, ask): headers use the full content width. Papers: each paper is marked
  "full text available" or "claims & quotes only" and links to its DOI, PubMed and data accessions (`pmid` is read
  from the store's source table); in the reader the notes sit beside their paragraph and are about twice as wide with
  less padding, so a paper reads shorter. Cell types opens with the "Cell by cell" figure. Genes: the genes the claims
  name become a figure (top 40 by claims, stacked by rating, with a gene by cell-type dot matrix; filters by cell type
  and species; case variants of a symbol merged, species kept apart by the filter), the full table below, collapsed.
- Atlas home is a first overview: what was done with the counts (papers → claims → datasets → tests → ratings),
  Figure 1, the 3-5 most consistent consensus statements as one-liners, an "Explore" grid (one line and a number or
  small picture per part; Across datasets, Timeline, Mouse models vs human and Drug candidates only when the build
  has their data), the question box, "How solid is the published literature" (top themes, the rest behind "show all")
  and project links (`[atlas] repo_url`, `data_url`). "What the claims add up to" and "Cell by cell" leave home.
- The Overview tab is gone; its page stays without a tab for the pooled figures and reference knowledge (old
  `#overview/...` links work; `#overview/sec-lit` goes to home), with long statement lists in two columns.
- Glossary (`oktopy.glossary`, page `#glossary/<term>`): verdicts, certainty and the GRADE domains, outcomes, support
  score, informative test, internal vs cross-dataset, pseudobulk, donor level, region and model scope, context-only
  tests, consensus statements, untested categories, data-derived findings; each with how it is computed and an
  example, thresholds read from `oktopy.rating`. Small (i) links next to these labels on claim pages, Methods and
  home. A project rewords or adds entries with `claims/glossary.tsv`.
- `oktopy celltypes` (new engine step, `oktopy.celltypes`, docs/celltypes.md): the cell-type report of every dataset
  (`results/celltypes/`, `results/umaps/`) from the harmonised h5ad, the same for every field: top DEGs per class
  (one-vs-rest Wilcoxon), a z-scored heatmap matrix, the authors' label -> class flows, a confusion matrix of
  harmonised class vs an independent marker call with per-label agreement and flagged labels, and an embedding with
  donor and sex codes. Datasets labelled from Leiden clusters say so. `--out DIR` for trial runs; the atlas reads
  another folder with `[atlas] celltypes_dir` or `$<PREFIX>_CELLTYPES_DIR`. Dataset page: DEG heatmap across the full
  width, a key-value annotation strip, an alluvial plot and the confusion matrix; the embedding's controls (dot size
  now visible as discs from 2 px; colour by class, authors' label, diagnosis, donor, sex) are delegated handlers.
  Earlier reports still render.
- `oktopy survey` (`oktopy.survey`, docs/survey.md): basic analyses across the harmonised datasets that need no claim,
  per species, model (mouse models never pooled), tissue and comparison: cell-class composition (logit share per donor
  unit, DerSimonian-Laird with I²), consensus DEGs from the edgeR DE cache (weighted Stouffer and inverse-variance
  log fold change, reproducibility counts) and co-expression modules found per dataset and kept when they recur
  (Jaccard matching), scored per donor and tested against each comparison, sex, age and stage. Every pooled result is
  a data-derived finding rated by one fixed rule with the claims' verdict words, written to `results/survey/`
  (`findings.tsv`, the contract read by translation and repurpose) and never into claim ratings. Of the genes, only
  the supported ones seen in at least `findings_min_k` (3) datasets become findings, the `findings_top` (20) strongest
  per species x model x region x comparison x class x direction, so a genome-wide meta-analysis does not drown the
  model comparison and the drug candidates in weak genes; every consensus gene stays in `de_consensus.tsv`. Atlas tab
  "Across datasets" (forest plots, consensus-gene strip and volcano, module recurrence matrix, association heatmap).
- Study timeline and blind spots (`oktopy timeline`, `oktopy.timeline`, atlas tab "Timeline"): papers in publication
  order (curated `inventory/publication_dates.tsv` or `--dates`, else the year; same-date papers are concurrent); each
  claim new, co-discovered or a repeat of an earlier claim (same consensus statement and direction, or same cell
  class + genes/process + direction + claim family; `claims/claim_equivalence.tsv` settles any pair), and the earlier
  claims it contradicts. Per study: new claims by outcome, repeats and whether they hold, contradictions, and a
  contribution score (new findings x verdict weight x certainty weight, `[timeline]` weights). Figures: knowledge
  curve, one bar per study, saturation with a trend. Blind spots: coverage matrix (cell class x species/model x
  modality x region, case/control donors), sex/stage/ancestry, claims untested for lack of data, and a ranked list of
  missing datasets with what each would add. Human and each species apart; ratings unchanged. Outputs in
  `results/timeline/`; the atlas reads them (or `$OKTOPY_TIMELINE_DIR`); `--public` pages read
  `timeline_public.json` (no private papers or datasets).
- Mouse models against the human disease (`oktopy translation`, `oktopy.translation`; docs/translation.md): every
  human claim, consensus statement and data-derived survey finding that holds is checked in each animal model, the
  models kept apart (from the cross-species tests, and the DE cache with one-to-one orthologues for survey findings).
  Outputs `results/translation/feature_model.tsv`, `model_fidelity.tsv` (share reproduced per model with a Wilson 95%
  interval, per kind, consensus statement and cell class) and `best_model.tsv` (per feature the models that
  reproduce it, ranked); atlas tab "Models vs human" (hidden without animal datasets). Context only: no human rating
  changes.
- `oktopy repurpose`: drug candidates for the field's disease from the findings that hold (human claims rated
  Supported / Likely / Partly supported, supported consensus statements, survey DE genes and modules, genetics), each
  target with its direction; Open Targets, ChEMBL, ClinicalTrials.gov and Europe PMC lookups cached under
  results/repurpose/cache/; a deterministic score (target support x direction fit x clinical maturity x novelty), five
  categories, "would worsen" flags, a clinic check against the disease's own drugs. Atlas tab "Drug candidates"
  (owner-only: left out of `--public` pages unless `[repurpose] public = true`). Equal scores (the support term
  saturates for a drug on several strong targets) are ranked by the total fitting evidence of the drug's targets.
  Labelled as computational hypotheses
  for research, not treatment advice. docs/repurpose.md.

## 0.9.0 (2026-12-15)

Why each claim is untested, and tests for subpopulations and within-group comparisons. A project that changes no
config or curated file is tested and rated exactly as by 0.8.0 (rating rules stay 2.2.0); it gains the untested
categories.

- Untested categories (`oktopy.untested`, written by `oktopy rating`): every Untested claim gets one category (data,
  modality, publication, resource, engine, curation, by_design, unclear), a code within it, a reason in plain words,
  what would make it testable, and the evidence it rests on (the notes of its not-testable rows counted over
  datasets). The counts add up to the untested total. Outputs `claims/store/claim_untested.tsv`,
  `untested_counts.tsv`, the column `untested_category` in `claim_rating.tsv`, store tables `claim_untested` and
  `untested_counts`, a panel on the atlas's methods page and the reason and fix on each untested claim's page. A row
  in `claims/untested_reasons.tsv` (claim_id, category or code, reason, fix) settles what only a person can judge;
  free-text categories from earlier versions are read with the same rules. A public release replaces both tables
  with those of its re-rating, so they hold no private claim or count.
- Marker-gated subpopulations (`[tests] states`, `gate = true` on a state in `config/states.toml`): in datasets
  without references the state is the top `gate_quantile` (default 10%) of its group by the mean z-scored expression
  of its markers. Rated as indirect evidence ("marker-gated state labels", like transferred labels); its markers are
  left out of the claim's genes in `state_versus`. Group options `transfer = false` (never transfer, e.g. private
  references) and `datasets = [...]`.
- Within-group communication (`[tests] communication` plus `claims/communication_within.tsv`): one sender or
  receiver (a class or a state) against another in the same units, or one pair set against another; per unit the
  mean log CPM of the pairs (or the share expressed), Wilcoxon signed-rank (`communication_within`).
- `claims/state_labels.tsv` rows with dataset `*` apply to every dataset whose label column has the labels: a merged
  class (`cell_class` "Endothelial;Pericytes") or an author label several datasets share.
- DE landscape `overlap`: optional `contrast` and `region` columns for the first table (late-stage genes in one region
  against early-stage genes in another).

Checked on copies of three projects with every test switched on and the new curated files: untested claims went
from 130 to 114, 61 to 59 and 166 to 160 (24 claims gained a verdict, none changed otherwise), and no claim is left
in `unclear`. With no switch or curated file changed, every store table matches 0.8.0.

## 0.8.0 (2026-12-15)

Four new re-tests for claims that had no engine test, each opt-in in `[tests]`; a project without the switches is
tested and rated exactly as by 0.7.0 (rating rules stay 2.2.0).

- Gene sets (`[tests] genesets = {LIB = "path.gmt"}` plus `claims/geneset_claims.tsv`): a claim that names a pathway
  but lists no genes is tested as a donor signature score on the named MSigDB-style sets (5 to 500 genes, kind
  `pathway_genes`, signature `geneset:<sets>`). `oktopy genesets suggest` proposes sets for each claim from its
  statement, `oktopy genesets check` checks the mapping file. Claims with their own genes keep them.
- Cell-cell communication (`[tests] communication = true`, or a table with `resource`): a ligand-receptor claim that
  names no genes (one that does keeps its gene test) is tested per unit as the mean z-scored ligand and receptor
  expression of the pairs it names (from the LIANA consensus resource; a complex takes its lowest subunit), between
  groups or along the stage (`template_used` = `communication_lr`).
- DE landscape (`[tests] landscape = true` plus `claims/landscape.tsv`): claims about the number, share or overlap
  of DE genes per class are tested from the DE cache (`specific_share` against one half, `top_class`,
  `share_down`, `overlap`; `de_landscape`, a pattern template).
- Share along the stage (`[tests] share_along_stage = true`): a pathology-correlation claim about a class with no
  genes is tested as that class's share along the stage (`composition_clr`).
- Claim page: an evidence card with each dataset's d and its standard error (forest plot), the weight it got, its
  flags, the one-donor-out and donor-downsampling results and the other DE methods. The store loads
  `rating_test`, `claim_meta`, `multiverse_*` and `perturbation_*` for it; a public release drops `rating_test` and
  `claim_meta` when private data were pooled into them.
- `[rating] indirect_organisms` (default `["macaque"]`) names the organisms whose evidence counts as indirect; the
  default is what earlier versions did, now written in RATING.md, which before said "non-human".
- The CLI warns when a project's config turns on a switch newer than the oktopy version it pins.
- Docs: README lists the three public stores and says the meta step is a summary the rating does not read;
  concepts.md maps claim templates to the test that runs and lists the templates with no engine test (chromatin,
  spatial, trajectory) and which tests are covariate-adjusted.

## 0.7.0 (2026-12-12)

- Contrasts: a numeric range on any unit column (`age = {min = 0.5}`), for model ages and other numbers; before,
  only the stage took a range.
- Claimed-region rating (opt-in, `[rating] region_scope = "claimed"`): a claim that names a region is rated on its
  tests in that region only, and rated again in each other region it was tested in, one rating per region
  (`[rating] region_targets` groups dataset regions), to show whether it extends beyond the region it was made for.
  New `oktopy tests regions DATASET` tests each claim in every other region of a multi-region dataset, one region at
  a time (`results/tests/regions/`, store table `claim_dataset_region`). The claim rating gains `extends_to` and
  `not_extends_to`; the page shows a "Beyond the claim's scope" card (per other region, with its tests, and per
  other species), tags in the claims matrix and on paper cards, and other-region tests as hatched cells.
  Without the switch nothing changes.
- DE cache: paired units. A unit table with a `pair` column (e.g. the animal whose lesioned and intact hemispheres
  are two units; a donor-level extra of config/harmonise.toml) is fitted within pairs (`~ pair + group`) on the
  pairs holding one case and one reference unit (>= 3 pairs). Units without the column are fitted as before. The
  shuffled-label calibration and the multiverse DE methods use the same paired design.
- Other-species rating (with `[rating] scheme = "score"` and `[tests] cross_species`): each claim is rated again on
  its tests in the other species, one support score and verdict per target model (`claim_rating_scope.tsv`, facet
  `species`, store table `claim_rating_scope`), kept apart from the claim's own rating; a partial state counterpart counts as
  indirect evidence. The page shows these ratings under the claim's rating, in the claims matrix and on paper
  cards, and the other-species tests as hatched cells of the matrix. The store keeps `state_counterpart` and
  `state_relation` of each other-species test.
- Curated test designs (`oktopy.designs`, opt-in with `[tests] designs = true` and `claims/design_tests.tsv`): tests
  for claims whose design the templates do not cover - shares of the authors' spatial niches (donors; grades of
  sections compared with a donor-respecting permutation), niche-composition distances, neighbour enrichment in
  spatial sections (k nearest neighbours against random labels or the section's other cells), association with a
  per-section pathology measure, trends and order along the authors' pseudotime of spatial units, order of states and
  gene trends / gene-set timing along a diffusion pseudotime between labelled states, donor- and cell-level gene-gene
  correlation, ranking of a gene between cell classes, co-expression against independence, state existence within one
  group, and a donor-level composition classifier. Rows of one claim are parts that must all hold (the weakest is
  reported); z is oriented to the claim; donors are the unit; each design draws from its own random stream. Claims
  listed for a dataset are tested there whatever their context's status. A design's standardised effect carries a standard error no narrower than
  its own test implies (|d|/|z|), so the rating's interval agrees with the test with few donors. Without the switch nothing changes.
- `retest.state_existence_test` takes optional `cells` and `rng` (defaults unchanged).
- Rating: a claim without an up/down direction whose informative tests are all curated designs is judged in the
  direction its designs test (their z is oriented to the claim); other claims are rated as before.
- Dependencies: `pyarrow` joins the analysis extra and the conda environment (spatial designs read cell coordinates
  from parquet).

- Annotated papers (`oktopy manuscripts`, docs/manuscripts.md): each paper's text with every sentence a claim was
  taken from highlighted in the colour of the claim's rating, a note beside it (verdict, certainty, one square per
  dataset test, the result per species or model, its consensus statements, a link to the atlas), related sentences
  marked, a minimap and a "headline claims only" switch. `--fetch` reads each paper's licence from Europe PMC and
  fetches the full text only where the licence allows adapted copies (CC BY, BY-SA, BY-NC, BY-NC-SA, CC0); other
  papers get a page of their claims with short quotes and a link to the publisher. Claim pages link to the sentence.
- Mouse models kept apart: `[tests] cross_species` contrasts may list several counterparts (one per model:
  bleomycin, silica, a genetic model), each tested where the dataset has it; a `[groups]` grouping may be
  `"contrast"`, the comparison each test used, labelled by `[groups.labels]` (store, atlas, papers).
- Atlas redesign: a white page set in Source Serif 4 and IBM Plex Sans, hairline rules instead of boxed cards, colour
  only for data. A landing page of figures (every claim as one square by rating, the consensus statements with the
  evidence per species and model, the claims per cell type), drawn species icons, one glyph and colour per cell
  lineage used on every page, an organ outline (`[atlas] organ = "lung"` or `"brain"`), a Methods page (papers,
  claims, datasets with their embeddings, cell classes, tests, ratings, limits), and dataset embeddings
  (results/umaps/<dataset>.json) shown on the dataset pages, coloured by cell class, the authors' labels or diagnosis.
- Claims table: the dataset columns can be ordered and grouped by a dataset attribute (species, model, assay,
  year, donors), with a band naming each group.
- The annotated papers are part of the page: with raw/manuscripts/ (`oktopy manuscripts --fetch`) the atlas carries
  every paper's reading view at `#papers` and `#paper/<id>` (`#paper/<id>/<claim>` scrolls to the claim), so nothing
  links to a separate file; the landing page lists the papers with their ratings. The standalone pages remain as an
  export.
- Dataset pages: the cell-type annotation (results/celltypes/<dataset>.json: the authors' labels and the class each
  was mapped to, the marker check, and a dot plot of canonical markers per class), the other species' tests run on
  the dataset (context), and UMAP controls (dot size, label size, names on the plot, plot size).
- Untested claims: claims/untested_reasons.tsv (claim_id, category, reason) is shown on each claim with no test;
  test notes are shown in plain words ("no donor-level test for this kind of claim" instead of "handled in a later
  pass").
- Cell types carry their glyph on the cell-type pages and claim pages.
- `[atlas] brand` and `noun`: the name in the header and what the page calls itself in running text (default
  "atlas"; e.g. "review").
- Support score (rules 3.0.0, opt-in with `[rating] scheme = "score"`; claims/RATING.md section 7): each claim gets
  a score from 0 to 100, the posterior probability (Bayesian random effects on the datasets' SMDs; a Beta posterior on
  the share of datasets pointing the claimed way for patterns) that the claim holds, and its range when any one
  dataset is left out. Supported and Contradicted need at least two datasets and must survive leaving any one out
  (patterns: two datasets detect, or contradict, it on their own); otherwise "Likely supported" or "Likely not". One dataset can no longer contradict a claim that the others reproduce. Store columns
  `score`, `score_loo_min`, `score_loo_max`, `score_pivot`, `n_for`, `n_against`; the claim page draws the score
  with its range and bands. Without the switch nothing changes.
- Cross-species tests by orthology (opt-in, `[tests.cross_species] orthology` and `states`; oktopy.orthology): a
  claim's genes are translated to the other species by one-to-one orthologue (MGI homology classes; genes with
  none or several are left out and named in the test's note), never matched by spelling, and a claim about a cell
  state is tested on the state's curated counterpart (same / equivalent / partial / none, with references), each
  counterpart apart. Without the keys the species tests are as in 0.6.0.
- Genes pages from pooled differential expression (opt-in, `[atlas] gene_meta = [contrast, ...]` with
  `gene_meta_labels`): per contrast and cell class the genes up and down across datasets (weighted Stouffer over the
  edgeR tables of every dataset, weighted mean logFC, share of datasets in the same direction, BH FDR per class) as
  heatmaps, the genes the claims name by family with their verdicts, and a page per gene across classes.
- Annotated papers: the notes are folded under their paragraph and open on a click of the sentence (or "Show all
  notes"), so the text stays compact and each note sits next to its sentence.
- Fix (0.6.0): the claim page's "Group by" menu received the grouping names as a list and put every test under
  "not reported"; it now receives the name -> column map.
- Fix: dataset years stored as 8-byte integers are read back as numbers on the page.
- Tests: the page script runs in node against stub DOM objects (claims table in every order, claim pages in every
  grouping, landing, methods and dataset pages), and so do the annotated-paper pages.

## 0.6.0 (2026-12-10)

- Tests in the other species (`[tests] cross_species`, with `match_species`): `oktopy tests species DATASET` tests
  each claim in the other species' datasets on a counterpart contrast from the config (`within` keeps `within`);
  results in results/tests/species/ and the store table `claim_dataset_species`. Context only: never in the rating.
- Group comparisons (`oktopy.groups`, opt-in with `[groups]`; docs/groups.md): for each claim and dataset attribute
  (species, tissue, assay, anything in inventory/datasets.tsv) the result in each group (combined z, call, pooled
  effect) and a test of the difference between groups (Cochran's Q), with a pattern such as "holds in human only".
  Store tables `claim_group` and `claim_group_diff`; recomputed by `oktopy release`. Context only.
- Atlas: a claim's tests can be grouped by a dataset attribute, each group with its result; the other species'
  tests are shown as context.
- Without `[tests] cross_species` and `[groups]` the store is as in 0.5.1; the page adds only the "Group by" menu.
- A test parses the page script with node where node is installed (the CI runners).

## 0.5.1 (2026-12-10)

- Fix: the atlas page was empty in 0.5.0. The synthesis code declared a top-level `SYN`, which the Ask search
  already declares (its synonym table); a repeated `const` is a syntax error, so the browser ran none of the page
  script. Every page built with 0.5.0 is affected, with or without `[synthesis]`; rebuild it with 0.5.1. The
  synthesis constant is now `SYNTH`, and a test fails on any name declared twice at the top level of the page script.

## 0.5.0 (2026-12-10)

- Atlas split by species when `[tests] match_species = true`: claims take their species from
  claims/claim_species.tsv (else the paper's), datasets from inventory/datasets.tsv; the overview shows each
  species' claims and consensus statements side by side, the claims explorer filters by species (dataset columns of
  that species), consensus statements and datasets are grouped by species, and the Ask records name the species.
- Consensus statements with the verdicts "inconclusive" and "not yet tested" get their own groups.
- `[atlas] dataset_kind` and `data_note` set the datasets wording (defaults unchanged).
- Without `match_species` the store and the page are as in 0.4.0.
- Synthesis layer (`oktopy.synthesis`, opt-in with a `[synthesis]` table; docs/synthesis.md): statements over
  groups of claims in claims/synthesis.yaml (supporting and opposing members, optional stratum), rated from their
  members' verdicts by one rule (synthesis rules 1.0: supported, partly supported, contested, inconclusive,
  contradicted, not yet tested, with a certainty), divided by configurable strata (rules on claim and dataset
  columns, e.g. organisms and regions), and a landing narrative (claims/narrative.md) whose numbers are placeholders
  filled from the store and whose citations are checked against the statements' and claims' verdicts. `oktopy
  synthesis` checks both (`--draft` prints a skeleton); `oktopy store` writes claims/store/synthesis_statements.tsv,
  synthesis_check.tsv and the store tables synthesis_*, and the statements replace claims/consensus_statements.tsv.
  The atlas then opens on a Summary page: overview, one section per stratum with its statements, then the claims.
- `oktopy release` recomputes the synthesis from the public store after the re-rating; with private material the
  curated notes are blanked and a narrative whose checks fail on the public data is left out.
- `synthesis.yaml` is not read as a paper's claim file (`oktopy merge`, the project template's test and Snakefile).
- Without `[synthesis]` the store and the page are as in 0.4.0 (the Summary item is hidden): the PD and AD projects'
  store files, store tables and atlas data are identical (only the build time differs).

## 0.4.0 (2026-12-04)

- Subpopulation claims (`oktopy.states`, opt-in with `[tests] states = true`; docs/states.md). `config/states.toml`
  lists groups of cell classes and their states (species, canonical markers, patterns that map a claim's cell_state
  to a state) and each reference dataset's author labels per group. `oktopy states DATASET...` labels every group:
  author labels where the dataset has a map, else labels transferred from the references of the same species
  (nearest centroid, Spearman over marker genes learned per state; canonical markers are never features). Per
  dataset and state the AUROC of the canonical markers is reported, and transferred states below `min_auc` are not
  used. Writes harmonised/states/ and a state pseudobulk; `oktopy pseudobulk` exports states as classes
  `state_<name>` for the DE cache. `oktopy states validate` predicts each reference from the others.
- New re-tests for claims mapped to a state (claims/state_claims.tsv or the state's patterns): `state_share` (share of
  its group per unit), `state_expression` (the claim's genes in the state's pseudobulk) and `state_versus` (state A
  against state B or the rest of the group in the same units, Wilcoxon signed-rank; on transferred labels the
  transfer's own genes are left out). Rows carry `state` and `state_source` (author / transferred), which the store
  keeps when present.
- Rating rules 2.2.0: a test on transferred state labels counts as indirect ("transferred state labels"). Recorded
  only by projects with `[tests] states = true`; others keep 2.1.1 / 2.0.0 and their ratings.
- `oktopy run` has a `states` step after harmonise (empty unless the switch is on). The author-label share test is
  now `retest.share_from_labels` (same results).
- With the switch off every output of the worked example is identical to 0.3.3 (except the atlas build time). The
  PD and AD projects re-run from tests to the rated store with 0.3.3 and 0.4.0 give byte-identical test, rating and
  store tables; only claim_meta.tsv differs, in the last digits (at most 3e-13 relative, the two runs
  were on different nodes; the meta-analysis code is unchanged).

## 0.3.3 (2026-12-04)

- `[tests] match_species = true` (opt-in; default false, nothing changes without it): a claim is tested only in
  datasets of its own species, in `tests internal` and `tests cross`. Claim species come from
  `claims/claim_species.tsv` (claim_id, species; `any`: no restriction), else from the `species` of the claim's paper
  in `inventory/papers.tsv` when it names one species (several, e.g. "human + mouse", or none: no restriction, with a
  count printed). Dataset species come from the `species` column of `inventory/datasets.tsv` (keyed by `dataset`,
  else `cohort`; missing: no restriction, with a warning). A pair of different species is `not_testable` with the
  note "other species (<claim species> claim, <dataset species> data)"; its test is not run, so no random draws.
- `oktopy supplements --only REGEX` no longer stops with KeyError 'paper' when REGEX matches no file of any paper: it
  prints "no files matched" and writes nothing. Help and docstring say that `--only` is a full match (`re.fullmatch`).

## 0.3.2 (2026-12-02)

- `oktopy multiverse summary` no longer stops on a dataset whose re-tests are all not testable (no DE fits), whose
  tables have no z, p or set_test column.
- The covariate-adjusted donor score leaves out a covariate that defines the contrast (|r| >= 0.9 against it, e.g.
  age for aged vs young donors); adjusting for it removed the very effect tested, which the robustness domain and
  the age-confounding flag then read as a lost reproduction. Merely confounded covariates (|r| < 0.9) stay in.
- Rating rules 2.1.1: the age-confounding flag applies to contrasts confounded with age (0.5 <= |r| < 0.9), not to
  contrasts defined by age (|r| >= 0.9, new threshold `defining_r`). No rating made with 2.1.0 changes.

## 0.3.1 (2026-12-02)

- `oktopy perturb` no longer stops on a dataset without DE fits, whose stored re-tests have no z column.

## 0.3.0 (2026-11-30)

- `oktopy perturb DATASET...|summary` (phase 7c, report only; `results/perturbation/`): each donor-score and
  CLR-composition test row is replayed leaving out one donor at a time (datasets with at most `--lodo-max-donors`
  donors, default 150) and on random donor subsets (`--fractions`, default 25/50/75%, `--reps` 20 draws). The replay
  recomputes only the per-donor statistics a row pools and pools them as the re-test does; with every donor kept it
  must reproduce the stored re-test (`check.tsv`). `lodo.tsv` flags reproductions lost by dropping a single donor
  (`fragile`); `downsample.tsv` gives the share of draws reproducing per fraction. Single-gene and other DE-cache
  rows, state existence, author labels, sex-split and genetic tests are not perturbed.

## 0.2.0 (2026-11-30)

Rating rules 2.1.0: the method multiverse can lower certainty, never change a verdict. Opt-in per project with
`[rating] robustness = true`; without it every rating is that of 2.0.0 (and records 2.0.0).

- **Robustness domain** (`claims/RATING.md` section 4): certainty −1 when a sensitivity method that asks the primary
  test's question (limma-voom, DESeq2, Wilcoxon, the covariate-adjusted donor score, propeller) and passed its
  shuffled-label check in that dataset reproduces the claim in none of the datasets where the primary does. camera is
  reported, never counted; a method reproducing what the primary does not never raises anything.
- **Age confounding** (risk of bias): a test is flagged when its contrast correlates with age among the donors compared
  (|r| ≥ 0.5, threshold `confound_r`) and the covariate-adjusted donor score loses its reproduction there; more than
  half of the weight flagged lowers risk of bias by one. The flag is kept apart from the indirectness flags.
- `oktopy multiverse summary` also writes `confounding.tsv` (each contrast's correlation with age per dataset) and an
  `age_r` column in `agreement.tsv`.
- The store, release and atlas carry a `robustness` domain column only when the rating has one; the atlas shows the
  domain row only then.
- Decided 2026-11-30 in the reference project: the rank-based, unadjusted donor score stays the primary test for gene
  sets; the covariate-adjusted score is a sensitivity method.

## 0.1.0 (2026-11-21)

First standalone release of the claim-replication engine, until now copied into each project as `src/claimstore/`.

- Engine taken from the reference project's working tree on 2026-11-21 (branch `phase7b-multiverse`, on commit
  2904152, with the uncommitted method-multiverse work: `multiverse.py`, `de_sensitivity.R`,
  `composition_sensitivity.R`, native effect sizes in `retest.py` and `build_store.py`, method registry 0.3.0).
  Rating rules 2.0.0. Docstrings still name the reference project's development phases (7a, 7b) where a choice was
  made.
- Package `oktopy` with one command line, `oktopy`; the R scripts, atlas page, method registry, project template,
  worked example and Claude Code skill ship as package data.
- The engine finds its project from `--project`, `$OKTOPY_PROJECT`, `$OKTOPY_CONFIG` (or the older
  `$CLAIMSTORE_CONFIG`) or the working directory, instead of assuming it sits in `<project>/src/claimstore/`. The
  default environment-variable prefix is `OKTOPY`.
- `oktopy new` (was the reference project's `scripts/63_new_project.py`): projects no longer copy the engine; they
  pin the oktopy version (`requirements.txt`, `[project] oktopy`) and commands warn on a mismatch. New projects get a
  Snakefile with a laptop and a SLURM profile, and inventory columns `n_case` / `n_control`.
- `oktopy example`: two synthetic datasets with planted effects and ten claims of two fictitious papers, end to end
  in minutes. `oktopy run`: every step in order.
- Fixes against the copied engine (outputs of existing projects unchanged unless noted):
  - a claim listing several cell types as a YAML list with no gene or state stopped the store build (`build_store`);
  - the atlas read a field-specific staging column; it now shows the column named by `[claims] staging_field`
    (the page's data gain a `staging` key);
  - the R scripts read counts with `gzip -dc` instead of `zcat` (macOS);
  - the atlas page's always-shown wording is tissue-neutral ("Regions", "Biobank"); a project keeps "brain
    regions" with `[atlas] regions_label`. The brain map and its sections appear only with a project's region
    tables, as before;
  - `multiverse all` and the release's re-rating run the engine as a module, so they work with an installed package.
