# Curated test settings

Most claims are tested from their contexts (`claims/contexts.tsv`, made by `oktopy contexts` from
`config/contexts.toml`) and their gene signatures (`claims/SIGNATURES.md`). Three small tables, all optional, set the
test of single claims where the rules cannot. Record the reason for every row; re-run `contexts` (overrides) or the
re-tests after a change.

## `claims/contrast_overrides.tsv`: the contrast of one claim

Columns `claim_id`, `contrast`, `note`. Use it when the comparison text maps to the wrong contrast (orientation along a
second variable, a trajectory) or when no contrast in the data matches (`not_available`).

## `claims/state_labels.tsv`: a state's share from the authors' own labels

For claims about the share of an author-defined state (a supertype, subcluster or microglial state) in a dataset whose
nuclei carry that label. The re-test compares the share of the listed labels among the nuclei of `within` per donor x
region (log odds), case vs reference or with the stage. Other datasets keep their usual test (the state's markers, if a
signature exists) unless `other_datasets` is `none`. One row per claim x dataset:

| column | meaning |
|---|---|
| `claim_id` | the claim |
| `dataset` | a dataset whose harmonised obs has the labels |
| `label_column` | the obs column with the labels (kept by the loader, e.g. `supertype_author`) |
| `labels` | the claim's labels, `;`-separated; their nuclei are pooled |
| `within` | the cell classes forming the denominator, `;`-separated (empty: all nuclei of the unit) |
| `measure` | a numeric unit column for a continuous contrast instead of the stage (empty: the stage) |
| `other_datasets` | empty: datasets without the labels keep their usual test (the state's markers); `none`: they cannot test the claim (e.g. a share said unchanged while the state's genes change) |
| `note` | where the labels come from and the rule that chose them |

Choose labels by a rule applied the same way to every claim (e.g. "credible change in >= 80% of the authors'
reference models in both regions"), and name the source table.

## `claims/sex_claims.tsv`: claims about one sex

Claims whose comparison is between the sexes get the contrast `sex`. With `[tests] sex = {column = "sex", contrast =
"<case_vs_control code>"}` in `config/project.toml`, each is tested within the sex it names:

| column | meaning |
|---|---|
| `claim_id` | the claim |
| `sex` | `female` / `male` (the sex the claim says shows the effect; the other sex is reported alongside), or `both` (tested in each sex; reported as the sex that tests the claim hardest: for a no-difference claim the larger change, p doubled for the two tests) |
| `measure` | `composition` (class share, `[tests] sex` contrast, within each sex), `pathology_shift` (mean correlation of all genes with a pathology measure, within the sex; donors permuted), or `not_testable` |
| `column` | for `pathology_shift`: a numeric unit column (empty: the stage) |
| `note` | why this measure tests the claim, or why it cannot be tested |

Without `[tests] sex`, or without a row, a `sex` claim is not testable.

## `claims/design_tests.tsv`: designs the templates do not cover

With `[tests] designs = true` in `config/project.toml`, claims listed here are tested by a curated design (oktopy
`designs` module) before any other test, in the datasets named, whatever their context's status. Use it for claims
about spatial niches and neighbourhoods, a pathology measure scored per section, the authors' pseudotime of spatial
units, the order of states or the trend of genes along a path between labelled states, gene-gene correlation, ranking
between cell classes, co-expression in single cells, presence of a state within one group, or a composition
classifier. One row per claim x dataset x part:

| column | meaning |
|---|---|
| `claim_id` | the claim |
| `design` | `share`, `composition_distance`, `neighbours`, `measure_association`, `pseudotime_trend`, `pseudotime_order`, `path_order`, `path_trend`, `path_gene_order`, `donor_gene_correlation`, `cell_gene_correlation`, `class_ranking`, `coexpression`, `state_versus`, `existence_in_group`, `classifier` (parameters: the module's docstring) |
| `dataset` | the dataset the row runs in, or `all` |
| `params` | `;`-separated `key=value` (lists `,`-separated), e.g. `column=CNiche; labels=C8; contrast=ILD_vs_control; expect=-1` |
| `note` | why this design tests the claim, and which part of the claim it leaves out |

Rows of one claim in one dataset are parts that must all hold: the claim's result is its weakest part, and a part
that cannot be tested makes the claim not testable there. `expect` is the claimed sign of the design's raw statistic;
every result's z is oriented to the claim (positive = as claimed). Donors are the unit: spatial sections are pooled
per donor, or kept as donor x grade units with a permutation that respects donors. Spatial designs read cell
coordinates from `results/spatial/<dataset>.parquet` (x, y and any per-cell columns, indexed by obs name). Register
each `design_<name>` in `[rating] effect_templates` (or `pattern_templates` for `existence_in_group` and `classifier`).
Never list a claim whose design would not test what it says; record it in `claims/untested_reasons.tsv` instead.
