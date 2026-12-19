# Claim format

One YAML file per paper, `claims/<paper_id>.yaml`, holding a list of claims. Each claim is one conclusion the authors
draw from their data, written so that it can be re-tested in other datasets. Fields, their meaning and their allowed
values are in `config/schema.toml`; the generated JSON Schema (`claims/schema/claim.schema.json`) checks every file in
CI. Ids are `<paper_id>-C<nn>`, numbered in order of appearance; findings of this project go to `claims/findings.yaml`.

## Experiments

One YAML file per paper, `claims/experiments/<paper_id>.yaml`, holding the orthogonal wet-lab experiments the authors
ran to check their sequencing claims (in situ hybridisation, immunostaining, RT-qPCR, western blot, cell or animal
models). Ids are `<paper_id>-E<nn>`, numbered in order of appearance. Experiments are shown with the claims they
check, never rated. `config/schema.toml [experiment]` holds the required fields and vocabularies;
`claims/schema/experiment.schema.json` checks every file in CI, together with the rules below.

| field | meaning |
|---|---|
| `id`, `paper` | `<paper_id>-E<nn>`; the paper id is the file name |
| `claims` | ids of the claims of this paper that the experiment checks; at least one, each a sequencing claim |
| `statement` | what the experiment showed, in one sentence |
| `quote` | verbatim from the paper, at most 40 words; checked against the full text |
| `figure`, `figure_url` | the panel(s), e.g. `Fig. 1F` or `Fig. S5`, and a DOI or PMC figure page. Link figures, never copy them |
| `assay`, `readout` | the method (vocabulary in `[experiment.vocab]`) and `mRNA` or `protein` |
| `targets`, `counterstain` | gene symbols of what was measured and of markers used to gate cells |
| `marker_check` | an experiment that checked the marker itself, e.g. its specificity |
| `region`, `cell_type`, `cell_state` | as in claims |
| `comparison`, `direction` | as in claims; `comparison: none` and `direction: NA` without a group contrast |
| `n_case`, `n_ref`, `n_units` | donors per group; cells, ROIs or images if reported |
| `unit_of_analysis` | `donors`, `cells`, `ROIs`, `images` or `unclear` |
| `tissue_source` | `same_donors`, `same_cohort`, `independent_cohort` or `unknown` |
| `result` | `confirms` (significant, same direction), `direction_only` (same direction, no or failed test), `not_significant`, `contradicts`, `no_contrast` |
| `reported_stat` | test, statistic and P, as reported |
| `former_claim_id` | the claim id this record replaced, if it was converted from a claim |
| `notes` | caveats: legend and text disagree, unclear units, small n |

Rules (`oktopy merge`, `pytest tests`):

- A record is never also a claim: no claim has a modality from `[experiment] claim_modalities`, no claim keeps a
  record's `former_claim_id`, no claim has a record's quote, and no two records share paper, panel, targets and
  comparison.
- One exception: a claim the paper states as a conclusion, which rests only on an experiment and which no sequencing
  claim states, stays a claim when its `kept_as_claim` field says why. A record must document its experiment, and
  records may link to it.
- `confirms` and `direction_only`: the record's direction agrees with each linked claim's (up, enriched and
  associated_pos against down, depleted and associated_neg), and its comparison resolves to the claim's contrast
  through `config/contexts.toml`. A record that tested another grouping (another stage, a subset of cases) starts a
  sentence in `notes` with "Comparison differs:" and says how.
- `contradicts`: the direction is opposite to the claim's.
- `no_contrast`: `comparison: none`, `direction: NA`, and the linked claim is not a two-group contrast with a
  direction (it may be a subpopulation, a trajectory, a within-group or other claim).
- `targets` and `counterstain` hold gene symbols. Protein and antibody names map to symbols in
  `claims/vocab/target_aliases.tsv` (`alias`, `symbol`, `note`); keep the name used in the paper in `notes`.
