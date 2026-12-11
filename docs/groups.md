# Group comparisons and tests in the other species

Added in oktopy 0.6.0. Both are opt-in and both are **context only**: they never change a claim's verdict or
certainty. `oktopy.rating` reads only the `claim_dataset` table, and neither feature writes to it.

## Why
A claim's tests are pooled over every dataset in which it could be tested. That hides structure: a claim can hold in
human lung and not in mouse, in tissue and not in blood, in scRNA and not in imaging panels. Grouping the tests by a
dataset attribute shows where a claim holds, and a test between the groups says whether the difference is larger
than the datasets' noise.

## Tests in the other species (`[tests] cross_species`)
With `[tests] match_species = true` a claim is tested only in datasets of its own species. With

```toml
[tests.cross_species]
contrasts = { IPF_vs_control = "bleo_fibrotic_vs_control", bleo_fibrotic_vs_control = "IPF_vs_control" }
```

`oktopy tests species DATASET` tests the other species' claims in DATASET on the counterpart contrast (`oktopy run`
and the Snakefile add the step). Claims compared within one group (`within`) keep it; a claim whose contrast is not in
the table is not testable, with the reason. Gene symbols match case-insensitively, so one-to-one orthologues with the
same symbol (SPP1 and Spp1) are found; genes whose symbols differ between species are missed.

Results go to `results/tests/species/<dataset>.tsv` and the store table `claim_dataset_species` (role
`other_species`, with the claim's contrast in `claim_contrast` and the tested one in `contrast`).

## Group comparisons (`[groups]`)

```toml
[groups]
by = { species = "species", tissue = "region", assay = "modality" }
[groups.labels.assay]
"Xenium|CosMx" = "imaging panel"
```

For each claim and grouping, the claim's tests (its source dataset, the other datasets, and the other species'
datasets) are split by the attribute, and for each group the store keeps (`claim_group`):

| Column | Meaning |
|---|---|
| `k`, `datasets` | datasets with an informative test |
| `z`, `p` | combined z (weighted Stouffer, weights √units), positive = as claimed |
| `call` | `holds` (p < 0.05 as claimed), `opposite` (p < 0.05 against), `not shown`; for a no-difference claim `holds` (p ≥ 0.05) or `effect found` |
| `est`, `se` | pooled effect, positive = as claimed (inverse variance; standard errors from \|effect\| / \|z\| or the test's own); with k ≥ 2 the standard error is widened by the spread between the group's datasets |
| `own` | for the grouping `species`: 1 for the claim's own species |

and for each claim and grouping (`claim_group_diff`):

| Column | Meaning |
|---|---|
| `pattern` | `holds in all`, `holds in <groups> only`, `against the claim in all`, `opposite between groups`, `against the claim in <groups>`, `not shown in any`, `one group tested` |
| `q`, `df`, `p_between` | Cochran's Q between the groups' pooled effects (chi-square, groups − 1 df); only the claim's most common test template counts, so that the effects share a scale. Computed only when every group has at least 2 datasets with an effect (a single dataset gives no estimate of the spread between datasets) and the template has a donor-level effect size (not for state existence, trajectory, communication or state-versus-state tests) |
| `larger_in` | with `p_between` < 0.05, the group with the largest pooled effect in the claimed direction: a claim can hold in every group and still be larger in one |
| `few` | a tested group has fewer than 2 datasets |

Reading it: a `p_between` below 0.05 says the groups differ more than their datasets vary. A large `p_between` with
`few = 1` says little: one or two datasets per group rarely show a difference even when there is one. Effects of
different platforms and species are compared on the scale each test reports (log fold change, composition
difference, score difference), so a difference can come from the platform as well as the biology.

`oktopy release` recomputes both tables from the public store after private datasets are removed.

## In the atlas
Each claim page's "All tests" table has a "Group by" menu (the `[groups]` groupings; without `[groups]`: organism,
region, assay and year from the dataset table). Each group gets a header row with its result, and the pattern and the
test between groups are shown above the table. The other species' tests appear with the role "other species" and a
"context" label, and in the forest plot marked "(other species)".

## Models kept apart: the "contrast" grouping

A grouping whose column is `"contrast"` groups each test by the comparison it used, labelled by
`[groups.labels.<name>]` (first matching regular expression). With several counterparts per claim in
`[tests] cross_species` (one per mouse model), a human claim's tests in bleomycin, silica and a genetic model each
form their own group, and the human disease comparisons (IPF, other ILD) theirs:

```toml
[tests.cross_species]
contrasts = { IPF_vs_control = ["bleo_fibrotic_vs_control", "silica_vs_control", "I73T_vs_control"] }

[groups]
by = { species = "species", model = "model", comparison = "contrast" }

[groups.labels.comparison]
"bleo" = "mouse: bleomycin"
"silica" = "mouse: silica"
"I73T" = "mouse: Sftpc I73T"
"IPF" = "human: IPF"
```
The atlas landing page reads the evidence of each consensus statement through this grouping when it is set.
