# Evidence rating rules, version 2.2.0

How every claim in the store gets a **verdict** (what the evidence says) and a **certainty** (how much to trust that
verdict), GRADE-style. This document is the citable statement of the rules; the implementation is
`oktopy.rating`, whose `RATING_VERSION` must equal the version above and is written to every row of
`claims/store/claim_rating.tsv`. It is copied into every project made with `oktopy new`.

Change policy: a change that can alter any verdict or certainty raises the minor version (2.1.0); a new threshold
value raises the patch version only if no rating changes; a change of the verdict or certainty categories raises the
major version. Each release of the store records the rating version it used.

Version 2.1.0 adds the robustness domain and the age-confounding flag (section 4), both from the method multiverse
and switched on per project with `[rating] robustness = true`. A project without the switch is rated exactly as by
2.0.0, and each of its rows records 2.0.0. Version 2.1.1 leaves contrasts defined by age (|r| ≥ 0.9) out of the
age-confounding flag; no rating made with 2.1.0 changes.

Version 2.2.0 adds one indirectness mismatch, "transferred state labels": a test of a subpopulation (state) whose
labels in that dataset were transferred from other datasets' author labels rather than given by the dataset's own
authors (section 4). Such tests exist only in projects with `[tests] states = true` (oktopy.states); rows of such a
project record 2.2.0. A project without that switch is rated as before and records 2.1.1 (with robustness) or 2.0.0.

Version 3.0.0 (opt-in with `[rating] scheme = "score"`, section 7) replaces the verdict of section 3 with a
**support score** from 0 to 100 and its leave-one-dataset-out range, and adds two verdicts, "Likely supported" and
"Likely not". Certainty (section 4) is unchanged. Rows of such a project record 3.0.0; a project without the switch
is rated as above.

## 1. Inputs

For each claim, the informative re-tests: rows of `claim_dataset` with outcome `reproduced`, `direction_only`,
`not_reproduced` or `contradicted` and a finite z. Per dataset one variant is used (preference: `both`, then
`revised`, then `preprint`). Tests that could not be run (`not_testable`) count for nothing. A claim without any
informative test is **Untested, very low certainty**: no dataset could test it, which is not the same as false.

Each test's z is **oriented**: positive means in the claimed direction (taken from the test engine's outcome);
direction-free claims keep the sign of the data.

## 2. Evidence families

| family | templates | how datasets are combined |
|---|---|---|
| effect | composition (CLR), DE genes, gene-set shift, state-gene shift, trajectory genes, communication genes | oriented z converted to a standardised mean difference, pooled by DerSimonian–Laird random effects |
| pattern | state existence, concordance between two diseases, GWAS (MAGMA) enrichment and specificity, familial-gene overlap | weighted Stouffer combination of oriented z, plus the share of datasets detecting the pattern |

A claim is in the pattern family only if all its tests use pattern templates.

**Effect size.** For a two-group test, d = z·√(1/n₁ + 1/n₂)/√m, where m is the number of region × cell-class tests
the engine combined; d is clipped to ±3 and SE = √(1/n₁ + 1/n₂ + d²/(2(n₁+n₂))). For a correlation with n units
(n ≥ 5), r = z/√n/√m (clipped to ±0.95), d = 2r/√(1−r²), SE = √(4/((n−1)(1−r²))). Findings that report a native
standardised effect and SE use those directly.

**Pattern weights.** w = √(n_case + n_ref) per test; combined z = Σ w·z / √Σ w².

## 3. Verdict

With the pooled SMD and its 95% CI [lo, hi] (effect family), equivalence margin 0.2:

| verdict | effect family | pattern family |
|---|---|---|
| Supported | CI excludes 0 on the claimed side (lo > 0) | detected (outcome reproduced) in ≥ 2/3 of datasets, or combined z > 1.96 with detection ≥ 1/2 |
| Partly supported | — | not Supported, but ≥ 2/3 of datasets point in the claimed direction |
| No effect | CI inside (−0.2, 0.2) | — |
| Contradicted | CI excludes 0 on the opposite side (hi < 0) | combined z < −1.96, or > 1/2 of datasets contradict |
| Inconclusive | anything else | anything else |
| Untested | no informative test | no informative test |

Claims without a direction: Supported if the CI excludes 0 on either side. **Null claims** (the claim asserts no
effect): "Supported (no effect)" if the CI lies inside (−0.2, 0.2) (pattern family: detected in ≥ 2/3 of datasets),
Contradicted if the CI excludes 0, else Inconclusive.

## 4. Certainty

**Start** from the number of independent cohorts with informative tests: ≥ 3 → High, 2 → Moderate, 1 → Low.
Then add the domain adjustments below (each 0, −1 or −2), add upgrades, and clip to the four levels
High / Moderate / Low / Very low. Untested claims are always Very low.

| domain | −1 (serious) | −2 (very serious) |
|---|---|---|
| Risk of bias | > 50% of weight from sorted nuclei in a composition test (datasets in `[rating] enriched_sort` of the project config); opt-in: > 50% of weight from tests confounded with age (below) | — |
| Inconsistency (effect) | I² ≥ 50%, or < 70% of datasets in the pooled direction, or the 95% prediction interval crosses 0 for a Supported / Contradicted verdict | I² > 75% and < 60% of datasets in the pooled direction |
| Inconsistency (pattern) | detected in < 50% of datasets while the verdict is Supported or Partly supported | — |
| Indirectness | > 50% of weight from tests with one mismatch: other region than claimed, a partial proxy for the claimed cell state (signature coverage partial / text only / none), sorted nuclei, or transferred or marker-gated state labels (2.2.0; marker-gated: oktopy 0.9.0) | > 50% of weight with two mismatches, or a claim about an organism listed in `[rating] indirect_organisms` (default: macaque) |
| Imprecision | effect: CI spans both trivial (< 0.2) and important (> 0.5) effects, or < 200 donor units; pattern: < 200 donor units | a single test, or < 30 donor units |
| Dependence | > 50% of weight from the source study's own cohort | all weight from the source cohort |
| Robustness (opt-in) | a sensitivity method asking the primary's question reproduces the claim in none of the datasets where the primary test does | — |

Agreement for inconsistency is judged against the **pooled** direction, so a contradicted claim whose datasets agree
on the opposite direction counts as consistent evidence.

**Robustness and age confounding (opt-in, `[rating] robustness = true`).** The method multiverse (`oktopy
multiverse`) re-runs each test with sensitivity methods, each checked on shuffled labels first. Only methods that ask
the primary test's question count: limma-voom, DESeq2 and Wilcoxon for single genes, the covariate-adjusted donor
score for gene sets, propeller for composition. camera asks whether the claim's genes change more than the rest of
the transcriptome, a different question, and is reported, never counted. A method counts in a dataset only where it
passed its shuffled-label check there (2.5–7.5% of null tests at p < 0.05, for that test and contrast kind).

- The primary test sets the verdict; the multiverse only lowers certainty.
- Robustness −1: for at least one counted method, among the datasets where the primary test reproduces the claim and
  the method was checked, the method reproduces it in none.
- Age confounding (risk of bias): a test is flagged when its contrast correlates with age among the donors it compares
  (0.5 ≤ |r| < 0.9, the case indicator or the stage against age) and the covariate-adjusted donor score loses its
  reproduction there. A contrast with |r| ≥ 0.9 is defined by age (aged vs young donors): the adjusted score leaves
  age out of it, and it is not flagged. More than 50% of the weight from flagged tests lowers risk of bias by 1 (at most −1 in total
  with sorted nuclei).
- A method reproducing what the primary test does not (a gain) never raises a verdict or certainty.

**Upgrades** (only if no domain is −2): +1 for a large effect (Supported, |SMD| ≥ 0.8 and both CI limits ≥ 0.5 in
magnitude); +1 for triangulation with reference knowledge from another evidence type that directly supports the
claim (`claims/background.yaml`, `supports_claims`); at most +2 in total.

## 5. Scope and caveats

Every rating carries the regions tested and the regions where the evidence held (scope of validity), the reasons for
each adjustment in plain words, and caveats such as possible donor overlap between datasets drawn from the same
biobanks (reported, not merged).

Not yet assessed (listed on every rating, as worded in `[rating] not_assessed` of the project config; here: a gradient
with disease stage, triangulation beyond the reference records, and adjustment for age, sex, post-mortem interval and
RNA quality). Adjustment is partial, not absent: single-gene tests read edgeR fits with age, sex and post-mortem
interval as covariates where known (`de_cache.R`); the donor signature score and the composition tests are not
adjusted (the covariate-adjusted donor score is a multiverse method and counts only for robustness).

A mouse (or other non-primate) claim tested in that species' data is direct evidence for that claim and is not marked
down. How such results bear on human disease is shown separately (other-species tests and group comparisons), never in
the rating. `[rating] indirect_organisms` lists organisms whose claims are marked down by two levels (default
`["macaque"]`, the rule since 2.0.0). The template families (section 2) are `[rating] effect_templates` and `pattern_templates`.

## 6. Thresholds

All thresholds are initial values for the sensitivity analysis, kept together in `THRESH` in `oktopy.rating`:

| name | value | used for |
|---|---|---|
| equiv, trivial | 0.2 | equivalence margin (No effect), trivial effect |
| important | 0.5 | important effect (imprecision, upgrade) |
| large | 0.8 | large effect (upgrade) |
| i2_serious, i2_very | 0.5, 0.75 | inconsistency |
| conc_serious, conc_very | 0.7, 0.6 | share of datasets in the pooled direction |
| donors_ois, donors_min | 200, 30 | optimal information size, minimum donor units |
| weight_major | 0.5 | share of weight that triggers a domain |
| detect_supported | 2/3 | pattern family detection |
| confound_r | 0.5 | correlation of a contrast with age that flags age confounding (opt-in) |
| defining_r | 0.9 | correlation above which a covariate defines the contrast: not adjusted for, not flagged (opt-in) |

## 7. Support score (version 3.0.0, opt-in)

Section 3 makes each verdict a yes/no on an interval, so one large dataset can decide it: a pooled interval dominated
by one dataset can call a claim Contradicted that three of four datasets reproduce. With `[rating] scheme = "score"`
the verdict comes from a graded score instead.

**Effect family.** A Bayesian random-effects model of the datasets' SMDs d_i with standard errors s_i:
d_i ~ N(μ, s_i² + τ²), prior μ ~ N(0, 1) and τ ~ half-normal(0.5), evaluated on a grid (no sampling, so the score
is reproducible). The **support score** is 100 × P(μ on the claimed side | data); for claims without a direction
100 × P(|μ| ≥ 0.2); for null claims 100 × P(|μ| < 0.2).

**Pattern family.** Each dataset votes with the direction of its test (its oriented z; where there is none, its
outcome): the share of datasets pointing the claimed way has a Beta(1 + for, 1 + against) posterior and the score is
100 × P(share > 1/2). A dataset that points the claimed way without reaching significance counts for the claim, not
against it; detection itself is required for Supported (below). No-difference patterns: a dataset finding no
difference counts for, any other outcome against.

**Leave one dataset out.** The score is recomputed without each dataset in turn; the range [min, max] and the
dataset whose removal moves it most (`score_pivot`) are stored with the score.

| verdict | rule |
|---|---|
| Supported (or Supported (no effect)) | score ≥ 95, at least two datasets, and ≥ 80 without any single dataset; pattern family: at least two datasets detect it on their own |
| Likely supported | score ≥ 80, not Supported |
| Contradicted | score ≤ 5, at least two datasets, and ≤ 20 without any single dataset; pattern family: at least two datasets contradict it on their own |
| Likely not | score ≤ 20, not Contradicted |
| No effect | a directional effect claim with P(\|μ\| < 0.2) ≥ 0.80 |
| Partly supported | pattern family, ≥ 2/3 of datasets in the claimed direction |
| Inconclusive | anything else |
| Untested | no informative test |

So a single dataset can make a claim Likely supported or Likely not, never Supported or Contradicted, and a firm
verdict must survive the loss of any one dataset. Store columns: `score`, `score_loo_min`, `score_loo_max`,
`score_pivot`, `n_for`, `n_against`. Values (`SCORE` in `oktopy.rating`): prior_sd 1.0, tau_sd 0.5, supported
0.95, likely 0.80, equiv 0.2.

**Other species.** With `[tests] cross_species` the score also rates each claim on its tests in the other species
(`oktopy tests species`: genes by one-to-one orthologue, cell states by their curated counterpart), one rating per
target model (the test's comparison, labelled by the `[groups]` "contrast" grouping, so mouse models stay apart),
by the same rules and certainty domains; a test of a counterpart state that only partly matches the claim's state is
indirect evidence. These ratings go to `claim_rating_scope.tsv` (facet `species`; store table `claim_rating_scope`)
and are shown beside the claim's own rating; they never change it.

**Claimed region** (`[rating] region_scope = "claimed"`, either scheme). A claim that names a region is rated on its
tests in that region only (the `[region_map]` regions of the claim's region, and its source dataset's test); the
default, `"pooled"`, keeps tests in other regions in the claim's rating as indirect evidence (section 4). A claim
tested only outside its region is Untested in its own scope, with the regions it was tested in named. Its tests in
other regions are rated apart, one rating per other region (`[rating] region_targets` names dataset regions to rate
together), by the same rules and certainty domains, without the other-region flag since the region rated is the one
tested: `oktopy tests regions DATASET` tests each claim in every other region of a dataset that samples several, one
region at a time, on the claim's own comparison; a single-region dataset's cross test is already its region's. These
ratings go to `claim_rating_scope.tsv` (facet `region`). The claim rating lists where the claim holds beyond its
scope (`extends_to`: Supported, Likely supported or Supported (no effect) in another region or species) and where it
does not (`not_extends_to`: Contradicted, Likely not or No effect).

