# Subpopulation claims (states)

Many published single-cell claims are about a subpopulation of a broad cell class: SPP1+ macrophages, goblet cells
among secretory cells, CTHRC1+ fibroblasts, aberrant basaloid cells. The harmonised datasets share only the broad
classes, so before 0.4.0 such claims were either tested on the whole class (a proxy that measures something else) or
left untested. With `[tests] states = true` (opt-in; without it nothing below runs and no output changes) oktopy
labels states in every dataset and tests these claims on them.

## Data model

- `config/states.toml` lists **groups** (the classes a state is a share of: `within = ["Fibroblasts",
  "Myofibroblasts"]`) and their **states**, each with a species, canonical markers from the papers and regular
  expressions that map claims to it.
- `[author.<dataset>.<group>]` maps a dataset's own labels to states. Such a dataset is a **reference** for the
  group. Its states come from its authors; states its map does not name cannot be tested in it (its labels do not
  resolve them).
- Every other dataset gets **transferred** labels for the group: nearest-centroid assignment (Spearman over marker
  genes, as SingleR) to centroids learned from the references of the same species. The transfer features are each
  state's top genes against the rest of the group in each reference, with the canonical markers left out.
- `oktopy states DATASET` writes `harmonised/states/<dataset>.tsv.gz` (state per cell and group),
  `<dataset>_source.tsv` (source, cells, marker AUROC, usable) and the state pseudobulk
  `harmonised/pseudobulk/<dataset>_states.h5ad`; `oktopy pseudobulk` then exports each state as a class
  `state_<name>`, so the edgeR DE cache fits states like classes.

### Without references: marker-gated states (0.9.0)

A subpopulation named by a paper is often labelled in no dataset (or only in private data that must not be a
reference). With `gate = true` on a state, datasets without references for its group label it from its markers: per
cell the mean z-scored log expression of the state's markers (z over the group's cells in that dataset); a cell is in
the state when that score reaches the `gate_quantile` (default 0.9: the top 10% of the group) and is the highest of
the gated states. `source` is "markers". Two group options limit the labelling: `transfer = false` (never transfer
this group, e.g. when its only references are private) and `datasets = [...]` (label the group only there).

The share of a gated state is fixed per dataset by construction, so only differences between donors inform: the share
test compares donors (case vs reference or along the stage), the state-vs-rest test compares the state's cells with
the rest of the group within each donor. The gating markers are left out of a claim's genes in `state_versus` (as
transfer features are), and the rating counts a test on gated labels as indirect ("marker-gated state labels").

## Agreement and validation

- **Marker agreement**, every dataset and state: the AUROC with which the mean expression of the state's canonical
  markers separates its cells from the rest of the group. The markers are not transfer features, so for transferred
  labels this is an independent check. Transferred states below `min_auc` (default 0.7) or without two measured
  markers are not used in that dataset; author labels are used as given and their AUROC is reported for comparison.
- **Leave-one-reference-out** (`oktopy states validate`): each reference's author labels predicted from the other
  references; recall and precision per state (`results/states/validation.tsv`).

## Tests

A claim maps to a state through `claims/state_claims.tsv` (claim_id, state, ref_state, test, note) or else through
the first state whose `match` fits its `cell_state`. The test follows from the claim's template and contrast unless
the table names it:

| test | when | what |
|---|---|---|
| `state_share` | composition claims with a group contrast or the stage | the state's share of its group per unit (log odds), Mann-Whitney between case and reference units or Spearman with the stage, as the author-label share test |
| `state_expression` | gene claims (DE, gene set, state signature, pathology) with a group contrast or the stage | the claim's genes in the state's pseudobulk, by the class gene-level test (donor signature score, edgeR for one gene) |
| `state_versus` | gene claims with the contrast `within`, or any claim with a `ref_state` | the claim's genes in state A against state B, or against the rest of the group, in the same units: per unit the mean of sign x (logCPM A - logCPM B), Wilcoxon signed-rank across units |

A state that a dataset does not resolve, or whose transferred labels fail the agreement check, makes the claim not
testable in that dataset, with the reason. Existing curated author-label tests (`claims/state_labels.tsv`) keep
precedence.

## Rating

Rating rules 2.2.0 add one indirectness mismatch, "transferred state labels" (and, from oktopy 0.9.0, "marker-gated
state labels", the same rule for gated states): a test whose state labels came from
label transfer rather than from the dataset's authors. More than half of a claim's weight on such tests lowers
certainty by one level; with a second mismatch (another region), by two. Author-labelled tests carry no flag. A
`state_versus` test on transferred labels is also limited by construction: the transfer features are genes that
separate the states, so a claim gene among them would test the transfer itself. Such genes are left out of
`state_versus` tests on transferred labels (with a note), and a claim made only of them is not testable there.

## Limits

- The transfer is only as good as the references: a state named by one reference only is defined by those authors.
- States with no reference in a species (e.g. most mouse states outside one dataset) cannot be transferred.
- Targeted panels (Xenium, CosMx) measure few transfer genes; with fewer than 20 the state is not transferred.
- Sorted datasets: shares within a group are kept (sorting selects classes, not states), but a sort that selects a
  state (e.g. a reporter) biases them.
