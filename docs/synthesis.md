# Synthesis: statements over claims, strata and a landing narrative

A field's store holds hundreds of claims, each with its own re-tests and rating. The synthesis layer adds what a
reader needs first: a short narrative of the main changes in the disease, built on **statements** that each sum up a
group of claims, divided by a **stratum** that suits the field (species or model, tissue, cell lineage, ...). It is
opt-in: without a `[synthesis]` table in `config/project.toml` the store and the atlas are exactly as before.

## Files

| File | Written by | What |
|---|---|---|
| `claims/synthesis.yaml` | the field (curated) | the statements: text, member claims (supporting / opposing), optional stratum, optional curated verdict |
| `claims/narrative.md` | the field (drafted, reviewed) | the landing text: an overview and one section per stratum, citing statements and claims |
| `config/project.toml` `[synthesis]` | the field | where the two files are, the strata and how claims and datasets fall into them |
| `claims/store/synthesis_statements.tsv` | `oktopy store` | each statement with its computed rating and numbers (git, for review and diffs) |
| `claims/store/synthesis_check.tsv` | `oktopy store` | every problem found in the statements and the narrative (git) |
| store tables `synthesis_statement`, `synthesis_member`, `synthesis_stratum`, `synthesis_section` | `oktopy store` | the same for the atlas, the MCP server and SQL |

The statements also fill the store's `consensus_statement` table and the `supports_statement` / `opposes_statement`
relations, so the atlas's consensus pages, the knowledge graph and the MCP server show them with no further change.
With `[synthesis]` on, `claims/consensus_statements.tsv` is not read (a field moves its statements to the YAML file).

## Configuration

```toml
[synthesis]
statements = "claims/synthesis.yaml"      # default
narrative = "claims/narrative.md"         # default
across_label = "Across strata"            # statements whose members fall into more than one stratum
# Strata in display order. A claim falls into the first stratum whose `claims` rule it meets: for each store column
# named (organisms, regions, region_groups, cell_types, contrast, paper, ...), every value of the claim (";"-split)
# must be in the listed values. `datasets` does the same for datasets (organism, regions, modality, ...): it is used
# to count a stratum's datasets and to split a statement's tests by stratum. Both are optional.
strata = [
  { id = "human_lung", label = "Human lung tissue", claims = { organisms = ["human"], regions = ["lung", "airway"] },
    datasets = { organism = ["Homo sapiens"], regions = ["lung", "airway"] } },
  { id = "mouse", label = "Mouse models", claims = { organisms = ["mouse"] }, datasets = { organism = ["Mus musculus"] } },
]
```

The axis is whatever the rules name; nothing in the engine knows about species. A PD field could divide by region
(`regions = ["SN"]` / `["putamen", "caudate"]`), an AD field by cell lineage (`cell_types = [...]`).

## Statements (`claims/synthesis.yaml`)

```yaml
statements:
  - id: S-H01
    statement: In human IPF the alveolar epithelium is lost; AT1 and AT2 cells are a smaller share of epithelium
    short: loss of AT1 and AT2 cells
    stratum: human_lung          # optional; default: the members' common stratum, else the across stratum
    supporting: [adams2020-C04, habermann2020-C04, mayr2021-C09]
    opposing: []                 # claims that assert the opposite of the statement
    note: One sentence of context the numbers cannot give (optional).
    verdict: established         # optional curated verdict, with verdict_reason; the computed one is kept beside it
    verdict_reason: Shown by histology long before single-cell data.
```

A supporting claim asserts the statement (or a part of it); an opposing claim asserts its opposite. A claim that is
only related (a different gene, a mouse marker tried in human) is not an opposing member: it belongs in its own
statement, which then makes the disagreement visible.

## Rating rule (synthesis rules 1.0)

Each **tested** member (verdict other than Untested) contributes weights *for*, *against* and *unsettled*:

| Member verdict | Supporting member | Opposing member |
|---|---|---|
| Supported, Supported (no effect) | for 1 | against 1 |
| Partly supported | for 0.5, unsettled 0.5 | against 0.5, unsettled 0.5 |
| Inconclusive | unsettled 1 | unsettled 1 |
| No effect, Contradicted | against 1 | for 1 |

With F, A and U the sums and T = F + A + U:

| Condition | Verdict |
|---|---|
| T = 0 | **not yet tested** |
| A = 0 and F ≥ 2/3 · T | **supported** |
| A = 0 and 0 < F < 2/3 · T | **partly supported** |
| F > 0 and A > 0 | **contested** |
| F = 0 and A ≥ 2/3 · T | **contradicted** |
| otherwise (F = 0) | **inconclusive** |

**Certainty** (supported, partly supported, contradicted; none otherwise) is the median certainty of the *deciding*
members (those giving weight to the verdict's side: *for* for supported and partly supported, *against* for
contradicted), lowered one level when the deciding members come from one paper, and one level for partly supported.
It never goes below Very low.

A curated `verdict` in the YAML file wins (for knowledge from outside the single-cell data, such as histology); the
computed verdict stays in the store beside it, and `synthesis_check.tsv` notes the difference.

### Numbers

Every number shown with a statement or a stratum is counted from the store at build time: members, papers, tested
members and their verdicts, datasets and informative tests (outcome other than not_testable) of the members, those
tests by dataset stratum, and per stratum its claims, papers, datasets and statements. Nothing is typed by hand.

## Narrative (`claims/narrative.md`)

```markdown
## overview: Lung fibrosis
Idiopathic pulmonary fibrosis (IPF) is a progressive scarring of the lung ... This atlas re-tests {field.claims}
claims of {field.papers} studies in {field.datasets} datasets.

## human_lung: Human lung tissue
The alveolar epithelium is lost [[S-H01|supported]], while airway-type cells expand [[S-H02|supported]] ...
```

- A section heading is `## <id>: <title>`. The id `overview` opens the page; an id equal to a stratum id puts that
  stratum's statements under the text; any other id is a free section (for example `untested`).
- `[[S-H01|supported]]` cites a statement and states its verdict; `[[adams2020-C04]]` cites a claim (optionally
  `[[adams2020-C04|Supported]]`).
- `{field.claims}`, `{stratum.human_lung.datasets}`, `{S-H01.datasets}` are numbers filled from the store. Keys:
  field: claims, papers, datasets, statements, tested, supported; stratum: claims, papers, datasets, statements,
  tested, supported; statement: members, supporting, opposing, papers, tested, datasets, tests.

`oktopy store` (and `oktopy synthesis`, which only checks) reports as **errors**:
- a cited statement or claim that does not exist, or a placeholder that cannot be filled;
- a stated verdict that differs from the statement's (or claim's) verdict in the store;
- a bare number in the text (a digit that is not part of a word such as AT1, a placeholder or a citation): numbers
  come from the store;
- in a stratum or free section, a sentence with no citation (every sentence there states a finding).

and as **warnings**: statements no section cites, and a curated verdict that differs from the computed one.

The text may be drafted with help (`oktopy synthesis --draft` prints a skeleton with every statement in place), but it
is a file of the field, reviewed like the claims, and the check runs on every build.

## The atlas

With synthesis on, the atlas opens on **Summary**: the overview, then each stratum's text with its numbers and its
statements (by verdict), each linking to its claims and their tests. The consensus page lists the same statements
grouped by stratum.

## Mapping PD's consensus statements

PD's `claims/consensus_statements.tsv` (18 statements, CS01-CS18) maps one to one:

| PD column | Synthesis YAML |
|---|---|
| `id`, `statement`, `short` | `id`, `statement`, `short` |
| `supporting_claims`, `opposing_claims` (";"-separated) | `supporting`, `opposing` (lists) |
| `our_evidence` (figures of the joint analysis) | `note` |
| `verdict` | `verdict` + `verdict_reason` only where the computed verdict should be overridden: `established` (CS01-CS03, backed by neuropathology and PD's own pooled analyses); the qualified verdicts ("supported when pooled", "excitatory loss supported", "AGTR1 loss yes, selectivity no", "not supported as proportions") become `verdict_reason` text with the nearest rule verdict |

PD would set strata by region (`regions`: substantia nigra, striatum, cortex) or by evidence type, keep
`scripts/42_consensus.py` for the manuscript table, and add a `narrative.md` drawn from the manuscript's discussion.
AD has no statements yet. Neither is changed by this feature until they opt in.
