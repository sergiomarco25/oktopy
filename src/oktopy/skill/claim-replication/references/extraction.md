# Claim extraction brief

How to turn a paper into `claims/<paper_id>.yaml`. Fields and vocabularies: `config/schema.toml`; format:
`claims/SCHEMA.md`; example: `claims/example2024.yaml`. Give this brief, the schema and one finished paper file to each
extraction agent (two papers per agent works well).

## 1. Get the full text
- PMC full text: Europe PMC `https://www.ebi.ac.uk/europepmc/webservices/rest/<PMCID>/fullTextXML`. For NIH author
  manuscripts outside the open-access subset it fails; NCBI `efetch.fcgi?db=pmc&id=<number>` or the PMC OAI-PMH service
  return the same JATS XML. PMCIDs from PMIDs: the NCBI ID converter.
- Read the abstract, every Results section, figure legends and the Methods (groups, unit of analysis, statistics).
- If only the abstract is available (paywalled, not in PMC), extract from it, say so in `location` and `notes`, and do
  not invent figure panels or statistics.

## 2. What is a claim
- One conclusion the authors draw from their own data, specific enough to test in another dataset: a group
  difference, an association, a subpopulation and its markers, a gene's change in a cell type, a pathway's change, a
  relation to pathology or clinical measures. Results of re-analysed public data count, marked in `notes`.
- One claim per testable statement. Split "X is up in cell type A and down in cell type B" into two claims. Merge
  restatements of the same result (abstract, Results, Discussion) into one claim, citing the main location.
- Not claims: background from other studies, methods, speculation in the Discussion, technical validations without a
  biological conclusion.
- Cover every headline and main conclusion; add secondary ones when they are testable. Typical yield: 20-35 per paper.

## 3. Fields
| field | rule |
|---|---|
| `id` | `<paper_id>-C<nn>`, in order of appearance |
| `statement` | the conclusion in your own words, one sentence, self-contained (cell type, region, groups, direction) |
| `quote` | the authors' words supporting it, verbatim, at most 15 words |
| `location` | figure and panel, or section ("Fig. 3b; Results 'Immune cell states'") |
| `centrality` | headline (abstract or title) / main (Results heading or main figure) / secondary |
| `modality`, `region`, `cell_type` | from the vocabularies; regions as the paper defines them (see 4) |
| `cell_state` | the authors' subpopulation or signature name, as written ("Mic.12", "a1; a6"), or empty |
| `claim_type` | composition, de_gene, de_pathway, state_existence, state_enrichment, pathology_association, clinical_association, trajectory, genetic_enrichment, chromatin, spatial_colocalisation, communication, other |
| `direction` | up / down / enriched / depleted / exists / associated_pos / associated_neg / NA; relative to the case group of `comparison` (see 5) |
| `comparison` | the groups or variable in the authors' terms: "case vs control", "stage 6 vs stage 0", "along a clinical score", "within cases" |
| `genes` | genes the claim names, as written |
| `gene_source` | where the full gene list is ("Supplementary Table 2, sheet DEGs", "authors' GitHub, gpath results"), or "text" |
| `reported_stat` | effect, statistic, p or FDR and n, as reported |
| `unit_of_analysis` | what the authors treated as independent: cells, donors, samples, ROIs |
| `method` | the authors' test |
| `testable_with` | rna / atac / spatial / metadata / not_testable |
| `test_template` | see 6 |
| `requires` | metadata the test needs beyond diagnosis (stage, genotype, sex, clinical scores) |
| `notes` | caveats: cell-level statistics, small n, re-analysed data, ambiguity, abstract only |

## 4. Regions
Use the project's region codes. Map the paper's description carefully and note the original wording in `notes`
when the mapping is not exact (for example, Brodmann area 10 is frontopolar cortex, not dorsolateral prefrontal cortex). When in doubt, ask and
record the decision in the project's region glossary.

## 5. Direction and orientation
- The direction is relative to the case group of the comparison as the authors state it ("higher in cases" -> up for
  "case vs control").
- Associations: associated_pos / associated_neg with the variable as written. Write the variable so its sign is
  unambiguous: "along functional decline" and "along a function score" have opposite signs. Say which in `comparison`.
- Trajectories, pseudotime and modelled programmes: name the trajectory or score ("along the authors' disease
  trajectory", "along their pathology score"); the contexts step decides whether any dataset has a matching contrast.
- **No-difference claims** ("do not differ", "unchanged", "no subpopulation changes"): direction NA, and write the
  absence explicitly in the statement so the null pattern catches it; mention it in `notes`.

## 6. Test template by claim type
| claim | template | needs |
|---|---|---|
| a cell type's share changes | composition_donor | cell classes in the data |
| a subpopulation's share changes | composition_donor with `cell_state` | the state's markers (gene_source) |
| gene(s) change in a cell type | de_pseudobulk | the genes |
| a pathway / gene set changes | geneset_shift | member genes (gene_source); a pathway name alone is not enough, unless the project maps it to a named set (`claims/geneset_claims.tsv`, `oktopy genesets suggest`) |
| a subpopulation exists / has markers | state_signature | markers |
| a state or score tracks pathology or clinical measures | pathology_correlation | the stage or measure in the data |
| genetic risk enriched in a cell type | genetic_enrichment | the field's genetic test |
| trajectory, chromatin, spatial, communication | trajectory / chromatin_da / spatial_neighbourhood / communication_liana | matching data. `chromatin_da`, `spatial_neighbourhood` and `trajectory` have no engine test: the claim stays not testable unless a curated design (`claims/design_tests.tsv`) covers it. `communication_liana` has a ligand-receptor test with `[tests] communication`; name the pairs or pathways in the statement |
| nothing in expression data could test it | not_testable | reason in `notes` |

## 7. Per paper, besides the claims
- A row in `inventory/papers.tsv` (pmid, doi, regions, modality, n cases / controls, nuclei, accession, data access,
  author labels available, cohort, `reuses_data_of`).
- A short note in `claims/notes/<paper_id>.md`: what was read, what was left out and why, where the supplementary
  tables are and what they hold (this feeds the signature step).

## 8. Checks before merging
- Every quote <= 15 words and found verbatim in the text; every location exists.
- No claim without comparison, direction and template; no-difference claims phrased explicitly.
- `oktopy merge` passes; `validation.tsv` lists no errors; ids unique and consecutive.
- Every experiment record passes the same checks (`pytest tests`, `test_experiments_follow_the_rules`).
- Every marker record passes its checks (`test_markers_follow_the_rules`) and `oktopy markers quotes` finds every
  marker quote in the full text (section 10).

## 9. Experiments: the authors' checks of their own claims
Read Results, every figure legend panel by panel, Methods and the supplementary figures for experiments that check a
sequencing claim with another method: in situ hybridisation (RNAscope, smFISH), immunostaining (IHC, IF),
RT-qPCR, western blot, cell or animal models. Each becomes one record in `claims/experiments/<paper_id>.yaml`
(fields: `claims/SCHEMA.md`, "Experiments"), never a claim.

- Link it (`claims`) to the sequencing claim(s) of the same paper that it checks. Check the link against the full
  text: an experiment on the share of marker-positive cells checks a composition claim or, if the authors say so, a
  gene-expression claim, but it cannot tell lower expression from fewer cells; say so in `notes`.
- `quote`: at most 40 words, verbatim, checked by script against the full text.
- `figure`: the panel, and `figure_url`: the DOI or the PMC figure page. Never download, commit or embed a figure:
  most papers are not CC BY, and the store is.
- `targets` and `counterstain` as gene symbols; map protein and antibody names through
  `claims/vocab/target_aliases.tsv` and add rows there.
- Donors per group (`n_case`, `n_ref`) and what the test treated as independent (`unit_of_analysis`); legends often
  give cells per group, which is not the donor count. `unclear` when the paper does not say.
- `result` from the reported statistic. Where direction or significance is only visible in the plot, look at the
  panel and say in `notes` that the value was read from the figure.
- A comparison other than the claim's (another stage bin, a subset of cases) is allowed for `confirms` and
  `direction_only` only with a note starting "Comparison differs:".
- An experiment that checks the marker itself (e.g. that an antibody labels the cell type) is a `marker_check` on
  the records that use the marker, not a record of its own.
- Ask the user, listing the cases together, when no claim of the paper fits, when legend and text disagree, when
  significance or the unit tested is unclear, or when a link would need a claim of another paper.
- An experiment already stored as a claim (an imaging-only claim, or an experiment inside a claim's `method`) is
  converted: the record keeps the old claim id in `former_claim_id`, the claim is removed (or reduced to its
  sequencing part), and `[experiment] claim_modalities` lists the modality so the checks catch the next one.
- Only when the user decides that such a claim is a conclusion of the paper that no sequencing claim states, it stays
  a claim: write the reason in its `kept_as_claim` field and add a record of the experiment that links to it.

## 10. Markers: the genes a paper used to identify its cell types
Each paper also gets `claims/markers/<paper_id>.yaml`: the marker genes its text says it used to identify each cell
class and subclass (fields: `claims/SCHEMA.md`, "Markers"). A paper whose data the project uses but whose claims were
not extracted (a dataset's source paper) gets the same file and a row in `inventory/papers.tsv` with no claim file.
Marker records are shown in the atlas, never rated.

1. Take the full text as for the claims: `oktopy markers fetch <paper>` writes the PMC JATS XML (NCBI efetch
   `db=pmc`; Europe PMC `fullTextXML` fails for author manuscripts) to `raw/fulltext/<paper>.xml`, outside git. For a
   preprint outside PMC, save the server's JATS XML or text there under the same name.
2. Read the first Results section and the Methods (the clustering, annotation and subclustering paragraphs). Also read
   the subclustering paragraphs of later Results sections, where subclasses are introduced.
3. Write one record per class and per subclass that the text names together with genes:
   - the genes exactly as listed, in the paper's order, with protein and old gene names mapped to symbols through
     `claims/vocab/target_aliases.tsv` (add rows there; mouse symbols in mouse case);
   - `class`: the harmonised class (`config/harmonise.toml cell_classes`);
   - `datasets`: the project's datasets whose labels come from this annotation; empty when the data are not in the
     project;
   - `data_label`: the label as the dataset's `author_cell_type` spells it, when it differs from the paper's; look
     it up in `annotation.labels` of `results/celltypes/<dataset>.json`;
   - `descriptor`: only when the paper gives the subclass a descriptive name ("homeostatic", "disease-associated");
     add the term and its normalised descriptor to `claims/vocab/subclass_descriptors.tsv`;
   - `quote`: verbatim, at most 40 words, and `location` ("Results, first section, para. 2", "Methods, Cell type
     annotation").
4. Check every quote by script: `oktopy markers quotes <paper>` finds each one in `raw/fulltext/`.
5. Do not infer markers the text does not state. Do not take genes from figures, dot plots or supplementary tables,
   even when the text points to them.

Ask the user, listing the cases together, when a paper names its cell types but no marker genes in the text (record
nothing for it), when a paper's class label does not map to one harmonised class, when a subclass's genes are only
described as "higher" or "enriched" so that it is unclear whether they defined the subclass, and when a dataset's
source paper cannot be identified from its accession.
