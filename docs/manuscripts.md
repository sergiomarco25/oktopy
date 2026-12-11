# Annotated papers

`oktopy manuscripts` gives every paper of a project a reading page: the paper's own text with each sentence a claim
was taken from highlighted, coloured by how the claim fared when re-tested, and a note beside it.

```
oktopy manuscripts --fetch          # licences (Europe PMC) and the openly licensed full texts -> <work>/raw/manuscripts/
oktopy manuscripts                  # reports/papers/<paper>.html and reports/papers/index.html
oktopy atlas                        # the page carries the papers (#papers) when raw/manuscripts/ exists
oktopy manuscripts --public --db RELEASE_STORE --out docs/papers   # for a public release, before the public atlas
```

## What a page shows

- The text (abstract, sections, figure legends; references to the bibliography, tables and equations removed).
- Highlighted sentences: the sentence the claim's quote comes from, in the colour of the claim's verdict (green
  supported, amber partly supported, grey inconclusive or no effect, red contradicted, light grey untested), with a
  tag per claim. A sentence can hold several claims.
- Beside it, a note per claim: verdict and certainty, one square per dataset test coloured by outcome (the other
  species' tests after a divider, as context), how often it reproduced, the result per species or model when
  `[groups]` is set, its consensus statements, and a link to its evidence in the atlas.
- Related sentences (dotted underline): elsewhere in the paper, sentences naming the claim's genes together with its
  cell type.
- A minimap of the claims down the page, a switch for headline claims only, and the claims that could not be placed.

## Licences

The full text is shown only when the paper's licence allows adapted copies to be shared: CC BY, CC BY-SA, CC BY-NC,
CC BY-NC-SA and CC0. The page names the licence and the authors and says what was changed. Papers that are not open
access, carry no licence, or forbid derivatives (-ND) get a notes page instead: each claim with its short quote (at
most 15 words, as extracted), its location in the paper, and a link to the publisher's article. `--fetch` writes
`index.tsv` (paper, PMCID, licence, whether the full text was fetched) and `SOURCE.txt` next to the texts.

## How claims are placed

The claim's quote is searched among the paper's sentences after normalising case, punctuation and dashes; if it is
not found exactly, the sentence holding at least 75 % of the quote's words is used. When the quote occurs more than
once, the occurrence in the section the claim's location names (abstract, results, discussion, figure legend) is the
main one. In the lung fibrosis project 291 of the 292 claims of the nine openly licensed papers were placed.

## Inside the page

With `raw/manuscripts/index.tsv` present, `oktopy atlas` builds the same reading view into the page itself:
`#papers` lists the papers, `#paper/<id>` shows one and `#paper/<id>/<claim>` scrolls to a claim's sentence. Claim
pages link there. The public page carries only the papers not listed in `[release] private_papers`, and full text only
where the licence allows adapted copies, as for the standalone pages.

