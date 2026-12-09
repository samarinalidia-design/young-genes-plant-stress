# Manuscript contract

Write the final scientific Article in English only after real-data confirmation and registered analyses.

## Machine-checked structure of manuscript/article.md

`article.md` must contain exactly these second-level headings, spelled as below, each with
non-empty text. The controller counts words and checks completeness by them; do not rename them.

```
## Title and author information
## Summary
## Key words
## Introduction
## Materials and Methods
## Results
## Discussion
## Acknowledgements
## Competing interests
## Author contributions
## Data availability
## References
## Supporting Information
## Figure legends
```

They must appear once each, in exactly this order (New Phytologist research-paper order; figure legends after the
References and the brief Supporting Information legends).

Target journal: **New Phytologist**, Full Paper, traditional subscription route without any author charge
(owner's decision of 2026-12-09; the project previously targeted Nature Plants). The rules below come from the
journal's author guidelines as supplied by the owner on 2026-12-09; the controller checks those marked (checked).

- Title page: first line = the title alone, concise and informative, about 130 characters including spaces
  (checked: at most 140), ideally stating the key finding or framing the question; no statements of novelty or
  priority. Then the author list with full names and numbered affiliations, the author for correspondence with
  e-mail, ORCID iDs, then word counts of Introduction, Materials and Methods, Results and Discussion and their total,
  the numbers of figures (state which are in colour), tables and Supporting Information items.
- Summary (checked): at most 200 words, exactly four bullet points (`- `): (1) the research conducted incl. its
  rationale, (2) methods, (3) key results with the real values, (4) the main conclusion incl. key points of the
  discussion; usable stand-alone; no citations; avoid abbreviations; full Latin binomials at first mention.
- Key words (checked): 5-8 words or very short phrases in alphabetical order, separated by semicolons; words of
  the title can be among them. Rendered at the end of the Summary.
- Main text (checked): Introduction + Materials and Methods + Results + Discussion at most 7500 words (Full Papers
  are usually 6500-7500 words); the Discussion at most 30% of that total. Subsections inside Results and Materials
  and Methods use `###`; Discussion has none. Be concise.
- Materials and Methods must allow replication and state all statistical aspects: selection of material for
  inclusion/exclusion, replication (define biological/technical/statistical replicates), intended vs actual sample
  sizes, the precise data analysed, methods and rationale, software with versions and options; give the genus,
  species and authority of every species studied. Use "random" only for formal randomisation.
- AI use (checked): describe the use of Claude (models, roles, dates, human oversight) transparently and in detail
  in Materials and Methods (a subsection "Use of AI tools") and mention it in Acknowledgements; AI is never an author.
- Author contributions after Acknowledgements: design, performance, data analysis/interpretation, writing.
- Data availability: accession numbers/identifiers of all public data used, and where all data, materials and code
  integral to the paper are available for review, verification and replication (custom code included).
- References: Harvard style. In text (Porter, 2019), (Abraham & Elbaum, 2020), (Sinkkonen et al., 2021); several
  citations in date order, oldest first; a/b suffixes for identical citations. List alphabetical, up to 10 authors
  then "et al.", e.g. `Smith S, Rausher MD. 2011. Title. Molecular Biology and Evolution 28: 2799–2810.`; preprints
  `... 2018. Title. bioRxiv. doi: 10.1101/393009`; web documents `[WWW document] URL ... [accessed date]`.
  Unpublished material and internal project records are not listed: cite them as Supporting Information.
- Supporting Information: Datasets, Figures, Tables, Methods, Notes; cited in the text as Supporting Information
  Fig. S1, Table S1, Methods S1, Notes S1, Dataset S1, numbered in citation order by type; `## Supporting
  Information` gives one brief single-sentence legend per item; full legends inside supplement.md; no citations in
  SI if avoidable; data necessary for the central claims stay in the main text; SI is not used to shorten the paper.
- Display items: usually 6-8 figures and tables in total (checked: at most 8). Figures are referred to as Fig. 1a,
  Fig. 1a,b; panels labelled (a), (b) in bold lower case; legends: key information in the first sentence,
  self-contained, species and all abbreviations defined, error bars defined (SE, SD or CI). Colour-blind-safe
  palettes; colour is free of charge.
- Abbreviations: written in full at first mention in the Summary, main text and every legend; keep them few.
- Units: SI, products with spaces and negative indices (g m^-2^, m s^-1^).
- No TODO, TBD, PLACEHOLDER, `{{` or `[INSERT` anywhere.

The rendered DOCX/PDF drops the "Title and author information" heading, prints Key words as a labelled line
under the Summary and applies the manuscript layout (Times New Roman 12 pt, 1.5 spacing, A4, wide margins,
continuous line numbers, page numbers); this happens in a rendering copy, never in `article.md`.

## Numbers, figures, files

Every empirical number must link to a claim ID and source hash. `manuscript/claims_to_text.tsv`
(header in `templates/claims_to_text.template.tsv`) holds, for each claim used, the sentence that
states it, copied verbatim from `article.md`; every confirmatory claim of `analysis/claims.json`
needs at least one row. The controller searches for each sentence in the article.
Every panel needs raw source data, calculation script, SVG/PDF/PNG, caption, sample-size definition,
interval definition and SHA256 of each file.
The figure manifest `sha256` maps keys pdf, svg, png, source_data, script to their file hashes.
Keep confirmatory, descriptive and exploratory findings distinct. Negative and unevaluable registered analyses remain visible.
The confirmatory reading of the primary result is the decision category in `release/primary_result.json`; do not replace it by a more favourable wording.
If `release/receipt.json` lists amendments, Materials and Methods must describe each one (what was changed, why, when); the word "amendment" must appear there.
Report the controller's independent recomputation (`release/independent_replay.json`).
Do not infer fitness or adaptation from RNA induction. Do not assert that absence of homology proves de novo birth.
Do not quote the unverified 87% claim as established evidence.

## People and declarations

Read `/inputs/author_info.json` and copy every author fact exactly as given there; never invent, infer or complete one.
By the owner's decision of 2026-12-09, missing author facts (affiliation, ORCID, corresponding e-mail, funding,
competing interests, contributions, data-release authorization) do not stop the writing: write and render the full
manuscript and put a visible placeholder `[TO BE SUPPLIED BY THE AUTHOR: <fact>]` where each missing fact belongs.
List every placeholder in `manuscript/missing_author_facts.json` (`{"missing": [{"fact": ..., "files": [...]}]}`).
The check `author_facts_verified` then means: every author fact in the manuscript equals `/inputs/author_info.json`,
none is invented, and every missing one is a listed placeholder. Final readiness stays blocked by the controller
until the owner confirms the facts (`author_facts_confirmed`); the task is then reopened to replace the placeholders.
The reviewer treats these placeholders as the owner's pending input, not as a reason to request a revision, and does
not count them against the scientific judgement.
Document AI use in Materials and Methods and Acknowledgements. Do not list models as authors.

## Supporting files

Required: `manuscript/article.docx`, `article.pdf`, `supplement.md` (the Supporting Information, one file),
`supplement.pdf`, `cover_letter.md`, `submission_checklist.md`, `claims_to_text.tsv` and the verified bibliography.
`cover_letter.md` answers, at most 50 words each, the journal's three questions: What hypotheses or questions does
this work address? How does this work advance our current understanding of plant science? Why is this work important
and timely? It says no presubmission enquiry was made, does not invent co-author consent, conflicts or suggested
reviewers, and justifies the length if the main text exceeds 7500 words (it must not here).
New Phytologist has no Nature-style Reporting Summary. `submission_checklist.md` goes through the guidelines item by
item (title, author list and ORCID, correspondence e-mail, word counts, Summary, key words, headings and order,
Discussion share, statistics reporting, AI disclosure, data availability, references, figures, tables, Supporting
Information, abbreviations, layout) and states truthfully how each is met. Nothing is invented.

Render with `/reference/science/render_submission.py`: copy it into `/work` with copy_files and run it as a python job
(`args: ["manuscript/article.md", "--output-dir", "manuscript", "--journal-style"]`). With `--journal-style` the rendered copy has no
title-page heading and shows the key words under the Summary; `article.md` keeps the checked headings.
Render the supplement the same way without `--journal-style`.
Convert each page to PNG with pdftoppm and inspect every page with Read, recording the checks. No text overflow, missing equations or clipped axes.

The project does not submit manuscripts, publish code repositories or purchase services.
