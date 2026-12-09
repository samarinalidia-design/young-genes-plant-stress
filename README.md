# Young lineage-restricted plant genes and abiotic-stress induction

Code, specification, agent configuration, frozen protocol and results of the study

> Samarina L. *The association between gene age and abiotic stress induction in angiosperms depends on the choice
> of reference genes.* Manuscript in preparation for New Phytologist (revised, December 2026).

Author: Lidiia Samarina, Universitat de Barcelona, Barcelona, Spain. ORCID [0000-0002-0500-1198](https://orcid.org/0000-0002-0500-1198).

## The study in brief

A preregistered secondary analysis of public RNA-seq experiments. One endpoint — the standardized young-minus-ancient
risk difference (RD) of stress induction between lineage-restricted ("young") genes and ancient genes matched on
expression, CDS length, GC content and mappability — and an equivalence margin of ±0.05 were frozen before the
validation cohort was quantified, then applied once. Result: RD = −0.0226 (95% t-interval −0.0495 to 0.0043),
9 plant families, 22 contrasts, equivalent within the margin on the observed scale; replayed independently.

Post-freeze exploratory analyses (not pre-specified; they do not replace the registered result):

- `results/revision2/` — the frozen contrasts pooled time points, doses or genotypes in seven of nine families because
  the sample metadata were blank. With strata restored from the BioSample/GEO records and DESeq2 re-run, the matched
  difference was −1.48 points (−4.50 to +1.54). Before matching young genes were induced more often than ancient genes
  (+2.96 points frozen, +5.07 corrected); matching shifted the difference by −5.22 (−8.54 to −1.89) and −6.55
  (−11.26 to −1.85) points, negative in all nine families in both designs.
- `results/revision3/` — decomposition of the shift: it comes from the reference set (−5.92 of −6.55 points) and
  from control expression (matching without it: −0.37 points), and persists with control expression measured in
  independent control samples (−7.37 points).
- `results/revision/` — first-revision analyses (relative scale, random effects, age resolution, attenuation range).
  The relative young deficit reported there did not survive the corrected design.

## How the work was done

A deterministic Python controller (`ygstress/`) runs 16 tasks with 12 role-separated Claude agents
(`.claude/agents/`, `prompts/`, `config/roles.json`, `config/tasks.json`). Agents write job descriptions; the jobs run
in offline scientific containers (`environment/`) without network or credentials; archive retrievals go through
the controller and are logged with checksums. The protocol was frozen by the author before confirmation, and the
confirmatory estimate was computed once by the controller's reference estimator. The full specification (in
Russian) is `docs/TECHNICAL_SPEC_RU.md` (also `.docx`, and split by section in `docs/spec/`); the role–controller
interface is `docs/AGENT_INTERFACE.md`; the manuscript rules are `docs/manuscript_contract.md`; every design
decision is dated in `CHANGELOG_RU.md`. Setup and operation are described in `README_RU.md`.

## Repository layout

| Path | Content |
| --- | --- |
| `ygstress/` | Controller, budget ledger, archive broker, reference estimator (`analysis.py`), cohort freeze/confirmation (`cohorts.py`), submission checks (`publication.py`). |
| `science/` | Helper scripts used inside the scientific containers (reference estimator runners, manuscript renderer). |
| `config/`, `prompts/`, `.claude/` | Tasks, roles and models, report schema, role prompts, interactive agent definitions. |
| `environment/` | Dockerfiles and exact package locks of the containers. |
| `scripts/`, `tests/` | Setup/start scripts and 129 unit and pipeline tests (`python -m unittest discover -s tests`). |
| `docs/`, `templates/` | Specification, interfaces, manuscript contract, file templates. |
| `results/protocol/` | The protocol as frozen: `frozen_inputs/` (cohort and sample manifests, gene features and age classes, quantification consumer `scripts/quant_one.py`, effect derivation, independent estimator, pre-specified secondary analyses, `protocol.md`), `freeze.json`, sanitized approval record. |
| `results/release/` | The one-shot confirmation: `receipt.json`, `primary_result.json`, `contrast_estimates.tsv`, `independent_replay.json`. |
| `results/tasks/<task>/<version>/` | Accepted output of each stage (latest version): 00 literature gate, 00b search protocol, 01 archive catalog, 02 cohorts, 03 gene age, 04 discovery RNA-seq, 05 bias pilot, 05b hypotheses, 06 engineering, 07 audit, 08/08b protocol and freeze audit, 10 synthesis (all registered and sensitivity analyses), 11 figures (source data, scripts, images), 13 reviewer's fresh-container reproducibility replay. |
| `results/revision3/` | Third revision: decomposition of the matching shift, covariate variants, independent control expression, continuous endpoint, age boundaries, Fig. S2. See its README. |
| `results/revision2/` | Second revision: restored strata (`design/`, `source_records/`), re-derived DESeq2 effects (`effects/`), comparison before and after matching and stricter age sets (`results/`), Fig. 5 (`figures/`). See its README. |
| `results/revision/` | Post-freeze exploratory analyses added in revision (R1 relative scale, R2 random effects, R3 age resolution, R4 attenuation range): `exploratory_revision.py` and its outputs in `results/`. |
| `results/derived/` | Per-run quantification (206 validation runs; 51 discovery runs in 89 folders): `gene_counts.tsv.gz`, salmon metadata, fastp report, layout check, `vdb_validate.txt`, `receipt.json` naming the SRA run and consumer. |

Files larger than 5 MB and all per-run `gene_counts.tsv` are stored gzip-compressed (`gzip -n -9`);
`results/ORIGINAL_SHA256.txt` lists the SHA-256 of the uncompressed originals, which are the values recorded in the
receipts and the freeze (`gunzip -k file.gz && sha256sum -c`). Raw reads (NCBI SRA run accessions in the manifests)
and reference genomes, annotations and proteomes (accessions and checksums in `results/tasks/03_age/v7/age_evidence.json`)
are public and not redistributed. The manuscript itself is not part of this repository.

## Reproducing the results

1. Build the containers: `bash scripts/setup.sh`, `python scripts/build_images.py` (see `README_RU.md`).
2. Primary estimate: `python results/protocol/frozen_inputs/independent_primary.py` on the decompressed
   `results/protocol/frozen_inputs/effects.tsv`, or the reference estimator `ygstress/analysis.py`; compare with
   `results/release/primary_result.json` (SHA-256 6570ee65b963f4a277d2d436a1c6a560edcea8a3a52658908dad313bfab0d367).
3. From counts: `derive_effects.py` / `effects_from_counts.R` in `results/protocol/frozen_inputs/` with the per-run counts.
4. From raw reads: `results/protocol/frozen_inputs/scripts/quant_one.py` (SRA → fasterq-dump → fastp → salmon).
5. Figures: `results/tasks/11_figures/v3/figures/`.
6. Revision analyses: see `results/revision/README.md` `results/revision2/README.md` and `results/revision3/README.md`.

## Use of AI

Analyses were executed by Claude (Anthropic) agents under the deterministic controller and the author's direction;
the author made every protocol decision, approved the freeze and is accountable for the content. Details are in the
manuscript's Materials and Methods.
