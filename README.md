# Young lineage-restricted plant genes and abiotic-stress induction

Code, specification, agent configuration, protocol and results of the study

> Samarina L. *Gene eligibility and reference sets shape estimates of age-dependent stress induction in
> angiosperms.* Manuscript submitted to New Phytologist. This repository state (tag `nph-submission-2026-12`)
> contains the code, input tables, results and figures of exactly that version.

Author: Lidiia Samarina, Universitat de Barcelona, Barcelona, Spain. ORCID [0000-0002-0500-1198](https://orcid.org/0000-0002-0500-1198).

## The study in brief

A secondary analysis of public RNA-seq experiments (ten studies, one per angiosperm family). Abiotic-stress induction
(log2 fold change ≥ 1, adjusted P ≤ 0.05) of lineage-restricted ("young", ≤ 70 Ma) genes is compared with that of
all ancient (≥ 430 Ma) genes and of ancient genes matched on control expression, coding length, GC content and
mappability, with one contrast per treatment level.

**Primary analysis of the manuscript** (testable genes: ≥ 10 reads in at least three control samples; 38 contrasts,
eight families; `results/eligibility_controls/`):

- Unmatched young-minus-ancient difference +0.46 percentage points (95% interval −3.30 to +4.21); matched difference
  −1.49 (−4.61 to +1.62); shift caused by matching −1.95 (−4.00 to +0.10), negative in five of eight families. No higher
  mean induction frequency of young genes was detected; equivalence is not claimed (the interval crosses ±5 points in
  five of eight leave-one-family-out analyses).
- Genes eligible only through reads in treated samples made up 19% of eligible and 44% of induced young genes, but 5%
  and 18% of ancient genes; within this group 30.6% of young and 37.7% of ancient genes met the induction criterion.

**Registered eligibility rule, reported alongside** (≥ 10 reads in any three samples, treated or control; 44 contrasts,
nine families; `results/per_level_contrasts/`, `results/matching_diagnostics/`): unmatched +5.07 (−1.62 to +11.77),
matched −1.48 (−4.50 to +1.54), shift −6.55 (−11.26 to −1.85). This rule admits genes silent in controls only when they
are induced; it is the source of the larger shift reported in earlier versions of this repository.

The endpoint, estimator, gates and cohort were fixed in a time-stamped protocol (`results/protocol/`, release in
`results/release/`). That protocol pooled treatment levels within studies and used the registered eligibility rule;
both were changed after the data had been analysed, so every analysis of the manuscript is exploratory. A replication
in four reserve studies is specified in advance in `results/reserve_validation/PLAN.md` (SHA-256 in `PLAN.sha256`).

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
| `results/per_level_contrasts/` | One contrast per treatment level: treatment levels from BioSample/GEO records (`source_records/`, `design/`), DESeq2 effects (`effects/`), matched and unmatched comparisons and stricter age sets (`results/`). See its README. |
| `results/matching_diagnostics/` | Decomposition of the matching shift, covariate-specific matching, independent control expression, continuous endpoint, age boundaries. See its README. |
| `results/relative_scale/` | Relative-scale, precision-weighted, age-resolution and attenuation analyses on pooled contrasts. |
| `results/eligibility_controls/` | **Primary analysis**: effects tables with control-sample eligibility, matched/unmatched estimates, diagnostics, gene populations, simulation of the eligibility rules, gate outcomes. See its README. |
| `results/review4/` | Alternative eligibility thresholds, leave-one-family-out, salt-only and baseline-expression analyses. See its README. |
| `results/reserve_validation/` | Pre-specified, hash-locked replication plan for the four reserve studies, with quantification and analysis scripts (not yet run). See its README. |
| `figures/` | All figures of the manuscript (Figs 1-4, S1-S8; PDF, PNG, TIFF) with source data and `make_figures.py`. |
| `supporting_information/` | Supporting Information Tables S1-S9 of the manuscript as tab-separated files. |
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
5. Analyses: primary analysis in `results/eligibility_controls/` (commands in its README); further analyses in
   `results/review4/`, `results/per_level_contrasts/`, `results/matching_diagnostics/` and `results/relative_scale/`.
6. Figures: `python figures/make_figures.py . figures` (Figs 1-4, S2 and S6-S8; Figs S1 and S3-S5 are from
   `results/tasks/11_figures/v3/figures/`). SHA-256 of every figure file: Supporting Information Table S4.

## Use of AI

Analyses were executed by Claude (Anthropic) agents under the deterministic controller and the author's direction;
the author made every protocol decision, approved the freeze and is accountable for the content. Details are in the
manuscript's Materials and Methods.
