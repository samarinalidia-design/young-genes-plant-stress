# Agent interface

What the controller expects from a role and what it checks. Everything here is enforced by code;
a file in another shape is rejected and the call is spent.

## 1. One call

- Tools: Read, Write, Edit, Glob, Grep. No shell, web or nested agents.
- `/work` writable, kept between your calls on this task. `/inputs` accepted dependencies
  (`/inputs/index.json` lists them). `/reference` documentation, templates, reference code,
  `runtime/limits.json` (limits, allowed hosts), `runtime/tools.json` (programs installed in the
  scientific image, present after the preflight), `runtime/user_supplied.json` (files the user
  placed locally). `/previous` your earlier version of this task, if there was one.
- The task message is JSON: `task` (id, outputs, required_checks, instruction), `spec_sections`
  (files to read), `inputs`, `feedback` (errors or your own previous summary), `call`
  (`number`, `of`, `max_turns`).
- `feedback` keys: `error` (what the controller rejected in your last call), `your_previous_summary`,
  `calls_left`, `previous_version`, and `revision_request` when the task was sent back by a later
  role or by the project operator (`requested_by`, `requests[].reason`). Resolve every request in it
  before you report `complete`.
- You cannot run anything during a call. Scripts and requests listed in `report.json` are executed
  after the call ends; results arrive in the next call in `/work/execution_receipts.json`
  (all calls so far) and in `feedback`.
- Typical rhythm: call 1 requests evidence and writes scripts (`needs_work`); call 2 reads the
  results and refines; the last call checks the outputs it has read and reports `complete`.

## 2. report.json

Schema: `/reference/config/report.schema.json`. Full example: `templates/report.complete.example.json`.

```json
{"status": "needs_work", "summary": "<=1200 characters, facts only",
 "checks": [{"name": "full_effect_tables", "passed": true, "artifact": "qc/universe_check.json"}],
 "code_files": ["scripts/derive.py"],
 "copy_files": [{"input": "03_age/features.tsv", "output": "features.tsv"}],
 "evidence_requests": [], "compute_jobs": [], "revision_requests": [], "blocker": null}
```

- `status`: `needs_work` (continue in the next call), `complete` (accept now), `blocked` (a person
  must act; put the reason in `blocker`; no further calls are made).
- All nine keys are required. No other keys.
- Paths are relative to `/work` (`a/b.tsv`); `/work/a/b.tsv` is accepted too. `copy_files.input`
  is relative to `/inputs` (`03_age/features.tsv`) or starts with `/previous/` or `/reference/`.
  Copies are made first, before the evidence requests and jobs of the same call.
- `checks`: with `complete`, every name in `task.required_checks` must be present with
  `passed: true` and an `artifact` that exists, is non-empty and that you have read.
- Accepted and stored: `task.outputs`, `code_files`, every check artifact, `report.json`,
  `execution_receipts.json`. Anything else in `/work` is not passed on to later tasks.
- `revision_requests`: `[{"task_id": "05_bias_pilot", "reason": "exact defect"}]`, earlier tasks of
  the same phase only; after the freeze only `11_figures` and `12_article`. The named task and
  everything after it are redone, so bundle defects. Cycles are few.

## 3. Evidence requests

Every request needs `kind`, `reason` (one of the allowed reasons) and `selection_rationale`.
Limits per call and allowed hosts: `/reference/runtime/limits.json`. All kinds:

| kind | fields | returns |
| --- | --- | --- |
| `ncbi_search` | `db` (sra, gds, pubmed, assembly, bioproject, biosample), `query`, `retmax` <=500, `retstart` | esearch JSON |
| `ncbi_summary` | `db`, `ids` (numeric UIDs from a search, <=500) | esummary JSON |
| `ncbi_sra_xml` | `db: "sra"`, `ids` | SRA experiment XML |
| `ena_runs` | `accession` (SRR/SRX/SRP/PRJNA..., ERR..., DRR...), optional `extra_fields` | TSV with run, layout, FASTQ URLs, MD5, bytes |
| `europepmc_search` | `query`, `page_size` <=100 | JSON |
| `europepmc_fulltext` | `pmcid` (PMC123...) | full-text XML, open-access only |
| `doi_metadata` | `doi` | Crossref JSON |
| `download` | `url` (https, allowed host), `asset_type`, optional `expected_md5`, `expected_sha256`, `max_bytes`; `source_study_id` for expression | the file |
| `local_file` | `name` (from `runtime/user_supplied.json`), `asset_type`; `source_study_id` for expression | the file |

`asset_type` decides where a file is stored and who may see it:

- `article`, `journal_policy`, `supplement`, `reporting_form` -> group `metadata`. Files up to the
  visible-size limit are also copied to `/work/incoming/` (`metadata_file` in the receipt).
- `genome`, `annotation`, `proteome`, `reference` -> group `reference`.
- `rna_fastq`, `expression_matrix`, `raw_counts` -> the cohort of `source_study_id` in the accepted
  cohort manifest: `discovery` or `validation`. Validation is not mounted anywhere before the
  freeze. Reserve studies cannot be downloaded. After the freeze new expression goes to
  `exploratory`.
- A non-expression download whose URL contains an accession of a validation or reserve study is
  refused before the freeze. Use the metadata kinds for such studies.

Each receipt has `dataset_path` (`/datasets/<group>/objects/<sha256 of the request><suffix>`),
`sha256`, `bytes`, `cache_hit`. Identical requests are served from the cache.
A request whose archive transfer failed (interrupted transfer, HTTP error, connection failure) has a
receipt with `error` and no `dataset_path`; the other requests of the call and your compute jobs still
run. Repeat only the failed requests in a later call; successful ones are cached.
FASTQ: one `download` per file with `expected_md5` from `ena_runs`.

`protocol_harvest` (only before the freeze, after 00b_search_protocol is accepted): one request makes the
controller run every `ncbi_search` query of the accepted search protocol with paging (up to 1000 records per
query) and resolve the hits (`ncbi_sra_xml` for db=sra, `ncbi_summary` otherwise). It returns one receipt whose
object is an index: per query the count, retrieved IDs, truncation, the `dataset_path` of every page and
resolution object, and the failed requests. Parse the objects with a compute job; repeat only failed requests.

`stream_quant` (raw reads that are too large to keep: FASTQ of discovery studies before the freeze, of
validation studies only inside `validation_downloads.json`): the controller processes one unit (normally one
sequencing run) at a time: it downloads the unit's files (with resumption across interruptions and
`expected_md5` verification), runs your consumer script on that unit only, stores the declared outputs and
deletes the raw files. At most the current and the next unit are on disk. Prefer published raw counts first
(see the task instruction); stream FASTQ only where no usable full count matrix exists.

```json
{"kind": "stream_quant", "reason": "technical_failure", "selection_rationale": "locked discovery runs",
 "consumer": {"runtime": "python", "script": "scripts/quant_one.py",
              "args": ["--manifest", "{manifest}", "--index", "/work/index/sp", "--out", "/work/quant/{unit}"],
              "outputs": ["quant/{unit}/quant.sf", "quant/{unit}/fastp.json"], "timeout_seconds": 7200},
 "units": [{"unit": "SRR123", "downloads": [{"kind": "download", "url": "https://ftp.sra.ebi.ac.uk/...",
            "asset_type": "rna_fastq", "source_study_id": "...", "expected_md5": "...", "expected_bytes": 123,
            "reason": "technical_failure", "selection_rationale": "..."}]}]}
```

- Source of SRA runs: the NCBI SRA open-data mirror `https://sra-pub-run-odp.s3.amazonaws.com/sra/<RUN>/<RUN>`
  (one `.sra` object per run; give `expected_bytes` from the archive metadata) is about ten times faster on this
  computer than ENA FASTQ and is preferred; use ENA `fastq_ftp` files with `expected_md5` where the mirror lacks a
  run. The consumer of an SRA object runs `vdb-validate` on it first (the object carries internal checksums; there
  is no upstream MD5) and streams reads with `fasterq-dump <object> --stdout --split-spot --skip-technical -t
  $TMPDIR -e $YG_CPUS` into `fastp --stdin` (`--interleaved_in` for paired runs). fastp writes the trimmed reads
  of this one run as gzip files (`-z 1`) under `$TMPDIR`; salmon reads them and the consumer deletes them before it
  exits, so only one run's compressed reads exist at a time and nothing uncompressed is written. Do not connect fastp
  and salmon through named pipes: salmon reads the two mates in alternating large blocks, fastp writes them from one
  thread, and the pair deadlocks (observed on a real run in 2026-12).
- Read layout of an SRA object offline: `fasterq-dump -N/-X` and `fastq-dump` row probes need the network
  (they fail with 'Failed to call external services' in the container). Use
  `vdb-dump <object> -R 1-1000 -C READ_LEN,READ_TYPE` and count the reads per spot whose READ_TYPE is
  biological and READ_LEN above 0 (a second read of length 0 typed technical means single-end). The archived
  library layout is in the SRA XML (`ncbi_sra_xml`, LIBRARY_LAYOUT), not among the `ena_runs` extra fields.
- `fastp --stdin` turns adapter auto-detection off. Give adapters explicitly: for single-end
  `--adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA` (Illumina TruSeq read 1), for paired-end
  `--interleaved_in --detect_adapter_for_pe` (overlap analysis) plus `--adapter_sequence` and
  `--adapter_sequence_r2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT`; record the choice in fastp.json and the protocol.
- Placeholders in `args` and `outputs`: `{unit}`, `{manifest}` (a JSON file `/work/.stream/<unit>.json`
  with `files`, the `/datasets/...` paths of the unit's raw files in the order of `downloads`, and
  `sources` with URL, MD5, SHA256 and bytes), `{files}` (the same paths joined by commas). Every output
  path must contain `{unit}`. Give `expected_bytes` (from `ena_runs`) so free space is checked in advance.
- The consumer runs like a compute job (same container, limits and mounts, no network). Build the index and
  test the consumer on one unit with an ordinary compute job first. Read reads directly from the gzip files
  and pipe trimming into quantification; do not write trimmed copies of the reads.
- Outputs are stored under `/datasets/<group>/derived/<key>/files/<output path>` with `receipt.json`
  (unit, script SHA256, args, output SHA256, raw sources); they also stay in `/work`. They appear in
  `dataset_manifest.json` with `kind: "stream_quant"`. The key covers the consumer script content, its args
  and outputs and the download requests: a repeated request, also in a later version of the task, reuses
  finished units, and any change of the script recomputes all units (and downloads them again) — keep the
  consumer script stable once the bulk run has started.
- Raw receipts of consumed files keep `payload_released: true`; the file itself is gone but can be fetched
  again with the same request.
- The receipt of the request lists each unit with `status` processed, reused, download_incomplete
  (partial data kept; repeat the request), download_failed or consumer_failed. After a consumer failure
  later units are not started and the raw files stay cached, so a fixed script does not download again.
- A disk, Docker or complete network outage stops the controller without using a call of the task; the
  same report is executed again after the repair.

## 4. Compute jobs

```json
{"runtime": "python", "script": "scripts/parse.py", "args": ["--out", "/work/summary.json"],
 "outputs": ["summary.json"], "timeout_seconds": 1800}
```

- `runtime`: `python`, `r` or `snakemake`. One script per job, arguments as strings. External
  programs are started from the script.
- Container: no network, no API key, read-only system, non-root. Mounts: `/work` (rw), `/inputs`,
  `/reference`, `/previous`, `/datasets/metadata`, `/datasets/reference`, `/datasets/discovery`;
  `/datasets/validation` and `/datasets/exploratory` only after the freeze.
- Environment: `YG_CPUS`, `YG_MEMORY`, `TMPDIR=/work/.scratch` (emptied after each job; point tools
  that need temporary space there, `/tmp` is small and in memory), `PYTHONPATH=/reference`.
- Python 3.12 with numpy 2.5, pandas 3.0 (copy-on-write is always on; text columns have the `str`
  dtype, so read identifiers with `dtype=str, keep_default_na=False`), scipy 1.18, matplotlib 3.11.
  R 4.4 with DESeq2. Command-line programs: `/reference/runtime/tools.json`.
- DIAMOND under the 8 GB container limit: memory grows with the block size, so for large panel databases
  pass `-b 1 -c 4` (or smaller `-b`). At the default block size a `--sensitive` blastp against the plant panel
  used about 7 GB, hit the memory limit continuously and ran on about one CPU instead of four.
- GenMap 1.3.0 (checked): `genmap map -O <path>` treats `<path>` as a file-name prefix unless it ends
  with `/`; the output switch sets the extension (`-b` gives `<path>.bed`, `-bg` gives `<path>.bedgraph`,
  `-t` gives `<path>.txt`). With an existing directory ending in `/` the file is
  `<dir>/<fasta-name>.genmap.bedgraph`. Use `-bg` for per-position values and check that the expected file
  exists before indexing the next genome; pass `-T $YG_CPUS` to `map`.
- `/work/dataset_manifest.json` is rewritten before every job: one entry per visible object with
  `dataset_path`, `storage_group`, `sha256`, `bytes`, `kind` and the original `request`
  (including `source_study_id`, `asset_type`, `url`). Scripts locate data through it.
- A job that exits non-zero or misses a declared output fails the call; the end of its stderr comes
  back in `feedback`. Print compact diagnostics to stderr.
- Jobs of one call run in the listed order. Default time limit 3600 s; see `limits.json` for the cap.
- A job script must be inside `/work`. To run a supplied script, copy it in the same report:
  `{"input": "/reference/science/effects_from_counts.R", "output": "scripts/effects_from_counts.R"}`
  (runtime `r`; arguments are described at the top of the file), or
  `/reference/science/render_submission.py` (runtime `python`, args
  `["manuscript/article.md", "--output-dir", "manuscript", "--journal-style"]`, which writes
  `article.docx` and `article.pdf` next to the Markdown file; the working directory of a job is `/work`).

## 5. Tables

- `cohort_manifest.tsv`: header of `templates/cohort_manifest.template.tsv`. One row per run.
  `cohort` is discovery, validation or reserve. A `study_id`, an `experiment_cluster` or a
  `control_group` never spans two cohorts. `study_accessions` is required (semicolon separated).
  `duplicate_of` must be empty in accepted rows.
- `features.tsv`: header of `templates/features.template.tsv`, one row per gene of the whole genomic
  universe. `age_class` is young, ancient, intermediate or unresolved. `include_primary` is 0 or 1;
  rows with 1 need positive `cds_length` and `gc`, `mappability` in [0, 1].
- Effect tables (`discovery_effects.tsv`, the derived validation table): header of
  `templates/effects.template.tsv`; for every species/contrast one row for every gene of that
  species in `features.tsv`; rows of one species/contrast are contiguous; `eligible` is 0 or 1;
  eligible rows need finite `log2fc`, `lfc_se`, `padj` in [0, 1] and `control_mean` >= 0; one
  `study_id`, `experiment_cluster`, `stress`, `taxonomic_family` per contrast. `NA` is written as `NA`.

## 6. The registered analysis

The confirmatory estimator is `/reference/ygstress/analysis.py` and cannot be replaced:
per contrast, young and ancient eligible primary genes are matched in the cells of
`matching_cuts` (log10(1+control_mean), log10(cds_length), gc, mappability; outer intervals are
open-ended); the endpoint is the induction risk difference (`log2fc >= induction_log2fc` and
`padj <= fdr`), standardized to the young genes; contrasts are averaged within experiment cluster,
clusters within species, species within plant family; the estimate is the mean of family means with
a Student t interval on them. `primary_result.json` carries `decision.category`, computed from the
interval and `minimum_relevant_risk_difference`; that category is the only confirmatory reading.

- `contract.proposed.json`: start from `templates/contract.example.json`; every key there is
  required. `effects` names the table the derivation will write after the freeze; never create or
  list that file.
- `derive_effects.py` must take `--group discovery|validation`, read `/work/dataset_manifest.json`,
  select objects by `request.source_study_id` and `request.asset_type`, and write the table named
  in the contract. Validation objects do not exist before the freeze, so nothing may depend on
  their file names.
- `derivation_job.json` (`templates/derivation_job.example.json`): `runtime`, `script`, `args`
  (validation), `rehearsal_args` (same script on discovery), `outputs` (must contain the effect
  table), `timeout_seconds`.
- The derivation and `independent_primary.py` run with `/work` = a copy of the frozen files and
  `/inputs` = the same frozen files, read-only, plus `/work/contract.json` (the locked contract),
  in the rehearsal exactly as after the freeze. The folders of earlier tasks are not mounted then:
  every file these scripts need must be among your outputs or `code_files` and be addressed in `/work`.
- `validation_downloads.json`: a list of `download`/`local_file` requests or `stream_quant` entries
  (section 3; the consumer script must be among the frozen code files, and the frozen derivation reads the
  per-unit outputs from `/datasets/validation/derived/` through `dataset_manifest.json`), expression asset types
  only, each with the `source_study_id` of a validation study.
- `independent_primary.py`, your own code, no `ygstress` import, fixed command line:
  `--features F --effects E --contract C --out O`; it writes `{"estimate": <number or null>}` to O.
- When `08_protocol` reports complete, the controller copies the files to be frozen, runs
  `derivation_job` with `rehearsal_args`, validates the table, runs the reference estimator with
  your contract (without the validation manifest) and compares `independent_primary.py`
  (tolerance `replay_tolerance`, default 1e-9). Any failure is returned as an error. The record is
  stored as `rehearsal.json`.
- After a person approves, the controller freezes, downloads validation, runs `derivation_job`,
  validates the structure of the table, reserves the single analysis and runs it.

## 7. Small JSON files

Templates in `/reference/templates`: `novelty_gate.example.json` (`status` PROCEED or STOP),
`search_protocol.example.json`, `freeze_audit.example.json` (`status` APPROVE or REVISE),
`claims.example.json`, `figures_manifest.example.json`, `replay.example.json`,
`journal_fit.example.json` (`status` SUBMISSION_READY, REVISION_REQUIRED or BELOW_TARGET_EVIDENCE;
`journal` "New Phytologist"; `publication_route` "subscription").

- `analysis/claims.json`: a list. Each claim has `claim_id`, `source_path` (relative to the final
  package: `release/...`, `analysis/...`), `source_sha256`, `estimate`, `analysis_status`
  (confirmatory, exploratory, descriptive), `limitations`, and either `selector` (keys into a JSON
  source) or `row_selector` plus `field` (exactly one row of a TSV/CSV source). The value found
  must equal `estimate` within `rounding_tolerance` (default 1e-8).
- `figures/manifest.json`: a list of one to six items with `pdf`, `svg`, `png`, `source_data`,
  `script` (paths from the package root, all under `figures/`), `sha256` with the same five keys,
  `caption`, `n_definition`, `data_kind: "real"`, `visually_reviewed: true`.
- `manuscript/article.md`: the exact `## ` headings of `/reference/docs/manuscript_contract.md`.
- `manuscript/claims_to_text.tsv`: header of `templates/claims_to_text.template.tsv`; `sentence`
  is copied verbatim from `article.md`; every confirmatory claim has at least one row.

## 8. What is checked when a task reports complete

| task | check |
| --- | --- |
| all | schema, outputs and check artifacts exist and are non-empty |
| `00_novelty` | `novelty_gate.json` status PROCEED, otherwise the project stops as below target |
| `02_cohorts` | manifest columns and cohort separation; no study with already downloaded files in validation or reserve |
| `03_age` | `features.tsv` schema and values |
| `04_discovery_rna` | effect table complete against `features.tsv` |
| `06_engineer` | `independent_primary.py` does not import the reference estimator |
| `08_protocol` | contract fields, downloads, derivation job, discovery rehearsal (section 6) |
| `08b_freeze_audit` | `freeze_audit.json` status APPROVE |
| `10_synthesis` | every claim against its source |
| `11_figures` | manifest, files and hashes |
| `12_article` | sections, word limits, required files, claims_to_text, disclosure of amendments |
| `13_review` | structure of `replay.json` and `journal_fit.json` |
