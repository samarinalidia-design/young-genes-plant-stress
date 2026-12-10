# Pre-specified analysis plan: reserve-cohort validation of gene eligibility × reference set

Status: written and hash-locked on 2026-12-10, before any expression data of the reserve cohort were downloaded,
quantified or inspected. At the time of locking, no reserve run had been downloaded or quantified
(`results/derived/` holds no reserve unit). The SHA-256 of this file is recorded in `PLAN.sha256` and should be
published (commit pushed) before the reserve data are processed. Any later change is an amendment and will be
listed with its date and reason in `AMENDMENTS.md`; the original text stays unchanged.

## 1. Question

The validation cohort (eight families) showed that (a) the registered eligibility rule (≥ 10 reads in at least three
samples of either arm) admits, much more often for young than for ancient genes, genes that are testable only through
reads in treated samples, and (b) this inflates the unmatched young-minus-ancient induction difference, whereas the
matched difference is nearly insensitive to the rule. This plan tests whether (a) and (b) replicate in studies that
were never analysed for expression.

## 2. Data (fixed)

Reserve cohort of `results/protocol/frozen_inputs/cohort_manifest.tsv` (57 runs, four studies, four families):

| Study | Species | Family | Stress | Runs |
|---|---|---|---|---|
| DRP017729 (PRJDB41526) | *Oryza sativa* | Poaceae | salt | 6 control, 6 salt |
| DRP020530 (PRJDB44693) | *Brassica napus* | Brassicaceae | salt, drought or osmotic; 4 h and 12 h | 6 control, 6 salt, 6 drought |
| SRP306387 (PRJNA701852) | *Medicago truncatula* | Fabaceae | salt | 12 control, 9 salt |
| SRP595868 (PRJNA1283911) | *Solanum lycopersicum* | Solanaceae | drought or osmotic | 3 control, 3 drought |

No study is added or removed after locking. A study is dropped only for technical failure (download or
quantification failure of runs leaving < 3 biological units per arm), which will be reported.

## 3. Processing (fixed, identical to the validation cohort)

- Quantification: the frozen consumer `results/protocol/frozen_inputs/scripts/quant_one.py` (fastp, salmon,
  sum of transcript counts per gene), the frozen `index_plan.json` references and gene-id rules.
- Gene universe, ages and covariates: frozen `features.tsv.gz` (rows of the four species, `include_primary = 1`;
  young ≤ 70 Ma, ancient ≥ 430 Ma).
- Contrasts: one per stress and `control_group` of the cohort manifest, treated runs against the control runs of
  that control group (no further splitting): *O. sativa* salt (6 vs 6); *B. napus* salt 4 h, salt 12 h, drought
  4 h, drought 12 h (3 vs 3 each); *M. truncatula* salt (9 vs 12); *S. lycopersicum* drought (3 vs 3); seven
  contrasts.
- Differential expression: frozen `effects_from_counts.R` (DESeq2, independent filtering disabled) through
  `results/per_level_contrasts/rederive_strata.py` logic.
- Eligibility: registered rule E_reg and control-sample rule E_ctrl (≥ 10 reads in at least three control samples),
  computed by `results/eligibility_controls/make_effects.py` (BH among eligible genes).
- Induced: log2 fold change ≥ 1 and BH-adjusted P ≤ 0.05.
- Matching: frozen contract cells, weights and gates (≥ 50 matched young genes, coverage ≥ 0.75, max |SMD| ≤ 0.15),
  applied separately under each eligibility rule. The protocol's six-family minimum cannot be met with four
  families; family-level means with Student t intervals (df = families − 1) are reported as imprecise descriptive
  summaries, and inference rests on the directional predictions below.

## 4. Estimands

Per contrast, then averaged within study (= family): unmatched RD (all eligible young − all eligible ancient),
matched RD (matched young − reweighted ancient), shift (matched − unmatched), for E_reg and E_ctrl on the contrasts
that pass the gates under E_ctrl; share of eligible and of induced genes that are eligible under E_reg only, by age
class.

## 5. Pre-specified predictions (from the validation cohort)

| ID | Prediction | Supported if |
|---|---|---|
| H1 | Genes eligible only through treated reads are a larger share of eligible young than of eligible ancient genes | young share > ancient share in every analysable family |
| H2 | Switching from E_reg to E_ctrl lowers the unmatched RD | change < 0 in the mean of families and in at least all but one family |
| H3 | The matched RD is less sensitive to the rule than the unmatched RD | mean |Δ matched RD| < mean |Δ unmatched RD| |
| H4 | Under E_ctrl, young genes show no excess of induction against matched ancient genes | mean matched RD ≤ +2 percentage points |
| H5 (secondary) | Matching shift is negative under E_reg and less negative under E_ctrl | shift_reg < 0 and shift_ctrl − shift_reg > 0 in the mean |

The replication is called successful if H1, H2 and H4 are supported. All cells of the 2 × 2 table, per-family
values and intervals are reported whatever the outcome.

## 6. Secondary analyses (reported, not used for the replication call)

- Three gene populations: basally expressed (E_ctrl), stress-activated (E_reg only), all annotated young/ancient
  genes (genes not testable under E_reg counted separately, not as non-induced).
- Fixed induction calls: E_ctrl gene set with the BH-adjusted P values of E_reg, to separate composition from the
  multiple-testing adjustment.
- Discovery cohort (nine studies, used to develop the protocol and quantified with an earlier pipeline version):
  the same analysis, reported as a non-independent check.

## 7. Technical check of quantification (tximport)

For three validation studies (*Helianthus annuus* CL_33e491b863, *Glycine max* CL_3aa061eb42, *Beta vulgaris*
CL_4fc7121b4d), runs will be re-quantified with salmon `--gcBias --seqBias`, keeping transcript-level output, and
imported with tximport (gene-level counts with average-transcript-length offsets, DESeqDataSetFromTximport). The
per-contrast unmatched RD, matched RD and the 2 × 2 table under both eligibility rules will be compared with the
current pipeline (difference per contrast and Spearman correlation of gene-level log2 fold changes). This check
does not change the primary analysis unless the two pipelines disagree in the sign of a family-level estimate,
which would be reported as a limitation.
