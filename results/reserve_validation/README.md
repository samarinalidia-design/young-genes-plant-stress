# Reserve-cohort replication and tximport check (prepared, not run)

`PLAN.md` is the pre-specified analysis plan (hash in `PLAN.sha256`, locked 2026-12-09 21:29 UTC, before any reserve
run was downloaded or quantified). Changes go to `AMENDMENTS.md`; `PLAN.md` itself is not edited.

Run from the repository root inside the scientific image (sra-tools, salmon, fastp, R with DESeq2 and tximport):

1. `python results/reserve_validation/prepare_references.py --objects /datasets/reference/objects`
   (RefSeq CDS for *O. sativa*, *M. truncatula*, *S. lycopersicum*; writes `index_plan_reserve.json`; network needed)
2. `python results/reserve_validation/run_quant.py --cohort reserve --consumer results/protocol/frozen_inputs/scripts/quant_one.py --index-plan results/reserve_validation/index_plan_reserve.json --index-dir /work/.salmon_index --out results/derived/reserve`
3. `python results/reserve_validation/analyse_cohort.py --cohort reserve --derived results/derived/reserve`
   -> `results/reserve_validation/results/reserve/predictions.json` (H1-H5, 2 x 2 table)

tximport check (three validation studies, bias-corrected salmon, transcript output kept):

1. `python results/reserve_validation/run_quant.py --cohort validation --studies CL_33e491b863,CL_3aa061eb42,CL_4fc7121b4d --consumer results/reserve_validation/quant_one_tx.py --index-plan results/protocol/frozen_inputs/index_plan.json --index-dir /work/.salmon_index --out results/derived/tximport_check`
2. `python results/reserve_validation/analyse_cohort.py --tximport --derived results/derived/tximport_check`

Note: the project controller seals the reserve cohort; processing it with these scripts bypasses the controller and
should be a decision of the project owner (see CLAUDE.md). `predictions.py` was self-tested on the validation cohort
(`results/validation_selftest/predictions.json`); it reproduces the published 2 x 2 values. The pipeline scripts
(`run_quant.py`, `prepare_references.py`, `quant_one_tx.py`, `tx_effects.R`, `analyse_cohort.py`) have not been executed.
