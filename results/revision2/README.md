# Revision 2: restored strata and the comparison before and after matching (December 2026)

Post-freeze, **exploratory**. The frozen release (`results/release/`) is unchanged and remains the registered result.

## Why

The frozen contrasts pooled biologically different treatment groups in seven of the nine eligible families, because
time was blank for 131 of 206 validation runs, dose was 'unknown' for all, and identical blank values passed the
single-stratum check: short-term and prolonged stress (*Populus trichocarpa*, 12 contrasts), 3–96 h saline-alkali
stress (*Helianthus annuus*), 6 and 12 h salt (*Brassica napus*), 75 and 150 mM NaCl (*Vitis vinifera*), 0, 30 and
50 d of fruit storage after preharvest drought (*Citrus sinensis*), wild type and a *GmACO9* overexpression line
(*Glycine max*), and 10 and 13 d drought (*Zea mays*, registered amendment D3).

## Files

| Path | Content |
|---|---|
| `source_records/` | BioSample records (EBI JSON; NCBI XML `ncbi_missing.xml`) and GEO GSE253283 sample titles used to restore the levels |
| `build_design.py` → `design/` | `design_corrected.tsv` (level and control level of every validation run), `sample_attributes.tsv` (source text) |
| `rederive_strata.py` → `effects/` | DESeq2 effects per restored level (`effects_strata.tsv.gz`), with the frozen counts, crosswalk and unchanged `effects_from_counts.R`; logs of the strata run and of the check run re-deriving the 24 frozen contrasts |
| `revision2_analysis.py` → `results/` | matched and unmatched differences, paired shift, O/E, random effects, leave-one-out, stricter age sets, gene numbers per contrast; `frozen/` (frozen effects) and `strata/` (sets `no_transgenic` = main, `all`, `earliest`, `latest`) |
| `make_fig_shift.py` → `figures/` | Fig. 5 of the revised manuscript and its source data |

## Reproduce (from the repository root; Python 3.12 with pandas/NumPy/SciPy/matplotlib; R with DESeq2)

    python results/revision2/build_design.py --samples results/protocol/frozen_inputs/sample_manifest.tsv \
      --cohort results/protocol/frozen_inputs/cohort_manifest.tsv --biosamples results/revision2/source_records \
      --out-attr results/revision2/design/sample_attributes.tsv --out-design results/revision2/design/design_corrected.tsv
    python results/revision2/rederive_strata.py --mode strata --design results/revision2/design/design_corrected.tsv \
      --features results/protocol/frozen_inputs/features.tsv.gz --derived results/derived/validation \
      --rscript results/protocol/frozen_inputs/effects_from_counts.R --workdir /tmp/strata --out effects_strata.tsv
    python results/revision2/revision2_analysis.py --features results/protocol/frozen_inputs/features.tsv.gz \
      --effects results/revision2/effects/effects_strata.tsv.gz --contract results/protocol/frozen_inputs/contract.json \
      --set no_transgenic --outdir results/revision2/results/strata

`--mode pooled` re-derives the 24 frozen contrasts; with R 4.5.0 and DESeq2 1.50.2 it reproduced every eligibility
and induction call of the frozen effects table (max |Δlog2FC| 0.004) and the primary estimate exactly.

## Main numbers (percentage points, means of family means, 95% t intervals, 9 families)

| Design | Unmatched | Matched | Shift (families negative) |
|---|---|---|---|
| Frozen (pooled) | +2.96 (−2.08 to +7.99) | −2.26 (−4.95 to +0.43) | −5.22 (−8.54 to −1.89) (9/9) |
| Corrected, main | +5.07 (−1.62 to +11.77) | −1.48 (−4.50 to +1.54) | −6.55 (−11.26 to −1.85) (9/9) |
| Corrected, earliest level | +5.13 | −1.07 (−3.82 to +1.69) | −6.20 (−11.04 to −1.36) (9/9) |
| Corrected, latest level | +4.81 | −2.08 (−5.45 to +1.29) | −6.90 (−11.54 to −2.25) (9/9) |

The relative young-gene deficit reported in `results/revision/` (O/E 0.58) did not survive the corrected design
(O/E 0.75, 0.49 to 1.16).
