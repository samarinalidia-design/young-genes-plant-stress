# One contrast per treatment level

The protocol sample manifest left time blank for 131 of 206 validation runs and dose for all runs, so its contrasts
pooled different time points, doses or genotypes within seven studies. Here the treatment level of every run is
taken from its source record and each level is compared with its own control.

| Path | Content |
|---|---|
| `source_records/` | BioSample records (EBI JSON; NCBI XML `ncbi_missing.xml`) and GEO GSE253283 sample titles |
| `build_design.py` → `design/` | `design_corrected.tsv` (level and control level of every run), `sample_attributes.tsv` (source text) |
| `rederive_strata.py` → `effects/` | DESeq2 effects per level (`effects_strata.tsv.gz`) from the per-run counts with the unchanged `effects_from_counts.R`; `--mode pooled` reproduces the protocol contrasts (check log `effects_pooled_local_log.json`) |
| `matching_analysis.py` → `results/` | matched and unmatched differences, shift, O/E, random effects, leave-one-out, stricter age sets, gene numbers per contrast; `strata/` (sets `no_transgenic` = main, `all`, `earliest`, `latest`) and `frozen/` (pooled contrasts) |

Rules for the levels: *Populus trichocarpa*, 'short-term' or 'prolonged' in the sample name; *Helianthus annuus*,
hours of saline-alkali stress; *Brassica napus*, 6 or 12 h salt; *Vitis vinifera*, low or high salinity;
*Zea mays*, moderate (10 d) or severe (13 d) drought; *Citrus sinensis*, storage time with its own control;
*Glycine max*, wild type or *GmACO9* overexpression line with its own control (transgenic line excluded from the
main analysis).

    python results/per_level_contrasts/build_design.py --samples results/protocol/frozen_inputs/sample_manifest.tsv \
      --cohort results/protocol/frozen_inputs/cohort_manifest.tsv --biosamples results/per_level_contrasts/source_records \
      --out-attr results/per_level_contrasts/design/sample_attributes.tsv \
      --out-design results/per_level_contrasts/design/design_corrected.tsv
    python results/per_level_contrasts/rederive_strata.py --mode strata \
      --design results/per_level_contrasts/design/design_corrected.tsv \
      --features results/protocol/frozen_inputs/features.tsv.gz --derived results/derived/validation \
      --rscript results/protocol/frozen_inputs/effects_from_counts.R --workdir /tmp/strata --out effects_strata.tsv
    python results/per_level_contrasts/matching_analysis.py --features results/protocol/frozen_inputs/features.tsv.gz \
      --effects results/per_level_contrasts/effects/effects_strata.tsv.gz \
      --contract results/protocol/frozen_inputs/contract.json --set no_transgenic \
      --outdir results/per_level_contrasts/results/strata
