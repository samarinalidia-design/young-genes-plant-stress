# Diagnostics of the shift caused by matching

`matching_diagnostics.py` uses the per-level effects (`results/per_level_contrasts/`) and, for comparison, the pooled
protocol contrasts, with the protocol's matching cells, gates and averaging hierarchy:

- decomposition of the shift into a composition component (matched versus all young genes, against all ancient
  genes) and a reference component (all versus matched ancient genes, for the same matched young genes);
- matching on each covariate alone, cumulatively, and without control expression (fixed contrast set);
- covariate balance (SMD) before and after matching (Fig. S2);
- continuous endpoint (matched difference in mean log2 fold change);
- exclusion of *Citrus sinensis*; young-class boundaries of 100 and 120 Ma;
- with `R3_INDEPENDENT=1`: matching on control expression measured in the other control groups of the same study.

    python results/matching_diagnostics/matching_diagnostics.py --features results/protocol/frozen_inputs/features.tsv.gz       --effects results/per_level_contrasts/effects/effects_strata.tsv.gz       --contract results/protocol/frozen_inputs/contract.json --set no_transgenic --outdir results/matching_diagnostics/results
    R3_INDEPENDENT=1 python results/matching_diagnostics/matching_diagnostics.py       --features results/protocol/frozen_inputs/features.tsv.gz       --effects results/per_level_contrasts/effects/effects_strata.tsv.gz       --design results/per_level_contrasts/design/design_corrected.tsv       --contract results/protocol/frozen_inputs/contract.json --outdir results/matching_diagnostics/results
