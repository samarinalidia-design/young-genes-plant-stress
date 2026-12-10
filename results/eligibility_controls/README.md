# Control-sample eligibility rule (primary analysis of the article, exploratory)

The registered rule counts a gene as testable if at least three samples of either arm have ≥ 10 reads. A gene silent
in the controls then becomes testable only when stress induces it; such genes were 19% of eligible young but 5% of
eligible ancient genes (family means) and 44% versus 18% of induced genes. The primary analysis therefore requires
≥ 10 reads in at least three control samples.

| Step | Script | Output |
|---|---|---|
| Effects tables with control-sample eligibility (BH recomputed; registered rule reproduced exactly) | `make_effects.py` | `effects/effects_{strata,pooled}_ctrl10.tsv.gz`, `*_log.json` |
| Matched/unmatched differences, shift, O/E, random effects, LOO, synteny sets | `../per_level_contrasts/matching_analysis.py` (unchanged) | `results/strata/`, `results/pooled/` |
| Decomposition, covariate variants, balance, continuous endpoint, age boundaries, independent controls | `../matching_diagnostics/matching_diagnostics.py` (unchanged) | `results/diagnostics/` |
| Eligibility × reference 2×2, genes admitted by treated reads, LOFO, salt only, Fig. 4 bins | `primary_extras.py` | `results/extras/` |
| Independent minus own control shift; control expression per kb | `per_kb_and_independent.py` | `results/extras/per_kb_and_independent.json` |

    python results/eligibility_controls/make_effects.py --mode strata --threshold 10 \
      --effects results/per_level_contrasts/effects/effects_strata.tsv.gz \
      --out results/eligibility_controls/effects/effects_strata_ctrl10.tsv.gz
    python results/eligibility_controls/make_effects.py --mode pooled --threshold 10 \
      --effects results/protocol/frozen_inputs/effects.tsv.gz \
      --out results/eligibility_controls/effects/effects_pooled_ctrl10.tsv.gz
    F=results/protocol/frozen_inputs/features.tsv.gz; K=results/protocol/frozen_inputs/contract.json
    E=results/eligibility_controls/effects; O=results/eligibility_controls/results
    for s in no_transgenic all earliest latest; do python results/per_level_contrasts/matching_analysis.py \
      --features $F --effects $E/effects_strata_ctrl10.tsv.gz --contract $K --set $s --outdir $O/strata; done
    python results/per_level_contrasts/matching_analysis.py --features $F --effects $E/effects_pooled_ctrl10.tsv.gz \
      --contract $K --set pooled --outdir $O/pooled
    python results/matching_diagnostics/matching_diagnostics.py --features $F --effects $E/effects_strata_ctrl10.tsv.gz \
      --contract $K --set no_transgenic --outdir $O/diagnostics
    python results/matching_diagnostics/matching_diagnostics.py --features $F --effects $E/effects_pooled_ctrl10.tsv.gz \
      --contract $K --set pooled --outdir $O/diagnostics
    R3_INDEPENDENT=1 python results/matching_diagnostics/matching_diagnostics.py --features $F \
      --effects $E/effects_strata_ctrl10.tsv.gz --design results/per_level_contrasts/design/design_corrected.tsv \
      --contract $K --outdir $O/diagnostics
    python results/eligibility_controls/primary_extras.py
    python results/eligibility_controls/per_kb_and_independent.py

Primary result (one contrast per level, 38 contrasts, 8 families; Vitaceae fails the gates): unmatched +0.46
(−3.30 to +4.21), matched −1.49 (−4.61 to +1.62), shift −1.95 (−4.00 to +0.10) percentage points.
Alternative thresholds are in `../review4/`.

## Added in review 5 (exploratory)

- `populations.py` - basally expressed / eligible only through treated-sample reads / all annotated genes; fixed induction calls -> `results/extras/populations.json`
- `simulate_filters.py` - NB simulation of both eligibility rules without an age effect -> `results/extras/simulation.json`
- `within_family_trend.py` - Fig. 4a per family, Spearman rho -> `results/extras/within_family_trend.json`, `fig4_per_family.tsv` (needs `primary_extras.py` first)
- `gate_reasons.py` - gate outcome, failure reason and replicates per contrast -> `results/extras/gate_reasons.tsv`
- interaction (shift_ctrl - shift_reg) and per-family 2 x 2: `../reserve_validation/predictions.py`, output `../reserve_validation/results/validation_selftest/predictions.json`
