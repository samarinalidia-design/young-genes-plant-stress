# Revision 3: what drives the shift caused by matching (December 2026)

Post-freeze, **exploratory**; uses the restored-level effects of `results/revision2/` (main) and the frozen effects
(comparison). The frozen release is unchanged.

`revision3_analysis.py` computes, with the frozen matching cells, gates and averaging hierarchy:

- decomposition of the shift (matched minus unmatched difference) into a composition component (matched young
  versus all young genes, both against all ancient genes) and a reference component (all versus matched ancient genes
  for the same matched young genes); induction rate of young genes excluded by matching;
- matching on each covariate alone, cumulatively, and without control expression (fixed contrast set);
- covariate balance (SMD) before and after matching (`make_fig_balance.py` → `figures/FigS2_*`);
- continuous endpoint (matched difference in mean log2 fold change);
- exclusion of *Citrus sinensis*; young-class boundaries of 100 and 120 Ma;
- with `R3_INDEPENDENT=1`: matching on control expression measured in the other control groups of the same study
  (five families), which share no samples with the contrast.

Main results (restored levels, nine families, percentage points): shift −6.55 (−11.26 to −1.85) = composition −0.63
(−0.92 to −0.33) + reference −5.92 (−10.47 to −1.37). Control expression alone: shift −8.22; all covariates except
control expression: −0.37 (−1.77 to +1.02). Independent control expression (five families): shift −7.37 (−14.35 to
−0.39) versus −9.40 with the contrast's own controls.

    python results/revision3/revision3_analysis.py --features results/protocol/frozen_inputs/features.tsv.gz \
      --effects results/revision2/effects/effects_strata.tsv.gz --contract results/protocol/frozen_inputs/contract.json \
      --set no_transgenic --outdir results/revision3/results
    R3_INDEPENDENT=1 python results/revision3/revision3_analysis.py --features results/protocol/frozen_inputs/features.tsv.gz \
      --effects results/revision2/effects/effects_strata.tsv.gz --design results/revision2/design/design_corrected.tsv \
      --contract results/protocol/frozen_inputs/contract.json --outdir results/revision3/results
    python results/revision3/make_fig_balance.py results/revision3/results/r3_contrasts_no_transgenic.tsv \
      results/revision3/figures/FigS2_covariate_balance
