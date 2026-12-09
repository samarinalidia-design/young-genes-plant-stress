# Relative-scale and related analyses (pooled contrasts)

`relative_scale.py` uses the protocol contrasts, which pool treatment levels within studies. It reproduces every
per-contrast estimate of `results/release/contrast_estimates.tsv` and then computes: R1, observed/expected ratio of
induced matched young genes; R2, precision-weighted random-effects summaries; R3, estimates by age resolution of the
young class; R4, true-scale intervals for attenuation factors 0.39-1.0. With one contrast per treatment level
(`results/per_level_contrasts/`), the observed/expected ratio is 0.75 (0.49 to 1.16).

    python results/relative_scale/relative_scale.py --features results/protocol/frozen_inputs/features.tsv.gz       --effects results/protocol/frozen_inputs/effects.tsv.gz --contract results/protocol/frozen_inputs/contract.json       --outdir results/relative_scale/results --check results/release/contrast_estimates.tsv
