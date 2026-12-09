# Post-freeze exploratory analyses (manuscript revision, December 2026)

These analyses were **not pre-specified**. They were added after the primary result was known, in response to peer
review, and use the frozen effect and feature tables without change. They do not replace the registered primary
reading in `results/release/primary_result.json`.

**Superseded in part by `results/revision2/`:** these analyses use the frozen contrasts, which pooled time points,
doses and genotypes. With strata restored, the relative young-gene deficit of R1 (O/E 0.58) was not supported
(O/E 0.75, 0.49 to 1.16).

`exploratory_revision.py` rebuilds the matching cells and gates exactly as
`results/protocol/frozen_inputs/independent_primary.py`, checks that every per-contrast primary risk difference equals
`results/release/contrast_estimates.tsv` (to < 1e-9), and then computes:

- **R1** relative scale: observed/expected induced matched young genes, log((O+0.5)/(E+0.5)), averaged through the
  primary hierarchy, Student t interval on family means; continuity corrections 0.1 and 1.0; without zero-count families.
- **R2** DerSimonian–Laird random effects (Hartung–Knapp–Sidik–Jonkman t interval) on family-level RD and log O/E.
- **R3** age resolution: families with ≥ 1 annotated panel relative ≤ 70 Ma vs families whose young class is
  effectively species-specific (*Citrus sinensis*, *Musa acuminata*, *Vitis vinifera*).
- **R4** true-scale interval for attenuation factors 0.39, 0.44, 0.50, 0.58, 0.75, 1.0.

Run from the repository root (Python 3.12, pandas, NumPy, SciPy):

    python results/revision/exploratory_revision.py \
      --features results/protocol/frozen_inputs/features.tsv.gz \
      --effects results/protocol/frozen_inputs/effects.tsv.gz \
      --contract results/protocol/frozen_inputs/contract.json \
      --outdir results/revision/results \
      --check results/release/contrast_estimates.tsv

Outputs in `results/`: `R_summary.json` (all summary estimates), `R_family_table.tsv` (per-family O, E, RD, O/E and
age resolution), `R_contrasts.tsv` (per-contrast values), `R_age_resolution.tsv` (panel relatives ≤ 70 Ma per species).
