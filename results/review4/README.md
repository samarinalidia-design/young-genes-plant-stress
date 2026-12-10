# Review 4: eligibility rule, LOFO, salt only, baseline expression (exploratory)

`review4_analyses.py` (run from the repository root, ~2 min) uses the per-level effects, the per-run gene counts in
`results/derived/validation` and the matching code of `results/matching_diagnostics/` unchanged. Outputs in `results/`.

Alternative eligibility rules are applied post hoc. DESeq2 ran with `independentFiltering=FALSE`, so log2FC and Wald
statistics do not depend on the eligible set; P = 2·Φ(−|log2FC/SE|) and BH is recomputed among eligible genes. Genes
whose P value DESeq2 set to NA (Cook's outliers) are excluded under every rule. The registered rule is reproduced
exactly (44/44 identical eligible sets, max |Δpadj| 8e-15, 0 changed induction calls; shift −6.55, −11.26 to −1.85).

Main numbers (percentage points, mean of family means, 95% t interval; fixed set of 44 contrasts unless stated):

| Eligibility rule | Unmatched | Matched | Shift (neg. families) |
|---|---|---|---|
| registered: ≥3 of all samples ≥10 reads | +5.07 | −1.48 | −6.55 (−11.26 to −1.85) (9/9) |
| ≥3 control samples ≥10 | +1.35 | −1.12 | −2.47 (−4.14 to −0.81) (7/9) |
| same, gate-passing contrasts only (38, 8 families) | +0.46 | −1.49 | −1.95 (−4.00 to +0.10) (5/8) |
| ≥3 control samples ≥5 | +1.15 | −1.22 | −2.37 (−3.90 to −0.84) (7/9) |
| ≥3 control samples ≥20 | +1.50 | −0.69 | −2.19 (−4.17 to −0.21) (7/9) |
| ≥3 control samples ≥50 | +1.84 | +0.13 | −1.71 (−3.83 to +0.41) (7/9) |
| all samples ≥10 | +3.08 | −0.46 | −3.54 (−5.78 to −1.31) (8/9) |

Other results: LOFO shift −5.24 to −7.31, every interval below zero; exact sign test 9/9, P = 0.0039; salt and
saline-alkali contrasts only (6 families, 21 contrasts) shift −6.48 (−12.86 to −0.10), 6/6; independent minus own
control shift +2.03 (−0.27 to +4.33) with the registered rule, +0.52 (−0.83 to +1.87) with the control-only rule;
matching on control expression per kb of CDS alone gives a shift of −4.01 (−6.66 to −1.35), against −8.22 for counts.
Induction by bin of control expression: `results/fig4_*` (registered rule: ancient genes below 1 normalized count
in controls are 99.8% 'induced', i.e. eligible only because induced).
