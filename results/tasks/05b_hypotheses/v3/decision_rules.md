# Decision rules for the primary interval (v2)

Category is computed by `decision_from_interval` (margin m = 0.05, 95% t interval on family means). It is the only confirmatory reading. RD = induction risk difference, young minus matched ancient. Observed-scale RD is attenuated about 0.44x in simulation; power to exclude 0 at true RD 0.05 is 0.71 (G=6) and 0.61 (G=5).

General limits: "young" means lineage-restricted candidate (no confident homolog beyond 70 Ma in the searches done), not de novo, not unannotated, not adaptive. Induction is a transcriptional response in the given experiments. Adaptive fitness needs separate intervention/phenotype evidence (H4); none is registered. Variants (S01-S14) are descriptive and never replace the primary. No claim concerns the share of responsive families. No cross-species orthogroup variant is computed. Mappability is GenMap on canonical CDS only.

Disclosure: discovery RD values existed before the revision-2 gate choices; only validation is untouched, so the validation run is the sole confirmatory test. The registered minimum of 6 families is kept; a shortfall yields not_estimable or limited overlap support, never a relaxed gate.

| Category | May conclude | May not conclude |
| --- | --- | --- |
| equivalent_within_margin (interval in (-0.05, 0.05), contains 0) | No difference of >= 0.05 in the observed induction probability, within matched support, at this precision. Because of the ~0.44x attenuation, a true RD up to about 0.11 (0.05/0.44) remains compatible; say so. | That the true difference is below 0.05 or exactly 0; that young genes have no function or stress role; anything outside matched support; a positive reading from any variant. |
| nonzero_but_within_margin (interval in (-0.05, 0.05), excludes 0) | A small observed difference of the shown sign, below the margin (true RD may be up to ~0.11). | Biological importance or adaptation; that age error, detectability and gene-model artifacts are excluded (E1, E2, E4 must be examined). |
| positive_and_relevant (lower bound >= 0.05) | Relevant excess of observed induction in matched support; given attenuation the true RD is probably larger. Residual association (E5) is a candidate once E1-E4 interventions do not remove it. | Function, stress tolerance, adaptation, de novo origin, or a general rule for young genes. |
| negative_and_relevant (upper bound <= -0.05) | Young genes are relevantly less often observed as induced in matched support. Detectability (E2), age error and gene-model artifacts (E1, E4) are first candidates. | That young genes are non-functional or low induction is a biological property; sign alone does not separate power from biology. |
| positive_relevance_unresolved (interval > 0, includes m) | Direction positive; relevance neither shown nor excluded. | That the effect is relevant or absent; overlap with the margin is not equivalence. |
| negative_relevance_unresolved (interval < 0, includes -m) | Direction negative; relevance neither shown nor excluded. | Mirror of above; no reading as detectability or biology without E2 results. |
| inconclusive (interval spans 0 and reaches at least one margin) | Data cannot distinguish zero from a relevant difference at this precision; report interval width and power. | Absence of effect; no E1-E5 attribution is supported. |
| not_estimable (fewer than the registered families, gates not met, no overlap) | No estimate; report families, coverage and SMD per contrast. | Any directional statement; fallback estimand or relaxed gate. |
| margin_not_registered | Nothing confirmatory; protocol error to report. | Any decision category. |

## Using E1-E6
Interventions are descriptive sensitivity analyses run after the primary and reported regardless of outcome. A residual biological association is declared only if the primary category is positive/negative (relevant or unresolved), keeps its sign under the strict equal-density age set, expression-restricted matching and the gene-model-quality filter, and holds leave-one-family-out. If the primary is equivalent or inconclusive, sensitivity analyses cannot create a positive finding; they only show why precision is limited. Power artifact, age error, denominator error and mixture follow `hypothesis_registry.json`. Null and negative results are reported in full.

Denominator note: P(young | induced) and P(induced | young) are separate quantities; a high young share among induced genes or responsive orthogroups is expected when young genes are numerous and is not enrichment without a background denominator. Rare strong and frequent moderate induction can both hold.
