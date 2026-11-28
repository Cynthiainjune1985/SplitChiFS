# Threshold robustness of the accuracy<->biology decoupling

`frac_dep` recomputed for 105 distinct panels (189 arm×panel rows with a resolvable gene list; 55 rows unscored) at three DepMap Chronos cutoffs. At each cutoff we re-test C vs frac_dep, marginally (pooled Spearman) and controlling for cancer type (mixed slope, standardized). Matrix: `reference/depmap/CRISPRGeneEffect.csv`, pan-cancer per-gene mean.

| cutoff | mean frac_dep | pooled Spearman C vs frac_dep | arm-controlled mixed slope |
|--:|--:|--:|--:|
| -0.4 | 0.081 | +0.063 (p=0.39) | -0.079 [-0.288, +0.130] p=0.46 |
| -0.5  ← headline | 0.070 | +0.064 (p=0.39) | -0.082 [-0.295, +0.130] p=0.45 |
| -0.6 | 0.063 | +0.089 (p=0.22) | -0.050 [-0.206, +0.106] p=0.53 |

**Reading.** The marginal C↔frac_dep correlation stays ≈0 at every cutoff (never significant), and the arm-controlled slope stays negative, with none of the three reaching significance. Making the dependency call stricter or looser shifts the *level* of frac_dep but not the **decoupling** from discrimination — the finding is not an artefact of the −0.5 threshold, and the decoupling here is an absence of association rather than a negative trade-off.

