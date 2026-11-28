# Threshold robustness of the accuracy<->biology decoupling

`frac_dep` recomputed for 105 distinct panels (201 arm×panel rows with a resolvable gene list; 20 rows unscored) at three DepMap Chronos cutoffs. At each cutoff we re-test C vs frac_dep, marginally (pooled Spearman) and controlling for cancer type (mixed slope, standardized). Matrix: `reference/depmap/CRISPRGeneEffect.csv`, pan-cancer per-gene mean.

| cutoff | mean frac_dep | pooled Spearman C vs frac_dep | arm-controlled mixed slope |
|--:|--:|--:|--:|
| -0.4 | 0.084 | +0.036 (p=0.61) | -0.349 [-0.576, -0.121] p=0.00 |
| -0.5  ← headline | 0.072 | +0.039 (p=0.59) | -0.323 [-0.555, -0.090] p=0.01 |
| -0.6 | 0.065 | +0.056 (p=0.43) | -0.292 [-0.524, -0.059] p=0.01 |

**Reading.** The marginal C↔frac_dep correlation stays ≈0 (never significant) and the arm-controlled slope stays ≤0 at every cutoff. Making the dependency call stricter or looser shifts the *level* of frac_dep but not the **decoupling** from discrimination — the finding is not an artefact of the −0.5 threshold.

