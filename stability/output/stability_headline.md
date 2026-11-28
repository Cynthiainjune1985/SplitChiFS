# Selection stability — headline result

**Nogueira Φ (chance-corrected), 16 unique cancers.** `ours` = stability-selection (bootstrap-aggregated selection frequency), rivals = the best of the six standard selectors (LASSO-Cox, Univariate-Cox, Random-Forest, RFE, FBED, SES), each at matched panel size over 8 seeds.

| | ours (stability-selection) | best rival selector | ratio |
|---|--:|--:|--:|
| Nogueira Φ range | **0.66 – 0.89** | 0.40 – 0.63 | **1.1 – 2.0×** |
| arms where ours is most stable | **16 / 16** | — | — |

## Per cancer

| cancer | ours Φ | best rival Φ | ratio | ours #1 | source |
|---|--:|--:|--:|:--:|---|
| DLBC | 0.889 | 0.618 | 1.4× | ✅ | manuscript |
| KIRC | 0.870 | 0.432 | 2.0× | ✅ | manuscript |
| LGG | 0.855 | 0.453 | 1.9× | ✅ | manuscript |
| MESO | 0.838 | 0.538 | 1.6× | ✅ | added-here |
| LUAD | 0.836 | 0.445 | 1.9× | ✅ | manuscript |
| LIHC | 0.820 | 0.430 | 1.9× | ✅ | manuscript |
| PAAD | 0.806 | 0.404 | 2.0× | ✅ | manuscript |
| ALL | 0.801 | 0.590 | 1.4× | ✅ | manuscript |
| BLCA | 0.797 | 0.528 | 1.5× | ✅ | added-here |
| SKCM | 0.778 | 0.498 | 1.6× | ✅ | manuscript |
| BRCA | 0.773 | 0.466 | 1.7× | ✅ | manuscript |
| CESC | 0.752 | 0.447 | 1.7× | ✅ | manuscript |
| COADREAD | 0.737 | 0.397 | 1.9× | ✅ | manuscript |
| HNSC | 0.703 | 0.451 | 1.6× | ✅ | manuscript |
| LAML | 0.664 | 0.626 | 1.1× | ✅ | added-here |
| LUSC | 0.660 | 0.423 | 1.6× | ✅ | manuscript |

**Read:** ours is the most stable selector in every one of the 16 cancers (13 from the manuscript pipeline + 3 computed here: BLCA, LAML, MESO), by 1.1–2.0×, with no exception. This is the strongest and most exceptionless result in the study.

_Caveat:_ ours is bootstrap-aggregated while the six rivals are single-shot; state this explicitly (or also run the rivals aggregated) before claiming a like-for-like win. TARGET_ALL_P2 is excluded as a duplicate of the ALL cohort.
