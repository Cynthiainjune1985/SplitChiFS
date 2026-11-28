# Fair like-for-like: `ours` (published) vs rivals bootstrap-aggregated at matched depth

`ours` at its PUBLISHED config (B_INNER=60, inner top-40); the fast rivals aggregated IDENTICALLY at B_AGG=60, 8 seeds, matched K=20. Tests whether ours' stability is the SELECTOR (ours still leads) or the ENSEMBLING (aggregated rivals catch up -> framing (a): stability-selection is the contribution, selector-agnostic).

| arm | ours Φ (published) | best aggregated rival | Δ | ours still #1 |
|---|--:|--:|--:|:--:|
**ours still leads in 5/16 arms** once the rivals are aggregated identically (median Δ -0.021). Arms where an aggregated rival overtakes ours indicate the advantage there was the ENSEMBLING, not the selector — supporting framing (a).

| DLBC | 0.889 | 0.846 (LASSO-Cox) | +0.043 | ✅ |
| KIRC | 0.870 | 0.838 (SES) | +0.032 | ✅ |
| LGG | 0.855 | 0.883 (SES) | -0.028 | ❌ |
| MESO | 0.838 | 0.835 (SES) | +0.003 | ✅ |
| LUAD | 0.836 | 0.765 (SES) | +0.071 | ✅ |
| LIHC | 0.820 | 0.853 (LASSO-Cox) | -0.033 | ❌ |
| PAAD | 0.806 | 0.821 (SES) | -0.015 | ❌ |
| ALL | 0.801 | 0.893 (LASSO-Cox) | -0.092 | ❌ |
| BLCA | 0.797 | 0.805 (SES) | -0.008 | ❌ |
| SKCM | 0.778 | 0.791 (SES) | -0.013 | ❌ |
| BRCA | 0.773 | 0.823 (SES) | -0.050 | ❌ |
| CESC | 0.752 | 0.782 (SES) | -0.030 | ❌ |
| COADREAD | 0.737 | 0.703 (LASSO-Cox) | +0.034 | ✅ |
| HNSC | 0.703 | 0.850 (SES) | -0.147 | ❌ |
| LAML | 0.664 | 0.771 (LASSO-Cox) | -0.107 | ❌ |
| LUSC | 0.660 | 0.735 (LASSO-Cox) | -0.075 | ❌ |
