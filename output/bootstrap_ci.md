# Bootstrap confidence intervals — ΔΦ (stability) and ΔC (discrimination)

Arms resampled with replacement, 10,000 bootstraps, cancers as sampling units. A **between-cancer** CI (per-arm point estimates fixed) — the pan-cancer claim.

| delta | comparison | n | mean | 95% CI | favours ours | sign-test p |
|---|---|--:|--:|--:|:--:|--:|
| **ΔΦ** | ours − best rival selector | 16 | **+0.302** | [+0.253, +0.345] | **16/16** | 1.5e-05 |
| **ΔC** | ours-deployed − best FS method | 19 | +0.008 | [-0.004, +0.022] | 10/19 | 0.50 |

## Reading

**ΔΦ = +0.302, 95% CI [+0.253, +0.345]** — the CI lies **entirely above 0**, and ours is more stable in **16/16** cancers (sign test p = 1.5e-05). The stability advantage is **statistically significant across cancers**, not a ranking artefact. *'Ranks first in 16/16'* becomes *'significantly more stable.'*

**ΔC = +0.008, 95% CI [-0.004, +0.022]** — the CI **straddles 0**, so the deployed panel's discrimination is **not significantly different** from the best standard selector. Supports *'at no significant accuracy cost.'*

## Caveats

1. **Between-cancer, not patient-level.** Per-arm Φ/C are fixed; this tests variation across the 16 cancers, not sampling error within a cohort. A patient-level ΔC CI (resample each external cohort) is the stronger, separate analysis and remains future work.

2. **ΔC uses ours vs best FS method** (the ensemble-vs-single-shot concern is about the FS selectors). CESC and SKCM are excluded — they have no FS benchmark.

3. **`ours` is bootstrap-aggregated, the FS rivals are single-shot** — the ΔΦ advantage is partly *by construction*. State this, or re-run rivals aggregated, before claiming a like-for-like stability win.
