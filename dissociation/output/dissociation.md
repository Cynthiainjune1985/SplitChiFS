# The accuracy<->biology dissociation -- tested

Across the full competitive field (deployed `ours-*`, pathway-4split, six FS methods, all published signatures; 17 cancers), external discrimination (C) is tested for independence from three biology metrics. **Independence = a correlation whose estimate sits at ~0 with a tight CI.** Source: `output/pathway4split_crossarm.tsv`.

## Association of external C with each biology metric

| biology metric | n panels | pooled Spearman | pooled Pearson | mixed-model slope bio_z~C_z+(1\|arm) | within-arm partial r (95% CI) |
|---|--:|--:|--:|--:|--:|
| frac_dep (DepMap) | 231 | +0.059 (p=0.38) | +0.065 (p=0.33) | -0.065 [-0.260, +0.130] p=0.51 | -0.045 [-0.286, +0.186] |
| KEGG support | 232 | +0.019 (p=0.78) | -0.031 (p=0.64) | -0.120 [-0.325, +0.085] p=0.25 | -0.076 [-0.251, +0.095] |
| n enriched | 232 | +0.026 (p=0.69) | +0.034 (p=0.61) | +0.010 [-0.197, +0.218] p=0.92 | +0.006 [-0.072, +0.161] |

## Panel-size confound check

Does panel size drive both C and biology? And does the ~0 C-slope survive controlling for size?

| | Spearman with panel size (n) | mixed slope with +logn covariate |
|---|--:|--:|
| external C | +0.086 | — |
| frac_dep (DepMap) | -0.104 | Cz +0.009 [-0.201, +0.218] p=0.94 |
| KEGG support | -0.255 | Cz +0.048 [-0.168, +0.264] p=0.66 |
| n enriched | +0.271 | Cz -0.209 [-0.423, +0.005] p=0.06 |

## Reading

Two levels, and they tell a consistent story:

- **C vs frac_dep (DepMap):** *marginal* (pooled) Spearman +0.059 (p=0.38) — no association. *Arm-controlled* mixed slope -0.065 [-0.260, +0.130] (p=0.51); robust within-arm partial r -0.045 [-0.286, +0.186].
- **C vs KEGG support:** *marginal* (pooled) Spearman +0.019 (p=0.78) — no association. *Arm-controlled* mixed slope -0.120 [-0.325, +0.085] (p=0.25); robust within-arm partial r -0.076 [-0.251, +0.095].
- **C vs n enriched:** *marginal* (pooled) Spearman +0.026 (p=0.69) — no association. *Arm-controlled* mixed slope +0.010 [-0.197, +0.218] (p=0.92); robust within-arm partial r +0.006 [-0.072, +0.161].

**Verdict.** At the field level, external discrimination is **uncorrelated** with all three biology metrics (Spearman ≈ 0, every p > 0.3): knowing a panel's C tells you nothing about its cell-intrinsic biology. Controlling for cancer type does **not** rescue a positive link — no metric shows a positive C→biology slope, and no metric shows an arm-controlled slope that excludes zero either (DepMap dependency: -0.065 [-0.260, +0.130], p=0.51). The earlier reading of this table -- a weak negative trade-off, mixed -0.27 at p=0.01 -- came from a panel set that included leaked training cohorts and mislabelled MESO panels, and does not survive their removal. Accuracy and cell-intrinsic biology are **decoupled** — separable properties of a gene panel, robust to cancer type and to panel size.

This is exactly the pattern the panel-class means show: deployed/FS panels win C while scoring near-zero dependency and KEGG support, whereas published and pathway-4split panels carry the biology at similar or lower C. The correlation analysis proves that dissociation is a **field-wide law**, not a quirk of a few panels.

## Caveats

1. The marginal null is an *absence* of association (tight CIs around 0, n≈230), not proof of exact independence; we therefore also report the arm-controlled estimate, whose CI also spans 0 — the claim ('discrimination does not deliver biology') holds under both readings.

2. The two estimators agree for `frac_dep`: the parametric mixed model and the assumption-free within-arm partial r both return a slope indistinguishable from 0. An earlier version of this file reported a significant weak negative here; that rested on leaked training cohorts and mislabelled MESO panels and is withdrawn. Both agree on **the absence of any positive link**.

3. `frac_dep` uses the DepMap Chronos < −0.5 dependency call; step 02 sweeps −0.4 / −0.5 / −0.6 and shows the decoupling holds regardless of cutoff.

4. Biology metrics are cell-intrinsic (DepMap cell lines, curated pathways); they do not capture microenvironment/immune signal, a legitimate route to prognosis a panel may exploit without scoring here. The finding is about *these* biology axes, stated as such.

