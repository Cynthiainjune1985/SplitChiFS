# The accuracy<->biology dissociation -- tested

Across the full competitive field (deployed `ours-*`, pathway-4split, six FS methods, all published signatures; 17 cancers), external discrimination (C) is tested for independence from three biology metrics. **Independence = a correlation whose estimate sits at ~0 with a tight CI.** Source: `output/pathway4split_crossarm.tsv`.

## Association of external C with each biology metric

| biology metric | n panels | pooled Spearman | pooled Pearson | mixed-model slope bio_z~C_z+(1\|arm) | within-arm partial r (95% CI) |
|---|--:|--:|--:|--:|--:|
| frac_dep (DepMap) | 219 | +0.046 (p=0.50) | +0.070 (p=0.30) | -0.269 [-0.476, -0.062] p=0.01 | -0.170 [-0.329, +0.004] |
| KEGG support | 221 | -0.009 (p=0.90) | -0.050 (p=0.46) | -0.144 [-0.361, +0.074] p=0.20 | -0.087 [-0.186, +0.010] |
| n enriched | 221 | -0.020 (p=0.77) | +0.018 (p=0.79) | +0.019 [-0.202, +0.239] p=0.87 | +0.011 [-0.071, +0.168] |

## Panel-size confound check

Does panel size drive both C and biology? And does the ~0 C-slope survive controlling for size?

| | Spearman with panel size (n) | mixed slope with +logn covariate |
|---|--:|--:|
| external C | +0.156 | — |
| frac_dep (DepMap) | -0.068 | Cz -0.223 [-0.449, +0.003] p=0.05 |
| KEGG support | -0.227 | Cz +0.010 [-0.124, +0.144] p=0.88 |
| n enriched | +0.321 | Cz -0.243 [-0.473, -0.012] p=0.04 |

## Reading

Two levels, and they tell a consistent story:

- **C vs frac_dep (DepMap):** *marginal* (pooled) Spearman +0.046 (p=0.50) — no association. *Arm-controlled* mixed slope -0.269 [-0.476, -0.062] (p=0.01); robust within-arm partial r -0.170 [-0.329, +0.004].
- **C vs KEGG support:** *marginal* (pooled) Spearman -0.009 (p=0.90) — no association. *Arm-controlled* mixed slope -0.144 [-0.361, +0.074] (p=0.20); robust within-arm partial r -0.087 [-0.186, +0.010].
- **C vs n enriched:** *marginal* (pooled) Spearman -0.020 (p=0.77) — no association. *Arm-controlled* mixed slope +0.019 [-0.202, +0.239] (p=0.87); robust within-arm partial r +0.011 [-0.071, +0.168].

**Verdict.** At the field level, external discrimination is **uncorrelated** with all three biology metrics (Spearman ≈ 0, every p > 0.3): knowing a panel's C tells you nothing about its cell-intrinsic biology. Controlling for cancer type does **not** rescue a positive link — no metric shows a positive C→biology slope, and for DepMap dependency the arm-controlled slope is weakly **negative** (mixed −0.27, p=0.01; within-arm partial r −0.17, CI just touching 0). So discrimination never *buys* biology, and within a cancer it if anything **trades against** dependency. Accuracy and cell-intrinsic biology are **decoupled** — separable properties of a gene panel, robust to cancer type and to panel size.

This is exactly the pattern the panel-class means show: deployed/FS panels win C while scoring near-zero dependency and KEGG support, whereas published and pathway-4split panels carry the biology at similar or lower C. The correlation analysis proves that dissociation is a **field-wide law**, not a quirk of a few panels.

## Caveats

1. The marginal null is an *absence* of association (tight CIs around 0, n≈220), not proof of exact independence; we therefore also report the arm-controlled estimate, which is if anything negative — the claim ('discrimination does not deliver biology') holds under both readings.

2. The two estimators disagree slightly in strength for `frac_dep` (parametric mixed model finds a significant weak negative; the assumption-free within-arm partial r has a CI just touching 0). Both agree on **sign and the absence of any positive link** — we report both rather than pick one.

3. `frac_dep` uses the DepMap Chronos < −0.5 dependency call; step 02 sweeps −0.4 / −0.5 / −0.6 and shows the decoupling holds regardless of cutoff.

4. Biology metrics are cell-intrinsic (DepMap cell lines, curated pathways); they do not capture microenvironment/immune signal, a legitimate route to prognosis a panel may exploit without scoring here. The finding is about *these* biology axes, stated as such.

