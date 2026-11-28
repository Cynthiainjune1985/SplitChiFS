# Why prognostic accuracy and cancer-cell dependency are decoupled

`dissociation/` establishes **that** external discrimination is uncorrelated with DepMap dependency
across the competitive field. This folder asks **why**, and tests two candidate explanations against
each other on 161 panels over 19 tumour types.

Both hypotheses were specified before the tests were run. The more attractive one is not supported.

> **Numbers regenerated 2026-08-13** after five upstream corrections (training cohorts counted as
> external in three arms; two of our own MESO panels sitting in the published class; four frozen
> deployed panels unpinned; CESC/SKCM missing their six selectors; the arm set decided independently
> by six scripts). Step 03 was added at the same time and it **overturns one claim made below** —
> see *How strong is the mechanism, really?*

---

## H1 — the microenvironment explanation. **Not supported.**

*If prognostic signal in bulk tumours were largely stromal/immune, a cell-line dependency screen
would be structurally blind to it, and the null would be explained.*

Mean Spearman correlation between each panel's risk score and three tissue axes, held-out samples,
16 arms (`output/panel_loadings_by_kind.tsv`):

| panel kind | n | stromal | immune | **proliferation** |
|---|--:|--:|--:|--:|
| published | 47 | 0.035 | 0.051 | **0.272** |
| deployed | 31 | 0.100 | 0.032 | **0.137** |
| FS-method | 66 | 0.098 | 0.052 | **0.145** |
| pathway-4split | 17 | **0.200** | 0.048 | 0.110 |

The pathway-seeded row is the one exception and it is worth naming: those panels load *more* on
stroma (0.200) than on proliferation (0.110). Every other class does the reverse.

**Every panel class loads on tumour proliferation more than on stroma or immune content.** The
prognostic axis in these cohorts is not predominantly microenvironmental, so "cell-intrinsic assays
cannot see it" is the wrong explanation. Reported because it was the hypothesis this folder was built
to test.

*(The `tme_minus_prolif` column in step 01 compares the max of two axes against one and flatters the
microenvironment side. Ignore it; the table above is the honest comparison.)*

## H2 — two routes to prognosis. **Supported.**

*Prognosis is reachable either through proliferation — whose genes are essential in cell lines by
construction — or through routes that do not touch them. Both give similar C, so C cannot indicate
which route a panel took.*

**Dependency content is a function of proliferation loading** (`output/mediation.tsv`):

| relationship | ρ | p | n |
|---|--:|--:|--:|
| frac_dep ~ proliferation loading, pooled | **+0.369** | 8e-06 | 139 |
| frac_dep ~ proliferation loading, **within-arm z** | **+0.383** | 1e-05 | 124 |
| frac_dep ~ stromal loading | −0.259 | 0.002 | 139 |
| KEGG support ~ proliferation loading | +0.106 | 0.21 | 139 |

The within-arm result is the load-bearing one: it survives centring inside each tumour type, so it is
not a between-cancer artefact. By quartile of loading (`output/loading_quartiles.tsv`):

| loading quartile | n | frac_dep | KEGG support | ext C |
|---|--:|--:|--:|--:|
| Q1 (low) | 35 | 0.035 | 0.353 | 0.584 |
| Q2 | 35 | 0.047 | 0.275 | 0.607 |
| Q3 | 34 | 0.037 | 0.348 | 0.653 |
| **Q4 (high)** | 35 | **0.180** | 0.395 | 0.630 |

Dependency content rises **5-fold** from lowest to highest loading quartile. External C does not —
it peaks in Q3 and falls in Q4.

**The condition that permits a decoupling.** Within a tumour type, discrimination is **independent**
of loading (ρ = −0.122, p = 0.18), so a panel can reach good C at essentially any loading. That is
*why* C carries no information about dependency (C ~ frac_dep: ρ = +0.091, p = 0.32 — the decoupling
itself, reproduced here). This is cleaner than the previous version of this file reported: the
within-arm C–loading association is now frankly null rather than weakly negative, which is what the
argument needs.

> **Simpson reversal — report it, do not hide it.** Pooled across arms, C and proliferation loading
> are *positively* correlated (ρ = +0.359, p = 4e-05); within arm they are *negatively* correlated
> (ρ = −0.192, p = 0.03). The pooled positive is driven by tumour types where proliferation is both
> the dominant prognostic axis and easy to predict. Any statement about C and loading must specify
> which level it refers to.

**Mediation** (mixed model, arm as random effect, all variables z-scored within arm;
`output/mediation_mixed.tsv`):

| model | term | coefficient | p |
|---|---|--:|--:|
| frac_dep ~ C | C | −0.197 | 0.030 |
| frac_dep ~ C + loading | C | **−0.165** | 0.053 |
| frac_dep ~ C + loading | **proliferation loading** | **+0.355** | 3e-05 |

Adding loading attenuates the C-slope and removes its significance, while loading itself is a far
stronger predictor. **Do not quote this as evidence of mediation** — see step 03, which puts a
confidence interval on it and finds the mediation does not survive.

---

## How strong is the mechanism, really? (step 03)

Steps 01–02 argue from three correlations: dependency tracks loading, C does not, therefore C
carries no information about dependency. Step 03 attacks that argument two ways — by putting a
confidence interval on the mediation, and by testing the "two routes" claim directly instead of
inferring it. One claim survives and is strengthened; one does not survive and is withdrawn.

### Withdrawn: the mediation does not survive a proper interval

Step 02's "adding loading attenuates the C-slope" is coefficient attenuation, which is not an effect
size and has no uncertainty attached. Estimating the indirect path C → loading → frac_dep explicitly,
with a **cluster bootstrap over arms** (panels inside an arm share a cohort, a training fold and a
candidate pool, so resampling panels would understate the uncertainty):

| path | estimate | 95% CI |
|---|--:|---|
| a: C → loading | −0.116 | — |
| b: loading → frac_dep (\| C) | +0.382 | — |
| total: C → frac_dep | −0.208 | [−0.524, +0.096] |
| direct: C → frac_dep (\| loading) | −0.163 | [−0.500, +0.106] |
| **indirect: C → loading → frac_dep** | **−0.044** | **[−0.184, +0.064]** |
| proportion mediated | 0.21 | [−1.47, +2.66] |

**Every interval straddles zero.** With only 9 arms carrying enough panels for a within-arm estimate,
the mediation is not estimable at this sample size. The point estimate still says ~21% mediated; the
data cannot distinguish that from 0% or from 100%. Any statement of the form "loading explains X% of
the decoupling" is unsupported.

### Strengthened: the two-routes claim, tested directly

The claim that matters is that **two panels can reach the same discrimination by different routes and
carry different dependency content**. Steps 01–02 never test that pairing. Step 03 does: within each
arm, take every pair of panels whose external C differs by ≤ 0.02 — same tumour, same discrimination —
and ask whether the higher-loading member of the pair is the more dependency-rich one.

| quantity | value |
|---|---|
| matched-C pairs (\|ΔC\| ≤ 0.02), 9 arms | **246** |
| ρ(Δloading, Δfrac_dep) | **+0.459**, p = 3e-14 |
| pairs where both panels have frac_dep = 0 | 144/246 |
| higher-loading panel is the more dependency-rich one | **77/102** informative pairs, p = 2e-08 |
| mean Δfrac_dep, higher- minus lower-loading | **+0.060** |

This is the mechanism stated as a testable prediction and confirmed. Holding discrimination fixed,
loading still determines dependency content — so equal-C panels genuinely differ in what they are
made of. The 144 tied pairs are worth noting rather than hiding: in most matched pairs *neither*
panel carries any dependency at all, which is itself the point — dependency-free prognosis is the
common case, not the exception.

### Not the explanation: panel size

A larger panel has more chances to include an essential gene, so size is the obvious confounder.
Within arm, it runs the *wrong* way and does not displace loading:

| model | size | loading |
|---|--:|--:|
| frac_dep ~ size | −0.225 | — |
| frac_dep ~ size + loading | −0.217 | **+0.396** |

### What step 03 changes about what you can say

**Say:** *Dependency content is set by how strongly a panel loads on tumour proliferation, and this
holds with discrimination held fixed — among panels matched on external C within a tumour type, the
higher-loading panel is the more dependency-rich one in 77 of 102 informative pairs (ρ = +0.46,
p = 3e-14). Because discrimination is itself independent of loading within a tumour type (ρ = −0.12,
p = 0.18), C carries almost no information about whether a panel's genes are cancer-cell
dependencies.*

**Do not say:** that loading *mediates* a C → dependency effect, or quote a proportion mediated. With
9 arms the indirect effect is −0.044 [−0.184, +0.064] and the analysis cannot support it.

**Reach.** The matched-pair test covers 9 arms and 102 informative pairs, not all 19 arms — the
loading step needs a held-out set large enough to score, and several arms are too small. This is a
result about the arms where it can be measured, and should be reported that way.

---

## Is it a cell-cycle tautology? (step 04) — **no**

The strongest objection to everything above: proliferation is scored from hallmark E2F / G2M / MYC /
mitotic-spindle sets, and those are exactly the genes DepMap calls **common-essential** — required by
any dividing cell line. On that reading "dependency content is set by proliferation loading" reduces
to *panels containing cell-cycle genes contain essential genes*, which is definitional and says
nothing about cancer biology. H2 above concedes the point in passing ("essential in cell lines **by
construction**").

Step 04 splits the dependency call in two and redoes the mechanism on each, from the raw Chronos
matrix (1,178 cell lines x 17,916 genes):

* **common-essential** — depleted in ≥90% of lines, whatever the lineage. 1,025 genes. Hitting one
  says the panel contains housekeeping machinery.
* **selective** — a dependency that is *not* common-essential. The kind a targeted therapy is built
  on, and what "our panel reveals cancer biology" is supposed to mean.

**First, a number worth reporting on its own:** across 259 panels in 19 arms, **70% of all dependency
calls are common-essential**. The `frac_dep` column used throughout this package is mostly
housekeeping, not selective vulnerability. Any paper quoting `frac_dep` should say so.

**The mechanism survives on selective dependencies alone** (within-arm z, 96 panels, 8 arms):

| dependency kind | ≥80% cut | ≥90% cut | ≥95% cut |
|---|--:|--:|--:|
| all dependencies (as published) | +0.423 (2e-05) | +0.423 (2e-05) | +0.423 (2e-05) |
| common-essential only | +0.334 (9e-04) | +0.323 (0.0013) | +0.384 (1e-04) |
| **selective only** | **+0.284 (0.005)** | **+0.321 (0.0015)** | **+0.369 (2e-04)** |

And in the matched-C pair test — panels in the same arm whose external C differs by ≤0.02:

| dependency kind | higher-loading panel is richer | p |
|---|---|--:|
| all dependencies | 81/107 informative pairs | 9e-09 |
| common-essential only | 70/90 | 1e-07 |
| **selective only** | **43/61** | **3e-05** |

The effect is roughly as strong for selective dependencies as for common-essential ones, at every
threshold. So the relationship is **not** an artefact of cell-cycle genes being trivially essential:
panels that load on proliferation also carry more of the lineage-restricted, therapeutically
interesting dependencies, and they do so at matched discrimination.

**What this licenses.** The mechanism can be stated without the tautology caveat: *a prognostic
panel's dependency content — including its selective, non-housekeeping dependencies — is set by how
strongly it loads on tumour proliferation, and this holds with discrimination held fixed. Because
discrimination is itself independent of loading within a tumour type, C carries almost no information
about whether a panel's genes are cancer-cell vulnerabilities.*

**What it does not fix.** The reach is unchanged and is the main limit: 8 arms for the correlation,
11 for the matched pairs, out of 19. And the split depends on the common-essential definition — the
90% cut is conventional, which is why all three are reported.

---

## What this licenses saying

**Defensible:** *Dependency content of a prognostic panel is set largely by how strongly it loads on
tumour proliferation (ρ = +0.38 within arm; 5-fold across loading quartiles). Because discrimination
within a tumour type is close to independent of that loading, prognostic accuracy carries almost no
information about whether a panel's genes are cancer-cell dependencies.*

This reframes a panel with `frac_dep ≈ 0` — including the deployed panel at 0.024 — not as
biologically hollow but as **having reached prognosis by a non-proliferation route**.

**Not defensible from these data:** that the alternative route is microenvironmental (H1 fails); that
loading fully explains the decoupling (mediation is partial); or any causal claim — every
relationship here is correlational.

## Limits

1. **Correlational.** Loading, dependency and C could all follow from an unmeasured property of the
   genes; nothing here is an intervention.
2. **Effect sizes are moderate.** ρ = +0.38 is a tendency, not a law; individual panels deviate.
3. **Held-out sets are small in several arms** (15–30 patients), so per-arm loadings are noisy. The
   pooled and within-arm-z estimates carry the result; single-arm values should not be quoted.
4. **Proliferation is scored from hallmark E2F / G2M / MYC / mitotic-spindle sets** and stromal /
   immune from MCPcounter markers — signature-based, not deconvolution with a matched reference.
5. **Bulk expression** cannot separate a gene expressed by tumour cells from the same gene expressed
   by stroma; the loadings are associations at the sample level.

## Reproduce

```bash
cd decoupling_mechanism
python scripts/01_panel_loadings.py       # -> output/panel_loadings*.tsv
python scripts/02_mediation.py            # -> output/mediation*.tsv, loading_quartiles.tsv
python scripts/03_mechanism_strength.py   # -> output/mechanism_strength.tsv, matched_c_pairs.tsv
python scripts/04_selective_dependency.py # -> output/selective_dependency.tsv, selective_by_panel.tsv
```

Step 04 reads `../reference/depmap/CRISPRGeneEffect.csv` directly (~430 MB, ~2 min).

Inputs: `../data/<ARM>/` expression + splits, `../reference/hallmark_msigdb2020.gmt`,
`reference/mcpcounter_genes.txt` (Becht et al., *Genome Biology* 2016),
`../biology_calibrated/output/biology_by_panel.tsv`, `../output/pathway4split_crossarm.tsv`.
