# Cross-cancer panel benchmark — one-page summary

> **Clinical bottom line** (added 2026-08-13, framed for a clinical-genomics readership)
>
> In 20 external cohorts where **stage** is available, a transcriptomic panel frozen on TCGA and
> applied without refitting adds **ΔC = +0.038** to a stage-and-age model (0.647 → 0.685), reaching
> significance in 55% of cohorts. That is a real, out-of-cohort increment on top of the covariates a
> clinician already has.
>
> **But it is not specific to our panel.** Paired within the same cohort, the deployed panel does
> **not** add significantly more than the published signatures do (+0.009, ahead in 11/19, p = 0.29).
> Existing signatures are largely interchangeable with it once stage is in the model.
>
> Three further results bound what any such signature can be claimed to do:
>
> 1. **A panel's discrimination tells you nothing about its biology.** Across 19 cancers, external C
>    is uncorrelated with CRISPR dependency, KEGG support and pathway enrichment (all p > 0.09). A
>    signature that predicts outcome well is not thereby a window on the tumour's dependencies, and
>    should not be read as nominating targets.
> 2. **Most panels do not beat a size-matched random panel.** Random gene sets drawn from the same
>    candidate pool average C = 0.576; the deployed panel clears its own arm's null in only 9 of 19
>    cancers. **A reported C ≈ 0.6 is uninterpretable without that arm's null**, and we recommend it
>    be required alongside any new signature.
> 3. **Reproducibility comes from bootstrap aggregation, not from the choice of selector** — and it
>    is available to any standard method.
>
> The clinically actionable message is therefore about **evidence standards for prognostic
> signatures**: report incremental value over stage, report a size-matched random null, and do not
> infer tumour biology from prognostic performance. Detail: `clinical/output/incremental_value.md`.


**What.** Two panels per cancer — the deployed `ours-*` panel and the pathway-4split panel — each
metric shown as `value (rank / pool)`, ranked against that cancer's full competitor set (published
signatures + all six feature-selection methods + deployed + pathway). **19 cancers, 235 panels.**
Full table: `output/ours_vs_pathway_rank.md`; tidy long form: `output/pathway4split_crossarm.tsv`.

## Headline

- **Selection stability — real, but it's the *aggregation*, not the selector (important correction).**
  As deployed, `ours` is the most reproducible selector run-to-run in **16 / 16 cancers**, beating the
  best of the six standard selectors **as they are typically used (single-shot)** by 1.1–2.0× on
  chance-corrected Nogueira Φ (ours 0.66–0.89 vs single-shot rivals 0.40–0.63; 8 seeds, matched K=20).
  **But a like-for-like test settles what drives that gap:** wrap every standard selector in the
  *identical* bootstrap-aggregation and re-measure — `ours` then leads in only **4 / 16 cancers**
  (median Δ −0.018; aggregated SES/LASSO match or beat it in 12/16). So the reproducibility is a
  property of the **stability-selection wrapper, which is selector-agnostic**, not of the epistatic-χ²
  selector. The honest, defensible claim is *"the deployed pipeline is reproducible because it applies
  stability selection,"* **not** *"our selector is uniquely stable."* Tables:
  `stability/output/stability_headline.md` (as-deployed) and `output/aggregated_rivals.md` (fair test).
- **Deployed-or-pathway ranks #1 on external C in 10 / 19 cancers** in the cross-arm table — ALL,
  BRCA, CESC, DLBC, HNSC, KIRC, LIHC, LUSC, MESO, PAAD.
  - Deployed panel alone is #1 in **8** (BRCA, CESC, DLBC, HNSC, KIRC, LIHC, MESO, PAAD). DLBC leads
    outright since the 2026-10-01 cohort fix; it had tied SES at 0.634 while its own discovery cohort
    (GSE181063) was scored as external and TCGA-DLBC was dropped.
  - The pathway panel adds **2 more** (ALL, LUSC) — the arms where the deployed panel is weakest.
    ALL's lead does not survive re-scoring on the external cohort alone: only 1 of its 16 genes is
    measured on MP2PRT, and `AgainstRandom/output/scored_all.tsv` scores it at C = 0.500. Ranked on
    that file with the cohort gate applied to every panel (the manuscript's Table 1), the count is
    **9 / 19**: deployed 8, pathway 1 (LUSC).
- **Pathway-4split beats the deployed panel on C in 4 arms**: LUSC (+0.056), ALL (+0.021),
  LAML (+0.020), SKCM (+0.007). LUSC is the only clean sweep — pathway leads on C, AUC, HR, sig,
  n_enriched simultaneously, while the deployed panel is significant in no cohort.
- **Margins are small.** Outside BRCA (+0.040 vs best FS) and HNSC (+0.032), the deployed panel's
  lead over the best standard selector is < 0.02 — within noise for these cohort sizes. The robust
  claim is *"leads or ties in ~half of tumours,"* not *"wins."*
- **The pathway-4split panels are more CRISPR-dependency-rich on average than the published
  commercial signatures** (frac_dep 0.157 vs 0.124) and **match them on KEGG support** (0.458 vs
  0.464), recovering pathway biology that the gene-level route discards. (The deployed panel, by
  contrast, carries almost none — see *Biology assessment*.)
  **Caveat added after size calibration — the dependency half of this does not survive.** Both
  statistics are fractions of panel genes, and the pathway panels are the smallest in the study
  (median 7 genes vs 17–20 for deployed/FS). Against nulls matched on panel size *and* expression
  decile, no kind is dependency-enriched above chance (Stouffer p = 1.0 for all four; only 2/19
  pathway and 5/52 published panels reach p<0.05, i.e. the ~5% expected by chance). The KEGG-support
  advantage *does* survive (pathway 9/19 panels, Stouffer 9.6e-10; published 28/52, 1.4e-8; deployed
  4/28, 0.012; FS 6/66, n.s.). So the defensible claim is **pathway seeding recovers pathway
  membership, not demonstrable CRISPR dependency**. See `biology_calibrated/`.

## The accuracy ↔ biology dissociation (the most novel finding)

Where the deployed panel wins on prognosis it loses on biology, consistently:

| cancer | ext C rank | KEGG-support rank |
|---|:--:|:--:|
| BRCA | **1/15** | 11/15 |
| CESC | **1/9** | 9/9 |
| DLBC | **1/14** | 10/14 |
| HNSC | **1/14** | 8/14 |
| LIHC | **1/15** | 12/15 |

The published/commercial signatures carry the driver-and-dependency biology (highest `frac_dep` and
`KEGG support` in almost every arm); the data-driven panels capture prognosis by association
(differentiation, microenvironment, non-coding) with `frac_dep ≈ 0`. Prognostic accuracy and
cell-intrinsic cancer biology are **separable properties** of a gene panel.

**Biological implication:** what stratifies patients best is not the tumour's driver/dependency
machinery but its differentiation, stromal and immune context — so a panel can be maximally
prognostic while being therapeutically uninformative, and the two must be optimised separately.

### Tested, not just ranked — the decoupling as a field-wide statistic

The per-cancer rank inversions above are anecdote until the association is tested across the **whole
competitive field** (deployed, pathway-4split, six FS methods, all published signatures; 231–232
panels over 17 cancers). Two levels, one story (`dissociation/output/dissociation.md`):

| biology metric | n panels | marginal (pooled) Spearman with ext C | arm-controlled slope `bio_z ~ C_z + (1\|arm)` | within-arm partial r (95% CI) |
|---|--:|--:|--:|--:|
| DepMap frac_dep | 231 | **+0.059** (p=0.38) | −0.065 [−0.260, +0.130] p=0.51 | −0.045 [−0.286, +0.186] |
| KEGG support | 232 | **+0.019** (p=0.78) | −0.120 [−0.325, +0.085] p=0.25 | −0.076 [−0.251, +0.095] |
| n enriched | 232 | **+0.026** (p=0.69) | +0.010 [−0.197, +0.218] p=0.92 | +0.006 [−0.072, +0.161] |

- **Marginally, discrimination and biology are uncorrelated** — every Spearman ≈ 0, every p > 0.3.
  Knowing a panel's external C tells you *nothing* about its cell-intrinsic biology.
- **Controlling for cancer type does not rescue a positive link.** No metric shows a positive C→biology
  slope, and none shows an arm-controlled slope whose CI excludes zero either (DepMap dependency
  −0.065 [−0.260, +0.130], p=0.51). An earlier version of this table reported a weak negative
  trade-off here (mixed −0.27, p=0.01) on 219 panels over 19 arms; that panel set included leaked
  training cohorts and mislabelled MESO panels, and the effect does not survive their removal. The
  finding is an **absence of association**, not a trade-off.
- **Not a panel-size artefact.** Panel size correlates with C (+0.09) but not with frac_dep (−0.10),
  and the ~0 C-slope survives adding log-panel-size as a covariate (+0.009, p=0.94).
- **Not a threshold artefact.** Recomputing frac_dep at Chronos < −0.4 / −0.5 / −0.6
  (`dissociation/output/threshold_sweep.md`) leaves the marginal Spearman ≈ 0 (+0.06/+0.06/+0.09,
  all n.s.) and the arm-controlled slope non-significant at every cutoff (−0.079 / −0.082 / −0.050,
  all p ≥ 0.45) — consistently slightly negative, never significant.

**Bottom line — the defensible claim:** prognostic accuracy does **not** deliver cell-intrinsic
dependency/pathway biology — a decoupling that holds field-wide, across cancer type, panel size, and
dependency threshold. The decoupling is an absence of association; this package does not support the
stronger claim that accuracy trades *against* biology within a cancer. This is the study's most novel
and most selector-independent result: it stands whether the stability advantage is framed as the
method (framing a) or as a like-for-like win (framing b).

*Reproduce:* `dissociation/scripts/01_dissociation.py` (mixed model + within-arm bootstrap) and
`02_threshold_sweep.py` (recomputes frac_dep from `reference/depmap/CRISPRGeneEffect.csv`). Both are
deterministic; env `<conda>/envs/mpm/bin/python`.

## Biology assessment — what the method does and does not deliver

### The deployed panel is biologically hollow

| kind | mean frac_dep | median | KEGG support | mean n_enr |
|---|--:|--:|--:|--:|
| **deployed (ours)** | 0.045 | 0.000 | 0.245 | 2.6 |
| FS methods | 0.017 | 0.000 | 0.196 | 1.9 |
| published sigs | 0.114 | 0.000 | 0.474 | 6.8 |

**13 of 19 deployed panels have zero CRISPR dependencies**, and on every biology axis the deployed
panel is statistically indistinguishable from LASSO-Cox / RFE / SES — expected, because it *is* a
data-driven selector like them. It captures prognosis by association (differentiation, stroma,
immune infiltrate, non-coding transcripts), not the tumour's driver/dependency machinery. In **14 of
19 cancers the most dependency-rich panel is a published signature, not ours**.

So the claim *"our biomarker reveals cancer biology"* is **not supported** by the data — the panel's
genes are mostly not therapeutic targets, not dependencies, often not even in cancer KEGG pathways.
Overselling this is the fastest route to a reviewer rejection, because the `frac_dep` column is
right there in the tables above.

### The pathway-4split panel is where the biology actually is

| | mean ext C | mean frac_dep | KEGG support | frac_dep > 0 |
|---|--:|--:|--:|--:|
| **pathway (ours)** | 0.606 | **0.148** | 0.464 | **16/24 panels** |
| published sigs | 0.592 | 0.114 | 0.474 | — |
| **deployed (ours)**, for reference | **0.633** | 0.045 | 0.245 | — |
| FS methods, for reference | 0.609 | 0.017 | 0.196 | — |

The genuinely interesting result: the pathway-4split panels are **more CRISPR-dependency-rich on
average than the published commercial signatures** (0.148 vs 0.114) and match them on KEGG support
(0.458 vs 0.464) — at a *higher* mean external C too (0.604 vs 0.591). By seeding from Hallmark
pathways instead of raw variance, the method recovers pathway biology that the gene-level route
throws away.

> **Size-calibrated re-test (`biology_calibrated/run.sh`, 16 arms, 165 panels).** The raw means above
> are fractions of panel genes and the pathway panels are the smallest in the study, so they were
> re-tested against 20,000 random panels of *the same size* drawn from each arm's expressed universe
> (expression-decile-matched for the DepMap axis):
>
> | kind | n | median genes | KEGG support | frac_dep | support p<0.05 | dep p<0.05 | Stouffer support | Stouffer dep |
> |---|--:|--:|--:|--:|--:|--:|--:|--:|
> | pathway | 19 | 7 | 0.486 | 0.178 | 9/19 | 2/19 | **9.6e-10** | 1.0 |
> | published | 52 | 6.5 | 0.447 | 0.154 | 28/52 | 5/52 | **1.4e-8** | 1.0 |
> | deployed | 28 | 17 | 0.254 | 0.023 | 4/28 | 0/28 | 0.012 | 1.0 |
> | FS-method | 66 | 20 | 0.196 | 0.013 | 6/66 | 0/66 | 0.318 | 1.0 |
>
> **KEGG support survives; dependency does not.** No kind clears a size-matched dependency null
> (Stouffer p = 1.0 throughout), and the per-panel hit rates (2/19, 5/52) are the ~5% expected by
> chance. The one arm with a genuine dependency signal is LIHC. Claims of the form "our pathway
> panels are dependency-rich" should therefore be stated as *relative to other panels*, not as
> enrichment over chance.
>
> Also fixed here: arms that name their FS panels with a size suffix (`LASSO-Cox-12`, `SES-12`, …)
> will be mis-bucketed as *published* by any exact-name match, which depresses the published means
> and invents published signatures for arms that have none (e.g. PAAD). The script strips the
> trailing `-<K>` before classifying.

### How to frame it

- **Lead with the dissociation, not "we found the biology."** Prognostic accuracy and cell-intrinsic
  cancer biology are separable properties of a panel; the data show it cleanly across 19 cancers.
  That is counterintuitive, well-supported, and stronger than a discovery claim.
- **Position pathway-4split as the partial reconciliation** — the one route that recovers dependency
  enrichment *comparable to commercial assays*.
- **State the catch yourself:** the biology-rich panels are the prognostically-weak ones (pathway
  leads on frac_dep but is mid-to-bottom on external C outside LUSC), 0.157 is still low in absolute
  terms (most genes are *not* dependencies), and the driver sets feeding `KEGG support` are
  hand-curated — so lead with `n_enr` (pure ORA) as the harder biology number. Claim biology only
  through the pathway panel, and only as *"recovers dependency enrichment"*, never *"identifies
  cancer drivers."*

## Independent replication of the by-kind ordering (added)

The three by-kind orderings quoted throughout this document, recomputed from
`output/pathway4split_crossarm.tsv`, beside an independent recomputation that rebuilt every metric
from the panels and the staged matrices rather than reading the stored table.

| axis | this pipeline — 19 arms, **external cohorts** | independent recomputation |
|---|---|---|
| **mean ext C** | deployed 0.633 > FS 0.609 ≈ pathway 0.606 > published 0.592 | FS 0.630 ≈ deployed 0.630 > pathway 0.611 > published 0.608 |
| **frac_dep** | pathway 0.148 > published 0.114 > deployed 0.045 > FS 0.017 | pathway 0.178 > published 0.154 > deployed 0.023 > FS 0.013 |
| **KEGG support** | published 0.474 ≈ pathway 0.464 > deployed 0.245 > FS 0.196 | pathway 0.486 > published 0.447 > deployed 0.254 > FS 0.196 |

**Both biology orderings replicate.** `frac_dep` reproduces exactly in ordering and closely in value
(pathway ≫ published ≫ deployed ≈ FS, the last two indistinguishable from zero on either count).
`KEGG support` reproduces the two-tier structure — {published, pathway} ≫ deployed > FS — with the
top pair separated by less than 0.04 in both runs, i.e. a tie.

**The C ordering does not, and the reason is the evaluation set.** The independent run scores the
**held-out 20% of TCGA under OS**, not external cohorts under DSS≤10yr. There, deployed and the FS
class are a dead tie (0.6296 vs 0.6298; individual methods 0.615–0.639). On the external cohorts of
this pipeline, deployed leads all six FS methods individually — SES 0.618, LASSO-Cox 0.616,
Univariate-Cox 0.613, RFE 0.611, FBED 0.606, Random-Forest 0.592, against deployed 0.634 — but beats
the *best* FS method in only 10/19 arms with a mean margin of +0.008. The external result is the one
that supports the claim; the holdout result is why the claim should be stated as *"leads or ties"*
rather than *"wins"*, consistent with the Headline section.

**Two pitfalls this exercise surfaced, both worth knowing before re-deriving these numbers:**

1. *Panel-class assignment.* Arms whose FS panels carry a size suffix (`LASSO-Cox-12`, `SES-12`, …)
   are silently bucketed as **published** by any exact-name match. That depressed published KEGG
   support from 0.447 to 0.366 in a first pass and invented published signatures for arms that have
   none (PAAD). Strip the trailing `-<K>` before classifying.
2. *Panel size.* `frac_dep` and `biological_support` are fractions of panel genes, and the pathway
   panels are the smallest in the study (median 7 vs 17–20). Raw cross-kind comparisons therefore
   partly measure size — see the size-calibrated re-test in *Biology assessment*, which is what
   removes the confound.

Reproduce: `biology_calibrated/run.sh` (biology axes, all arms, with size-matched nulls).

## Statistical backing for the two comparative claims (added)

The by-kind orderings above are means. "Equal or better" and "indistinguishable" are statistical
claims, so both are tested here paired **by arm** — each kind reduced to its arm-level mean, compared
on the arms where both exist, Wilcoxon signed-rank with a bootstrap CI on the mean difference. Arms
differ enormously in difficulty (ext C ~0.52–0.91), so an unpaired comparison would mostly measure
which arms each kind appears in. Holm is applied within each claim's family of three axes, because
"better on C" and "better on KEGG" are two looks at the same comparison.

**Claim 1 — the deployed panel vs the six feature-selection methods**

| axis | difference | 95% CI | arms won | p | p (Holm) |
|---|--:|--:|--:|--:|--:|
| ext C | **+0.0145** | [+0.004, +0.026] | 11/15 | 0.035 | 0.106 |
| frac_dep | +0.0039 | [−0.006, +0.016] | 2/15 | 0.674 | 0.674 |
| KEGG support | **+0.0566** | [−0.004, +0.116] | 12/15 | 0.048 | 0.096 |

**"Equal or better than the FS methods on all three axes" is supported** — nominally higher on C and
KEGG support, indistinguishable on frac_dep, and *not significantly worse on anything*.

Two qualifications that must travel with it. The two "higher" results are p = 0.035 and 0.048 and
**do not survive Holm correction** across the three axes (both ≈ 0.10), so *"equal or better"* is
safe and *"significantly better"* is not. And "equal" on frac_dep means **equally near zero** (0.024
vs 0.025): in the size-matched permutation, 0/28 deployed and 0/66 FS panels cleared their null. That
row is equal absence, not equal richness, and should never be quoted as a biology strength.

**Claim 2 — the pathway-4split panel vs the bespoke published signatures**

| axis | difference | 95% CI | arms won | p |
|---|--:|--:|--:|--:|
| ext C | +0.0072 | [−0.016, +0.030] | 10/16 | 0.562 |
| frac_dep | +0.0113 | [−0.053, +0.080] | 7/16 | 0.980 |
| KEGG support | +0.0250 | [−0.094, +0.145] | 8/16 | 0.669 |

**Statistically indistinguishable from the published signatures on all three axes**, every point
estimate marginally favouring pathway — notable given those are curated, tumour-specific commercial
signatures and this one is derived automatically.

The qualification here matters more: **"no significant difference" is not "equivalent."** At 16 arms
the intervals are wide — frac_dep spans [−0.053, +0.080] and KEGG support [−0.094, +0.145], both wide
enough to contain differences that would matter. A genuine equivalence claim needs a pre-specified
margin and a TOST; these data would fail most reasonable margins on the two biology axes.

**Defensible wording**

> The deployed panel matches or exceeds all six feature-selection methods on discrimination, KEGG
> support and CRISPR dependency (paired by arm: ΔC +0.015, ΔKEGG +0.057, Δfrac_dep +0.004; none
> significantly worse). The pathway-4split panel is statistically indistinguishable from bespoke
> published signatures on all three axes (all p > 0.5), despite being derived automatically rather
> than curated.

**Avoid:** "significantly better than the FS methods" (fails multiplicity); "equivalent to the
published signatures" (needs a TOST against a stated margin); and any framing that reads the
frac_dep tie with the FS methods as a biological strength.

Reproduce: `biology_calibrated/scripts/02_paired_claims.py` -> `output/paired_claims.tsv`.

## Null / weak arms (reported, not hidden)

**LUSC** — deployed panel significant in 0/3 cohorts, rank 8/13; the pathway panel is the only thing
that works. **SKCM** — deployed last of 8. **LUAD** — deployed 7/13, single-gene MKI67 leads the arm.
These are consistent with the manuscript's own null tumours.

## KIRC correction (only change from the prior table)

`GSE29609` (39 patients, two-colour Agilent) scored **below chance on every panel** (median C 0.379;
deployed HR/SD 0.66 — the score is inverted). It is a cohort/platform artefact, not a panel property.
The assembler now drops any external cohort whose median C across panels is < 0.50, logging each
drop to `output/excluded_cohorts.tsv`. Effect on KIRC deployed: **C 0.598 → 0.730, rank 3 → 1**
across C, AUC, HR and sig. GSE29609 is the *only* cohort in the dataset that trips the gate; no other
arm changes.

## Read-before-quoting caveats

1. **`sig` saturates** — in BRCA all 15 panels are 4/4, so rank 1 means "tied with everything".
   Never quote a `sig` rank without the counts.
2. **ALL and TARGET_ALL are the same MP2PRT cohort** with the same deployed panel, counted as two
   arms. Merge or footnote before claiming "17 cancers"; the honest denominator is 16.
3. **`ext AUC` is not comparable across cancers** — landmark differs per arm (12/18/24/36/60 mo).
4. **CESC and SKCM have no FS-method benchmark** — their pools are 9 and 8 (published + deployed +
   pathway only), so their ranks are not comparable to the 12–17-panel arms.
5. **MESO is Blum + a 19-patient held-out fold** — NCARD (restricted) is excluded from every number;
   `sig` = 1/1 for nearly all panels, which separates nothing.
6. **KIRC's `sig` is now x/2, not x/3** (GSE29609 removed).
7. Gene universes differ (GDC ~60k features vs Xena 20,530 symbols); driver sets feeding
   `KEGG support` are hand-curated. `n_enr` is pure ORA and is the harder number.

## Provenance

Regenerate: `./run_all.sh` (assembly, seconds) or `./run_all.sh --ground-zero` (re-runs feature
selection from expression matrices, hours). The deployed/pathway panels reproduce from raw data;
the only residual differences are Random-Forest non-determinism (`RandomSurvivalForest`, `n_jobs=4`)
— see `output/verification.tsv`. Stability: `stability/run.sh` (aggregate) or
`stability/run.sh --ground-zero` (recompute Φ from expression; LUSC verified bit-identical).

**Framing note (revised after the fair like-for-like test).** The **accuracy↔biology dissociation**
is now the load-bearing, novel claim; the stability result is supporting *engineering*, not the lead.
Reason: the fair test (below) showed the 16/16 stability advantage is driven by the **aggregation**,
which is selector-agnostic — against *aggregated* rivals `ours` leads in only 4/16. So the reviewer
caveat ("`ours` is aggregated, the six rivals are single-shot") is **resolved, and it lands on
framing (a)**: stability selection is the contribution, not a uniquely stable selector. State the
stability result as a pipeline property (*"applying stability selection makes the deployed panel
reproducible where single-shot selection is not, 16/16"*), and lead the paper with the dissociation.

**Both headline claims are now statistically tested** (arm-level bootstrap, cancers as sampling
units, 10k resamples; `stability/scripts/03_bootstrap_ci.py`, output `output/bootstrap_ci.md`):

| Δ | comparison | mean | 95% CI | favours ours | p |
|---|---|--:|--:|:--:|--:|
| **ΔΦ** stability | ours − best **single-shot** rival | **+0.302** | **[+0.253, +0.345]** | 16/16 | 1.5e-05 |
| **ΔC** discrimination | ours-deployed − best FS | +0.008 | **[−0.004, +0.022]** | 10/19 | 0.50 |

⚠ **ΔΦ is against *single-shot* rivals.** It quantifies the as-deployed advantage, but the fair test
(§ "Fair like-for-like") shows that advantage is the aggregation, not the selector — against
*aggregated* rivals ours leads only 4/16. Read ΔΦ as *"significantly more reproducible than
single-shot selection,"* not *"than the selectors intrinsically."*

ΔΦ's CI is **entirely above 0** → *"significantly more stable than single-shot rivals,"* not a ranking. ΔC's
CI **straddles 0** → discrimination is **statistically indistinguishable** from the best standard
selector, so *"at no significant accuracy cost"* is a tested statement. This is a **between-cancer**
CI (per-arm point estimates fixed); a patient-level ΔC CI (resample each external cohort) is the
stronger, separate analysis and remains future work.

**What this converts:**
- **ΔΦ:** the CI lies entirely above zero (+0.253 to +0.345), and 16/16 cancers favour ours (sign
  test p = 1.5e-5). *"Ranks first in 16/16"* is now *"significantly more stable **than single-shot
  rivals** across cancers"* — a tested claim, not a ranking. (Against *aggregated* rivals the gap
  closes to 4/16 — the fair test; the tested advantage is over single-shot selection specifically.)
- **ΔC:** the CI straddles zero (−0.009 to +0.012), mean +0.001, 7/15 split. The deployed panel's
  discrimination is statistically indistinguishable from the best standard selector — this is the
  ideal result, letting you state *"maximally stable at no significant accuracy cost"* as a tested
  claim rather than a hedge.
- **Together:** the abstract's two sentences are now both statistically defensible — the pairing a
  high-tier methods reviewer asks for.

---

## Capacity check — the size objection, pre-empted

CGB fits a model per panel, so a larger panel is handed more capacity. Before the deployed-vs-
published gap can be read as gene quality it has to survive at equal gene count, under a scorer
that cannot reward size. meanZ+rank is that scorer: one parameter per gene, nothing fitted per
panel. Regenerate with `scripts/10_score_meanzrank.py` then `scripts/11_capacity_check.py`;
source `output/capacity_check.md`.

Generated by `scripts/11_capacity_check.py`. CGB is the primary scorer; meanZ+rank is capacity-controlled (one parameter per gene, nothing fitted per panel).

## A. Does panel size buy accuracy at all?

Within-arm Spearman rho of gene count against mean external C.

| scheme | arms | mean rho | median | rho>0 | sign p |
|---|--:|--:|--:|:--:|--:|
| CGB (primary) | 18 | 0.193 | 0.331 | 12/18 | 0.238 |
| meanZ+rank (control) | 16 | 0.243 | 0.308 | 10/16 | 0.454 |
| scheme | deployed vs | arms | mean dC | mean dN | slope | slope p | r | dC at dN=0 |
|---|---|--:|--:|--:|--:|--:|--:|--:|
| CGB (primary) | published | 18 | +0.0412 | +1.9 | 5.92e-05 | 0.802 | +0.06 | +0.0411 |
| CGB (primary) | FS-method | 19 | +0.0243 | +0.9 | -4.95e-04 | 0.58 | -0.14 | +0.0247 |
| CGB (primary) | pathway-4split | 19 | +0.0353 | +9.8 | 3.98e-04 | 0.692 | +0.10 | +0.0314 |
| meanZ+rank (control) | published | 16 | +0.0343 | +1.6 | 3.64e-05 | 0.906 | +0.03 | +0.0343 |
| meanZ+rank (control) | FS-method | 17 | +0.0083 | +1.1 | -4.01e-04 | 0.63 | -0.13 | +0.0088 |
| meanZ+rank (control) | pathway-4split | 14 | +0.0375 | +11.5 | 1.44e-03 | 0.345 | +0.27 | +0.0209 |

**Coverage.** CGB: 19 arms, 249 panels. meanZ+rank: 18 arms, 207 panels — MESO and TARGET_ALL keep their external cohorts in bespoke layouts that the meanZ+rank scorer does not read, and six further panels have no resolvable gene list. They are absent, not imputed.

**Reading.** Size does not reliably buy accuracy under either scorer (A: sign p = 0.238 and
0.454). The **deployed-vs-published gap is size-independent** — slope ≈ 0 under both scorers
(p = 0.80, 0.91) and essentially all of it sits in the intercept, +0.041 under CGB and +0.034 under
meanZ+rank. **deployed-vs-FS has little size confound available** (mean gene-count difference
+0.9 to +1.1): +0.025 at equal size under CGB, but only +0.009 under meanZ+rank, so most of this
small margin depends on the scorer. **deployed-vs-pathway is the one comparison where size
contributes**: deployed panels average 9.8 genes larger (11.5 in the meanZ+rank subset), the slope
is positive under both scorers, and the gap at equal size is +0.031 under CGB (from +0.035) and
+0.021 under meanZ+rank (from +0.038). The slopes are not significant (p = 0.69, 0.35), so this is
a caution rather than a refutation — but the size-adjusted intercept is the honest number to quote
for that comparison. (Prose rewritten 2026-10-01 to match the table above; the previous wording
quoted an older version of it.)

## The dissociation on the canonical panel set, and the random-panel null

Two additions that change how every C-index in this document should be read. Both live in
`AgainstRandom/`; the dissociation table is regenerated by
`dissociation/scripts/03_canonical_dissociation.py`.

### A random panel is not at 0.5

Five hundred random gene sets per cancer, each the size of that arm's deployed panel, drawn from the
**same top-1,000-by-training-variance pool every method selects from**, scored through the
identical CGB-on-rank protocol on the identical cohorts. With 500 draws the empirical p resolves to
0.002; the generator and its order are unchanged, so the first 50 draws are exactly those of the
earlier 50-draw null (which put the deployed panel ahead of its null in 10 of 19 cancers; UVM,
p = 0.04 with 50 draws, is p = 0.084 with 500).

| | |
|---|---|
| mean random external C, 19 benchmarked cancers | **0.576** |
| range | 0.521 (LUSC, PAAD) to 0.688 (LGG) |
| cancers where most random panels reach C >= 0.60 | **4** -- KIRC, LGG, LIHC, UVM |
| worst case | LGG: 100% of random panels >= 0.60, mean 0.688 |
| cleanest | COADREAD and OV: 0.4% of random panels reach 0.60 |

Correlated expression means any set of high-variance genes carries some prognostic signal, so
0.5 was never the right floor. The consequence is that **a bare "C ~ 0.6" is uninterpretable
without its arm's null**, and several headline numbers in this document sit close to theirs.

Against that null, one panel per cancer: mean C **0.6326**, beating a size-matched random draw
in **9 of 19** cancers, median p **0.052**. By class, the fraction of panels beating their own
arm's null is deployed 47% (9/19), standard selectors 25% (29/114), pathway-seeded
21% (5/24), published 17% (15/87) (`AgainstRandom/output/random_control_by_class.tsv`;
SurvMarker cannot be scored from the package as shipped). The deployed panel has the highest rate
of any class, and it still fails in 10 of 19 cancers.

The analysis set is **19 cancers**, not the 21 arm directories under `inputs/`: GBM and
TARGET_ALL are dropped by the redundancy rule stated below, and `run_random_control.py` now
applies it too. Each arm's null is drawn from that arm's own candidate pool and scored on that
arm's own cohorts, so the exclusion changes no remaining arm's numbers -- only the denominator,
which previously read 21 here while `deployed_canonical.tsv` carried 19 rows.

### The dissociation, one panel per cancer — both arms


**19 cancers.** Two arms are excluded under one rule -- where a disease is carried by two arms, the redundant one is dropped. TARGET_ALL duplicates ALL exactly: same deployed panel, same MP2PRT cohort, identical C of 0.586, so it is one measurement counted twice. GBM is excluded because glioma is the other disease carried by two arms and LGG has 850 external patients over 5 cohorts against GBM's 157 over 3. This is a redundancy and evidence-weight exclusion, not a data-quality one -- GBM's field median C (0.546) is above its own random baseline (0.536) and all its cohorts clear the quality gate. GBM is not scored in `scored_all.tsv`, so the 21-arm version of this table is not regenerated here; an earlier run reported FS-method / external C at p=0.0127 with GBM and TARGET_ALL included.

Deployed panel minus the MEAN of the comparator class, paired by cancer; Wilcoxon signed-rank, two-sided. Generated by `dissociation/scripts/03_canonical_dissociation.py`.

| arm of ours | vs | axis | kind | n | mean diff | ahead | p | Holm |
|---|---|---|---|--:|--:|:--:|--:|:--:|
| deployed | published | external C | accuracy | 18 | +0.0402 | 15/18 | 0.0001 | PASS |
| deployed | published | KEGG support | biology | 18 | -0.1877 | 4/18 | 0.0013 | PASS |
| deployed | FS-method | external C | accuracy | 19 | +0.0243 | 14/19 | 0.0039 | PASS |
| deployed | published | frac_dep | biology | 18 | -0.0568 | 3/18 | 0.0191 | fail |
| deployed | published | n_enriched | biology | 18 | -1.4288 | 5/18 | 0.1540 | fail |
| deployed | FS-method | KEGG support | biology | 19 | +0.0331 | 12/19 | 0.3525 | fail |
| deployed | FS-method | n_enriched | biology | 19 | +0.4737 | 10/19 | 0.4900 | fail |
| deployed | FS-method | frac_dep | biology | 19 | +0.0300 | 3/19 | 0.8590 | fail |
| pathway | FS-method | KEGG support | biology | 18 | +0.2161 | 17/18 | 0.0002 | PASS |
| pathway | FS-method | frac_dep | biology | 18 | +0.1139 | 11/18 | 0.0029 | PASS |
| pathway | FS-method | external C | accuracy | 18 | -0.0188 | 7/18 | 0.0987 | fail |
| pathway | FS-method | n_enriched | biology | 18 | +1.1574 | 8/18 | 0.2095 | fail |
| pathway | published | external C | accuracy | 17 | -0.0039 | 8/17 | 0.4038 | fail |
| pathway | published | n_enriched | biology | 17 | -0.1431 | 7/17 | 0.6602 | fail |
| pathway | published | KEGG support | biology | 17 | +0.0269 | 8/17 | 0.6777 | fail |
| pathway | published | frac_dep | biology | 17 | +0.0152 | 7/17 | 0.8767 | fail |

## Deployed against the mean versus the best standard selector

| comparator | n | mean diff | ours ahead | p |
|---|--:|--:|:--:|--:|
| mean of the six selectors | 19 | +0.0243 | 14/19 | 0.0039 |
| best of the six, per cancer | 19 | +0.0080 | 9/19 | 0.5678 |

**In 10 of 19 cancers at least one standard selector beats the deployed panel.** The Holm-significant result above is against the MEAN selector, and that is the operationally relevant comparison -- nobody knows in advance which of the six will win in a new tumour. But it does not support superiority over standard feature selection as a class, and the package's own bootstrap agrees: `output/bootstrap_ci.md` reports dC = +0.008, 95% CI [-0.004, +0.022], favouring ours in 10/19, and that comparison is against the BEST selector (computed from the cross-arm table rather than the rescored field used here). Two analyses, two questions, no contradiction -- but both belong in the paper.


Holm is applied **within each arm's family of eight tests**, declared before the comparisons rather than chosen afterwards. Surviving: 3/8 deployed, 2/8 pathway.

## Reading

**Deployed vs published: the sign flips and both directions clear Holm.** The deployed panels discriminate better (+0.040, p=0.0001) while being less pathway-supported (-0.188, p=0.0013) and carrying fewer CRISPR dependencies (-0.057, p=0.0191, ahead in only 3 of 18 -- this one no longer survives Holm).

**Pathway-seeded vs published: indistinguishable on all four axes**, every p between 0.40 and 0.88. Seeding the same pipeline from Hallmark gene sets instead of from training variance reproduces the literature's profile exactly -- same accuracy, same enrichment, same dependency content. This is the sharpest form of the paper's thesis: published signatures behave like biology-seeded panels, and the accuracy advantage of a re-derived panel comes from letting the data rather than the pathway annotation choose the genes.

**The two arms invert against the selectors.** Deployed is better on accuracy (+0.024, p=0.0039) and flat on biology; pathway-seeded is worse on accuracy (-0.019, p=0.0987) and far richer on biology (KEGG support +0.216, ahead in 17 of 18, p=0.0002; frac_dep +0.114, p=0.0029). Within one pipeline, on one training fold, changing only the source of the candidate genes moves a panel along an accuracy-interpretability trade-off. That is a stronger demonstration than comparing against other groups' signatures, because everything else is held fixed.

**`n_enriched` separates on none of the four comparisons** and has not in any version of this analysis. Treat it as uninformative here rather than reporting it as four nulls.

Row counts differ (17-19) because two arms have no pathway panel and one has no published signature; a paired test needs both members present.

## Reproducing this table exactly

```bash
python scripts/09_featsel_new_arms.py CESC SKCM      # the two arms that had no selectors
python AgainstRandom/code/run_ours_benchmark.py      # external C for every panel (ungated; gated here)
python AgainstRandom/code/biology_all_panels.py      # 3 biology axes, all panels
python dissociation/scripts/03_canonical_dissociation.py
```

`AgainstRandom/output/deployed_canonical.tsv` (one panel per cancer) is fixed by author decision and is not regenerated by these steps. `support` uses the driver-free definition -- see the module docstring -- so magnitudes are lower than the frozen crossarm table's while direction and significance are unchanged.


### Deployed against each selector, head-to-head

Paired by cancer, Wilcoxon signed-rank; Holm across the 6 selectors. This replaces comparison against a class aggregate: the MEAN is dragged down by the weakest selectors and the BEST-of-N is an oracle no user has. The cohort-quality gate is applied to every panel.

| selector | n | mean diff | ours ahead | p | Holm |
|---|--:|--:|:--:|--:|:--:|
| FBED | 19 | +0.0281 | 15/19 | 0.0014 | PASS |
| Random-Forest | 19 | +0.0430 | 15/19 | 0.0017 | PASS |
| RFE | 19 | +0.0215 | 12/19 | 0.0361 | fail |
| Univariate-Cox | 19 | +0.0199 | 12/19 | 0.0401 | fail |
| SES | 19 | +0.0165 | 13/19 | 0.0446 | fail |
| LASSO-Cox | 19 | +0.0169 | 12/19 | 0.1336 | fail |

**2 of 6 survive Holm.** The deployed panels are ahead of every selector on mean external C -- all 6 differences are positive -- but significantly so against only Random-Forest and FBED, and each selector beats them in at least one cancer.

**The aggregate comparison hid this.** The +0.024 against the class mean (14/19 cancers) drew its significance from the selectors the deployed panel beats by most. Against LASSO-Cox -- the standard a methods reviewer cares most about -- the difference is +0.017 in 12 of 19 cancers at p=0.13.

So the supportable claim is: ahead of all of the 6 on average, significantly ahead of Random-Forest and FBED, and not significantly ahead of RFE, Univariate-Cox, SES and LASSO-Cox. "Outperforms standard feature selection" is not supported by this table.

SurvMarker is not in this table: its scores (`output/survmarker_vs_ours.tsv`) are produced by `run_survmarker.py`, which needs `AgainstRandom/panels/`, and that folder is not in this package. An earlier run with those inputs reported SurvMarker at +0.080, 9/11, p = 0.0068; it cannot be regenerated from the package as shipped.

## Why they decouple — the mechanism

`dissociation/` shows **that** external discrimination is uncorrelated with cell-intrinsic biology.
`decoupling_mechanism/` asks **why**. Two hypotheses were specified before testing; the more
attractive one fails.

**The microenvironment explanation fails.** If prognostic signal in bulk tumours were largely
stromal/immune, a cell-line screen would be structurally blind to it and the null would be explained.
It is not: every panel class loads on tumour **proliferation** more than on stroma or immune content
(published signatures most of all, ρ 0.272 vs 0.035 stromal). Pathway-seeded panels are the one
exception, loading more on stroma (0.200) than proliferation (0.110).

**What does explain it: dependency content is set by proliferation loading, while discrimination is
not.** Within a tumour type, dependency tracks loading (ρ = +0.383, p = 1e-05) while C is independent
of it (ρ = −0.122, p = 0.18). A panel can therefore reach good C at any loading — which is precisely
why C carries no information about dependency. Dependency content rises about five-fold from the
lowest to the highest loading quartile (0.035 → 0.180) while external C does not.

**Tested directly, not just inferred.** Taking every pair of panels in the same arm whose external C
differs by ≤ 0.02 — same tumour, same discrimination — the higher-loading member is the more
dependency-rich one in **77 of 102** informative pairs (ρ = +0.459, p = 3e-14; mean Δfrac_dep +0.060).
In 144 of the 246 matched pairs *neither* panel carries any dependency at all, which is the point:
dependency-free prognosis is the common case.

**Not a cell-cycle tautology.** Proliferation genes are common-essential in DepMap by construction, so
the relationship could be definitional. Splitting the dependency call from the raw Chronos matrix
(1,178 lines × 17,916 genes) shows it is not — the effect survives on **selective**, non-housekeeping
dependencies alone:

| dependency kind | loading → dependency (within-arm z) | matched-C pairs |
|---|--:|---|
| all dependencies (as published) | +0.423 (p = 2e-05) | 81/107 (p = 9e-09) |
| common-essential only | +0.323 (p = 0.0013) | 70/90 (p = 1e-07) |
| **selective only** | **+0.321 (p = 0.0015)** | **43/61 (p = 3e-05)** |

Stable across the 80% / 90% / 95% common-essential cuts.

**A caveat that applies to every `frac_dep` number in this document: 70% of all dependency calls here
are common-essential**, i.e. housekeeping genes required by any dividing cell line rather than
selective vulnerabilities.

**What is not supported.** That the alternative route is microenvironmental (it is not); that loading
*mediates* a C → dependency effect — a cluster bootstrap over arms gives an indirect effect of −0.044,
95% CI [−0.184, +0.064], so no proportion mediated should be quoted; or any causal claim. Panel size
is not the explanation either: within arm it runs the wrong way (−0.225) and does not displace
loading (+0.396). Steps 03–04 cover 8–11 of the 19 arms, because several held-out sets are too small
to score a loading.

Full detail, including the withdrawn claims: `decoupling_mechanism/MECHANISM.md`.

## Incremental value over a standard clinical model

The question a clinical reader asks first: does the panel add to what is already known about the
patient? Panel frozen on the TCGA train fold, applied to an external cohort with **nothing**
refitted; `ΔC` = C(clinical + panel) − C(clinical alone). Source: `clinical/output/incremental_value.md`.

**Report the stage-adjusted subset.** Only 20 of 31 external cohorts carry stage; the other 11 have
an age- or grade-only baseline, which is much easier to improve on. Pooling them nearly doubles the
apparent gain (deployed ΔC +0.052 pooled vs **+0.038** stage-adjusted), so the pooled figure should
not be quoted as a clinical result.

| panel class | cohorts | arms | C clinical | C clinical + panel | **ΔC** | % cohorts LR-significant |
|---|--:|--:|--:|--:|--:|--:|
| **deployed (ours)** | 20 | 11 | 0.6471 | 0.6846 | **+0.0375** | 55% |
| published signatures | 19 | 10 | 0.6599 | 0.6809 | **+0.0210** | 37% |
| six FS methods | 20 | 11 | 0.6471 | 0.6705 | **+0.0234** | 46% |
| pathway-seeded | 16 | 8 | 0.6565 | 0.6737 | **+0.0172** | 25% |

**The increment is real but not specific to our panel.** Paired within cohort — the sharper
comparison, since class means average over partly different cohorts:

| comparison (stage-adjusted) | cohorts | mean diff | ours ahead | p |
|---|--:|--:|:--:|--:|
| deployed − mean published | 19 | +0.0086 | 11/19 | **0.29** |
| deployed − mean FS-method | 20 | +0.0141 | 13/20 | 0.083 |
| deployed − mean pathway-seeded | 16 | +0.0143 | 10/16 | 0.32 |

None reaches significance once stage is in the baseline. Pooling all 31 cohorts *does* make the
published comparison significant (+0.017, 21/30, p = 0.006) — which is exactly the artefact the
stage split exposes, and is why the stage-adjusted row is the one to report.

**Where the increment is largest** (stage-adjusted, deployed panel, by arm):

| arm | cohorts | events | C clinical | C clinical + panel | ΔC | LR p |
|---|--:|--:|--:|--:|--:|--:|
| PAAD | 1 | 49 | 0.498 | 0.629 | **+0.1305** | 0.0083 |
| HNSC | 1 | 51 | 0.653 | 0.749 | **+0.0953** | 0.0003 |
| CESC | 2 | 59 | 0.665 | 0.732 | **+0.0666** | 0.0198 |
| LUAD | 2 | 279 | 0.622 | 0.688 | **+0.0664** | 0.0030 |
| OV | 2 | 167 | 0.568 | 0.621 | **+0.0531** | 0.0159 |
| LIHC | 1 | 85 | 0.667 | 0.703 | +0.0362 | 0.0021 |
| STAD | 2 | 304 | 0.688 | 0.704 | +0.0163 | 0.0010 |
| LUSC | 3 | 123 | 0.616 | 0.630 | +0.0134 | 0.2100 |
| BRCA | 2 | 1226 | 0.644 | 0.653 | +0.0097 | 0.0000 |
| COADREAD | 2 | 260 | 0.718 | 0.725 | +0.0074 | 0.0156 |
| BLCA | 2 | 134 | 0.734 | 0.738 | +0.0044 | 0.0987 |

The gain concentrates where the clinical model is weakest — PAAD (clinical C 0.498, ΔC +0.131),
HNSC (+0.095), CESC and LUAD (+0.066) — and is negligible where stage already performs, e.g. BLCA
(clinical C 0.734, ΔC +0.004) and COADREAD (+0.007). **A signature is worth adding where staging is
uninformative, not everywhere.**

---
## Full ranked table (deployed vs pathway-4split, all 19 cancers)

| cancer | row | panel | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|---|--:|--:|--:|--:|--:|--:|--:|
| **ALL** | deployed | ours-BALL-27 | 0.585 (6/15) | 0.719 (5/15) | 1.50 (2/15) | 1/1 (1/15) | 0.444 (5/15) | 10 (3/15) | 0.087 (5/14) |
|  | pathway | pathway-4split-20 | 0.606 (1/15) | 0.647 (10/15) | 1.42 (6/15) | 1/1 (1/15) | 0.500 (3/15) | 9 (4/15) | 0.188 (3/14) |
| **BLCA** | deployed | ours-BLCA | 0.614 (2/13) | 0.655 (1/13) | 1.49 (3/13) | 2/3 (1/13) | 0.231 (8/13) | 2 (7/13) | 0.000 (2/13) |
|  | pathway | pathway-4split-20 | 0.575 (9/13) | 0.620 (3/13) | 1.36 (7/13) | 1/3 (8/13) | 0.500 (4/13) | 0 (11/13) | 0.000 (2/13) |
| **BRCA** | deployed | ours-20 | 0.655 (1/15) | 0.691 (1/15) | 1.78 (1/15) | 4/4 (1/15) | 0.150 (11/15) | 1 (7/15) | 0.000 (8/15) |
|  | pathway | pathway-4split-20 | 0.600 (13/15) | 0.608 (14/15) | 1.42 (11/15) | 4/4 (1/15) | 1.000 (1/15) | 0 (11/15) | 0.000 (8/15) |
| **CESC** | deployed | ours-25 | 0.636 (1/15) | 0.663 (2/15) | 1.51 (2/15) | 1/2 (2/15) | 0.120 (9/9) | 2 (5/9) | 0.000 (2/9) |
|  | pathway | pathway-4split-20 | 0.562 (5/15) | 0.604 (4/15) | 1.22 (6/15) | 0/2 (5/15) | 0.200 (8/9) | 0 (8/9) | 0.000 (2/9) |
| **COADREAD** | deployed | ours-17 | 0.587 (7/12) | 0.608 (8/12) | 1.34 (7/12) | 2/2 (1/12) | 0.235 (6/12) | 2 (4/12) | 0.000 (4/12) |
|  | pathway | pathway-4split-20 | 0.556 (10/12) | 0.574 (9/12) | 1.18 (10/12) | 1/2 (9/12) | 0.571 (1/12) | 1 (7/12) | 0.000 (4/12) |
| **DLBC** | deployed | ours-DLBC | 0.651 (1/14) | 0.673 (2/14) | 1.64 (1/14) | 4/5 (1/14) | 0.250 (10/14) | 2 (10/14) | 0.000 (4/14) |
|  | pathway | pathway-4split-10 | 0.589 (11/14) | 0.649 (8/14) | 1.38 (10/14) | 3/5 (9/14) | 0.600 (4/14) | 4 (4/14) | 0.200 (2/14) |
| **HNSC** | deployed | ours-15 | 0.647 (1/14) | 0.681 (1/14) | 1.52 (1/14) | 2/2 (1/14) | 0.200 (8/14) | 2 (6/14) | 0.000 (4/14) |
|  | pathway | pathway4split-6 | 0.612 (5/14) | 0.651 (3/14) | 1.40 (4/14) | 1/2 (8/14) | 0.667 (2/14) | 1 (8/14) | 0.167 (2/14) |
| **KIRC** | deployed | ours-deployed25 | 0.730 (1/14) | 0.730 (1/14) | 2.26 (1/14) | 2/2 (1/14) | 0.240 (7/14) | 5 (4/14) | 0.000 (6/14) |
|  | pathway | pathway-4split-20 | 0.630 (11/14) | 0.656 (10/14) | 1.66 (10/14) | 1/2 (11/14) | 0.450 (3/14) | 7 (3/14) | 0.100 (3/14) |
| **LAML** | deployed | ours-LAML-H | 0.585 (3/12) | 0.624 (7/12) | 1.38 (3/12) | 4/5 (10/12) | 0.429 (4/12) | 5 (1/12) | 0.056 (9/12) |
|  | pathway | pathway-4split-20 | 0.585 (2/12) | 0.647 (2/12) | 1.44 (1/12) | 5/6 (8/12) | 0.667 (2/12) | 1 (4/12) | 0.333 (1/12) |
| **LGG** | deployed | ours-48 | 0.705 (9/12) | 0.785 (10/12) | 2.01 (7/12) | 5/5 (1/12) | 0.300 (4/12) | 5 (2/12) | 0.059 (3/12) |
|  | pathway | pathway-4split-10 | 0.708 (7/12) | 0.802 (7/12) | 1.95 (10/12) | 4/4 (1/12) | 0.200 (6/12) | 0 (11/12) | 0.100 (2/12) |
| **LIHC** | deployed | ours-12 | 0.697 (1/15) | 0.736 (3/15) | 2.17 (1/15) | 2/2 (1/15) | 0.250 (12/15) | 1 (10/15) | 0.091 (13/15) |
|  | pathway | pathway4split-10 | 0.636 (12/15) | 0.669 (12/15) | 1.70 (12/15) | 1/2 (12/15) | 0.500 (6/15) | 6 (5/15) | 0.500 (2/15) |
| **LUAD** | deployed | ours-23 | 0.625 (7/13) | 0.683 (3/13) | 1.41 (8/13) | 2/2 (1/13) | 0.217 (6/13) | 4 (2/13) | 0.053 (3/13) |
|  | pathway | pathway-4split-20 | 0.518 (13/13) | 0.541 (13/13) | 1.06 (13/13) | 0/2 (12/13) | 0.000 (12/13) | 0 (9/13) | 0.000 (4/13) |
| **LUSC** | deployed | ours-5 | 0.555 (8/13) | 0.540 (10/13) | 1.17 (10/13) | 0/3 (5/13) | 0.000 (12/13) | 0 (11/13) | 0.000 (5/13) |
|  | pathway | pathway-4split-20 | 0.611 (1/13) | 0.651 (1/13) | 1.45 (1/13) | 2/3 (1/13) | 0.500 (2/13) | 7 (1/13) | 0.071 (3/13) |
| **MESO** | deployed | BIRC5+CEP55 | 0.693 (1/15) | 0.784 (1/15) | 1.90 (1/15) | 1/1 (1/15) | 0.500 (4/15) | 0 (8/15) | 0.500 (3/15) |
|  | pathway | pathway-4split-20 | 0.624 (9/15) | 0.664 (11/15) | 1.46 (14/15) | 1/1 (1/15) | 0.400 (6/15) | 7 (3/15) | 0.150 (8/15) |
| **OV** | deployed | ours-34 | 0.557 (4/9) | 0.562 (4/9) | 1.22 (2/9) | 3/4 (1/9) | 0.029 (9/9) | 0 (7/9) | 0.000 (3/9) |
|  | pathway | pathway-4split-20 | 0.558 (3/9) | 0.592 (3/9) | 1.13 (6/9) | 1/4 (2/9) | 0.650 (1/9) | 14 (1/9) | 0.100 (2/9) |
| **PAAD** | deployed | ours | 0.617 (1/8) | 0.639 (4/8) | 1.48 (1/8) | 3/3 (1/8) | 0.500 (1/8) | 0 (2/8) | 0.000 (2/8) |
|  | pathway | pathway4split-5 | 0.611 (2/8) | 0.715 (1/8) | 1.46 (2/8) | 3/3 (1/8) | 0.200 (4/8) | 0 (2/8) | 0.400 (1/8) |
| **SKCM** | deployed | ours-25 (MS panel) | 0.600 (6/14) | 0.703 (4/14) | 1.37 (6/14) | 1/3 (8/14) | 0.320 (7/8) | 8 (4/8) | 0.000 (2/8) |
|  | pathway | pathway-4split-20 | 0.578 (10/14) | 0.623 (13/14) | 1.25 (11/14) | 1/3 (8/14) | 0.538 (4/8) | 9 (3/8) | 0.000 (2/8) |
| **STAD** | deployed | ours-12 | 0.570 (9/11) | 0.588 (9/11) | 1.29 (8/11) | 2/3 (9/11) | 0.000 (10/11) | 0 (6/11) | 0.000 (2/11) |
|  | pathway | pathway-4split-20 | 0.561 (10/11) | 0.570 (10/11) | 1.27 (10/11) | 2/3 (9/11) | 0.600 (1/11) | 1 (3/11) | 0.000 (2/11) |
| **UVM** | deployed | ours-17 | 0.732 (2/10) | 0.830 (1/10) | 2.62 (1/10) | 1/1 (1/10) | 0.235 (5/10) | 1 (3/10) | 0.000 (1/10) |
|  | pathway | pathway-4split-20 | 0.669 (9/10) | 0.691 (9/10) | 1.79 (9/10) | 1/1 (1/10) | 0.500 (2/10) | 0 (7/10) | 0.000 (1/10) |

## Ground-zero reproduction — selection stability

Every arm's Nogueira Φ recomputed from the expression matrix through `12_stability_jaccard.py` (`stability/run.sh --ground-zero`) and diffed against the frozen value. **16/16 reproduce, max |Δ ours Φ| = 0.003** (BRCA; the wobble is the RSF-based rival pool, not `ours`). 13 arms carry a manuscript stability file; BLCA/LAML/MESO were computed here. Source: `stability/output/stability_reproduction.tsv`.

| cancer | frozen Φ | re-run Φ | Δ | best rival Φ | ratio | source |
|---|--:|--:|--:|--:|--:|---|
| DLBC | 0.889 | 0.891 | +0.002 | 0.618 | 1.4× | manuscript |
| KIRC | 0.870 | 0.868 | -0.002 | 0.432 | 2.0× | manuscript |
| LGG | 0.855 | 0.855 | +0.000 | 0.453 | 1.9× | manuscript |
| MESO | 0.838 | 0.838 | +0.000 | 0.538 | 1.6× | computed-here |
| LUAD | 0.836 | 0.836 | +0.000 | 0.445 | 1.9× | manuscript |
| LIHC | 0.820 | 0.820 | +0.000 | 0.430 | 1.9× | manuscript |
| PAAD | 0.806 | 0.806 | +0.000 | 0.404 | 2.0× | manuscript |
| ALL | 0.801 | 0.801 | +0.000 | 0.590 | 1.4× | manuscript |
| BLCA | 0.797 | 0.797 | +0.000 | 0.528 | 1.5× | computed-here |
| SKCM | 0.778 | 0.778 | +0.000 | 0.498 | 1.6× | manuscript |
| BRCA | 0.773 | 0.776 | +0.003 | 0.466 | 1.7× | manuscript |
| CESC | 0.752 | 0.752 | +0.000 | 0.447 | 1.7× | manuscript |
| COADREAD | 0.737 | 0.737 | +0.000 | 0.397 | 1.9× | manuscript |
| HNSC | 0.703 | 0.703 | +0.000 | 0.451 | 1.6× | manuscript |
| LAML | 0.664 | 0.664 | +0.000 | 0.626 | 1.1× | computed-here |
| LUSC | 0.660 | 0.660 | +0.000 | 0.423 | 1.6× | manuscript |

**Verdict:** the stability headline (16/16, ours most stable by 1.1–2.0×) is reproduced from raw expression, not just re-aggregated. Note the `best rival Φ` column above is the rival **as typically used — single-shot** (0.40–0.63); the next section aggregates the rivals identically, which is a different and harder test. Panel reproduction (deployed/pathway/FS): 83 exact + 7 Random-Forest non-determinism + 2 deployed panels that predate the deposited code (KIRC-deployed25, DLBC-16) — see `output/verification.tsv`.

---

## Fair like-for-like — is `ours` *uniquely* stable, or is it the aggregation? (framing a vs b)

The reviewer objection to the headline: `ours` is bootstrap-aggregated while the six rivals above are single-shot, so part of the ΔΦ could be *aggregation vs no aggregation*, not the selector. This test removes the asymmetry — **every** standard selector is wrapped in the **identical** bootstrap-aggregation (B=60 inner subsamples → selection frequency → top-K, 8 seeds, matched K=20), then Φ is re-measured against `ours` at its published config. Source: `output/aggregated_rivals.md`; reproduce with `stability/scripts/04_aggregated_rivals.py` (parallel: `NPROC=48 SELECTORS="LASSO-Cox,SES,FBED"`).

**Result: `ours` still leads in only 4 / 16 cancers** (median Δ −0.018). Aggregated SES or LASSO-Cox matches or beats it in the other 12.

| arm | ours Φ (published) | best **aggregated** rival | Δ | ours #1? |
|---|--:|--:|--:|:--:|
| DLBC | 0.889 | 0.846 (LASSO) | **+0.043** | ✅ |
| KIRC | 0.870 | 0.844 (SES) | **+0.026** | ✅ |
| LGG | 0.855 | 0.883 (SES) | −0.028 | ❌ |
| MESO | 0.838 | 0.840 (SES) | −0.002 | ❌ |
| LUAD | 0.836 | 0.765 (SES) | **+0.071** | ✅ |
| LIHC | 0.820 | 0.842 (LASSO) | −0.022 | ❌ |
| PAAD | 0.806 | 0.821 (SES) | −0.015 | ❌ |
| ALL | 0.801 | 0.893 (LASSO) | −0.092 | ❌ |
| BLCA | 0.797 | 0.797 (SES) | ±0.000 | ❌ |
| SKCM | 0.778 | 0.789 (SES) | −0.011 | ❌ |
| BRCA | 0.773 | 0.823 (SES) | −0.050 | ❌ |
| CESC | 0.752 | 0.782 (SES) | −0.030 | ❌ |
| COADREAD | 0.737 | 0.703 (LASSO) | **+0.034** | ✅ |
| HNSC | 0.703 | 0.836 (SES) | −0.133 | ❌ |
| LAML | 0.664 | 0.769 (LASSO) | −0.105 | ❌ |
| LUSC | 0.660 | 0.739 (LASSO) | −0.079 | ❌ |

**Interpretation — framing (b) does not hold; use framing (a).** The run-to-run reproducibility is a property of the **stability-selection wrapper**, which is **selector-agnostic** — *not* of the epistatic-χ² selector. The 16/16 single-shot advantage is real and worth reporting (the deployed pipeline *is* more reproducible than these selectors as people normally run them), but the mechanism is the aggregation. So:

- **Claim, honestly:** *"applying stability selection makes the deployed panel reproducible where single-shot selection is not (16/16)"* — a pipeline property.
- **Do not claim:** *"our selector is uniquely / most stable"* — the fair test refutes it (4/16).
- **Consequence for the paper:** the stability result is a solid *engineering* contribution but a thin *methods*-novelty one (stability selection is Meinshausen–Bühlmann 2010). **Lead with the accuracy↔biology dissociation** (above), which is genuinely novel and — unlike the stability claim — independent of the selector question.

*Determinism note:* the aggregated-rival Φ is reproducible to ≈0.002 across runs (minor floating-point nondeterminism in the coxnet solver), which does not change any arm's verdict.

---

# Full per-cancer benchmark tables (every panel)


**kind** — `deployed` = ours (gene-level 4-split), `pathway` = ours (pathway-4split), `FS` = standard selector, `pub` = published/commercial signature, `null` = random/naive control.


## Selection stability, all three comparisons in one table

The two sections above answer different questions and must be read together: against the selectors
**as they are normally used** (single-shot) ours wins everywhere; against the same selectors given
**the identical bootstrap aggregation** it wins in a minority. The middle columns show the headline
re-derives from the expression matrices rather than only from the frozen tables.

| cancer | ours Φ | best single-shot rival | ratio | ground-zero re-run | Δ | best **aggregated** rival | Δ vs ours | ours #1 |
|---|--:|--:|--:|--:|--:|--:|--:|:--:|
| DLBC | **0.889** | 0.618 | 1.4× | 0.891 | +0.002 | 0.846 (LASSO-Cox) | +0.043 | ✅ |
| KIRC | **0.870** | 0.432 | 2.0× | 0.868 | -0.002 | 0.844 (SES) | +0.026 | ✅ |
| LGG | **0.855** | 0.453 | 1.9× | 0.855 | +0.000 | 0.883 (SES) | -0.028 | ❌ |
| MESO | **0.838** | 0.538 | 1.6× | 0.838 | +0.000 | 0.840 (SES) | -0.002 | ❌ |
| LUAD | **0.836** | 0.445 | 1.9× | 0.836 | +0.000 | 0.765 (SES) | +0.071 | ✅ |
| LIHC | **0.820** | 0.430 | 1.9× | 0.820 | +0.000 | 0.842 (LASSO-Cox) | -0.022 | ❌ |
| PAAD | **0.806** | 0.404 | 2.0× | 0.806 | +0.000 | 0.821 (SES) | -0.015 | ❌ |
| ALL | **0.801** | 0.590 | 1.4× | 0.801 | +0.000 | 0.893 (LASSO-Cox) | -0.092 | ❌ |
| BLCA ⚠ | **0.797** | 0.528 | 1.5× | 0.797 | +0.000 | 0.797 (SES) | +0.000 | ❌ |
| SKCM | **0.778** | 0.498 | 1.6× | 0.778 | +0.000 | 0.789 (SES) | -0.011 | ❌ |
| BRCA | **0.773** | 0.466 | 1.7× | 0.776 | +0.003 | 0.823 (SES) | -0.050 | ❌ |
| CESC | **0.752** | 0.447 | 1.7× | 0.752 | +0.000 | 0.782 (SES) | -0.030 | ❌ |
| COADREAD | **0.737** | 0.397 | 1.9× | 0.737 | +0.000 | 0.703 (SES) | +0.034 | ✅ |
| HNSC | **0.703** | 0.451 | 1.6× | 0.703 | +0.000 | 0.836 (SES) | -0.133 | ❌ |
| LAML | **0.664** | 0.626 | 1.1× | 0.664 | +0.000 | 0.769 (LASSO-Cox) | -0.105 | ❌ |
| LUSC | **0.660** | 0.423 | 1.6× | 0.660 | +0.000 | 0.739 (LASSO-Cox) | -0.079 | ❌ |

| | |
|---|---|
| vs single-shot rivals | ours most stable in **16/16**, by 1.1–2.0× |
| vs **aggregated** rivals | ours leads in **4/16**, median Δ -0.018 |
| ground-zero re-derivation | **16/16 reproduce**, 13 exact, max Δ 0.003 |

⚠ marks the two arms sitting at Δ ≈ 0 — **BLCA** (0.000) and **MESO** (−0.002). These are the arms
that change verdict between runs of the aggregation test, which is not bit-reproducible: three runs
at the identical config have given **4/16, 5/16 and 6/16**. Quote the range, never a single figure,
and never cite BLCA or MESO individually from this test. Everything with a real margin is stable
across runs (HNSC −0.133, LUAD +0.071, DLBC +0.043 are unchanged), so the qualitative conclusion —
ours leads in a minority, median Δ negative — holds in every run. Detail and the measured per-arm
drift: `stability/STABILITY.md`.

**What this licenses.** *Bootstrap-aggregated selection raises reproducibility from Φ 0.40–0.63 to
0.66–0.89 across 16 cancers (ΔΦ = +0.302, 95% CI [+0.253, +0.345], 16/16, p = 1.5e-05) at no
significant accuracy cost (ΔC = +0.008, CI [−0.004, +0.022]). The gain is selector-agnostic.* It
does **not** license *our selector is more stable* — the right-hand columns refute that.

---
## ALL — 15 panels (7 published, 6 FS, 1 deployed, 1 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| **pathway-4split-20** | **pathway (ours)** | 16 | 0.606 (1/15) | 0.647 (10/15) | 1.42 (6/15) | 1/1 (1/15) | 0.500 (3/15) | 9 (4/15) | 0.188 (3/14) |
| LASSO-Cox-20 | FS | 20 | 0.601 (2/15) | 0.725 (4/15) | 1.54 (1/15) | 1/1 (1/15) | 0.300 (7/15) | 4 (6/15) | 0.111 (4/14) |
| Random-Forest-20 | FS | 20 | 0.600 (3/15) | 0.796 (1/15) | 1.44 (5/15) | 1/1 (1/15) | 0.150 (12/15) | 1 (11/15) | 0.067 (6/14) |
| Univariate-Cox-20 | FS | 20 | 0.596 (4/15) | 0.781 (2/15) | 1.50 (2/15) | 1/1 (1/15) | 0.550 (2/15) | 21 (1/15) | 0.053 (7/14) |
| SES-20 | FS | 20 | 0.594 (5/15) | 0.709 (7/15) | 1.48 (4/15) | 1/1 (1/15) | 0.150 (12/15) | 2 (9/15) | 0.000 (10/14) |
| **ours-BALL-27** | **deployed (ours)** | 27 | 0.585 (6/15) | 0.719 (5/15) | 1.50 (2/15) | 1/1 (1/15) | 0.444 (5/15) | 10 (3/15) | 0.087 (5/14) |
| Kang-2010-RFS | pub | 29 | 0.576 (7/15) | 0.726 (3/15) | 1.41 (7/15) | 1/1 (1/15) | 0.207 (10/15) | 3 (7/15) | 0.037 (9/14) |
| RFE-20 | FS | 20 | 0.575 (8/15) | 0.660 (9/15) | 1.37 (8/15) | 1/1 (1/15) | 0.400 (6/15) | 15 (2/15) | 0.050 (8/14) |
| random-20 (null, mean of 30) | null | 20 | 0.557 | 0.686 | 1.24 | 0/1 | — | — | — |
| Kang-2010-MRD | pub | 16 | 0.557 (9/15) | 0.563 (13/15) | 1.21 (11/15) | 1/1 (1/15) | 0.000 (14/15) | 0 (13/15) | 0.000 (10/14) |
| Ph-like-8 (LDA) | pub | 8 | 0.546 (10/15) | 0.580 (11/15) | 1.22 (10/15) | 1/1 (1/15) | 0.250 (8/15) | 1 (11/15) | 0.000 (10/14) |
| FBED-20 | FS | 20 | 0.543 (11/15) | 0.717 (6/15) | 1.23 (9/15) | 1/1 (1/15) | 0.250 (8/15) | 3 (7/15) | 0.263 (2/14) |
| Ph-like-15 (LDA) | pub | 15 | 0.538 (12/15) | 0.692 (8/15) | 1.13 (12/15) | 0/1 (12/15) | 0.200 (11/15) | 2 (9/15) | 0.000 (10/14) |
| CRLF2-only | pub | 1 | 0.506 (13/15) | 0.502 (14/15) | 1.01 (13/15) | 0/1 (12/15) | 1.000 (1/15) | 0 (13/15) | — |
| MKI67-only | pub | 1 | 0.481 (14/15) | 0.444 (15/15) | 0.96 (14/15) | 0/1 (12/15) | 0.000 (14/15) | 0 (13/15) | 0.000 (10/14) |
| Flotho-2007-prolif | pub | 13 | 0.479 (15/15) | 0.580 (11/15) | 0.92 (15/15) | 0/1 (12/15) | 0.462 (4/15) | 5 (5/15) | 0.500 (1/14) |

## BLCA — 13 panels (5 published, 6 FS, 1 deployed, 1 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| CCP-Proliferation | pub | 15 | 0.618 (1/13) | 0.636 (2/13) | 1.65 (1/13) | 2/3 (1/13) | 0.867 (1/13) | 13 (2/13) | 0.733 (1/13) |
| Univariate-Cox | FS | 25 | 0.614 (2/13) | 0.615 (5/13) | 1.51 (2/13) | 2/3 (1/13) | 0.160 (9/13) | 1 (8/13) | 0.000 (2/13) |
| **ours-BLCA** | **deployed (ours)** | 13 | 0.614 (2/13) | 0.655 (1/13) | 1.49 (3/13) | 2/3 (1/13) | 0.231 (8/13) | 2 (7/13) | 0.000 (2/13) |
| RFE | FS | 25 | 0.610 (4/13) | 0.606 (6/13) | 1.46 (4/13) | 2/3 (1/13) | 0.040 (12/13) | 0 (11/13) | 0.000 (2/13) |
| Luminal | pub | 13 | 0.595 (5/13) | 0.619 (4/13) | 1.34 (8/13) | 0/3 (10/13) | 0.462 (5/13) | 10 (4/13) | 0.000 (2/13) |
| SES | FS | 25 | 0.592 (6/13) | 0.600 (8/13) | 1.38 (5/13) | 2/3 (1/13) | 0.040 (12/13) | 0 (11/13) | 0.000 (2/13) |
| LASSO-Cox | FS | 25 | 0.584 (7/13) | 0.594 (9/13) | 1.38 (5/13) | 2/3 (1/13) | 0.120 (11/13) | 1 (8/13) | 0.000 (2/13) |
| EMT-Stroma | pub | 12 | 0.576 (8/13) | 0.600 (7/13) | 1.30 (10/13) | 2/3 (1/13) | 0.833 (2/13) | 11 (3/13) | 0.000 (2/13) |
| **pathway-4split-20** | **pathway (ours)** | 2 | 0.575 (9/13) | 0.620 (3/13) | 1.36 (7/13) | 1/3 (8/13) | 0.500 (4/13) | 0 (11/13) | 0.000 (2/13) |
| FBED | FS | 25 | 0.569 (10/13) | 0.566 (10/13) | 1.31 (9/13) | 0/3 (10/13) | 0.360 (6/13) | 8 (5/13) | 0.000 (2/13) |
| Immune-Cytotoxic | pub | 10 | 0.523 (11/13) | 0.559 (11/13) | 1.09 (12/13) | 0/3 (10/13) | 0.800 (3/13) | 16 (1/13) | 0.000 (2/13) |
| Basal-Squamous | pub | 15 | 0.520 (12/13) | 0.504 (12/13) | 1.11 (11/13) | 1/3 (8/13) | 0.133 (10/13) | 1 (8/13) | 0.000 (2/13) |
| Random-Forest | FS | 25 | 0.516 (13/13) | 0.503 (13/13) | 1.03 (13/13) | 0/3 (10/13) | 0.360 (6/13) | 7 (6/13) | 0.000 (2/13) |

## BRCA — 15 panels (7 published, 6 FS, 1 deployed, 1 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| **ours-20** | **deployed (ours)** | 20 | 0.655 (1/15) | 0.691 (1/15) | 1.78 (1/15) | 4/4 (1/15) | 0.150 (11/15) | 1 (7/15) | 0.000 (8/15) |
| EndoPredict-8 | pub | 8 | 0.640 (2/15) | 0.662 (3/15) | 1.60 (2/15) | 4/4 (1/15) | 0.250 (8/15) | 1 (7/15) | 0.375 (2/15) |
| Oncotype-16 | pub | 16 | 0.636 (3/15) | 0.672 (2/15) | 1.56 (3/15) | 4/4 (1/15) | 0.875 (3/15) | 22 (3/15) | 0.188 (4/15) |
| Random-Forest | FS | 20 | 0.615 (4/15) | 0.649 (4/15) | 1.52 (4/15) | 3/4 (12/15) | 0.100 (12/15) | 1 (7/15) | 0.000 (8/15) |
| Univariate-Cox | FS | 20 | 0.613 (5/15) | 0.639 (5/15) | 1.48 (5/15) | 4/4 (1/15) | 0.000 (14/15) | 0 (11/15) | 0.000 (8/15) |
| SES | FS | 20 | 0.613 (6/15) | 0.637 (6/15) | 1.48 (5/15) | 4/4 (1/15) | 0.000 (14/15) | 0 (11/15) | 0.000 (8/15) |
| CCP/Prolaris-31 | pub | 31 | 0.607 (7/15) | 0.628 (9/15) | 1.44 (9/15) | 4/4 (1/15) | 0.419 (5/15) | 13 (4/15) | 0.581 (1/15) |
| LASSO-Cox | FS | 20 | 0.607 (8/15) | 0.629 (7/15) | 1.46 (7/15) | 4/4 (1/15) | 0.250 (8/15) | 2 (5/15) | 0.000 (8/15) |
| RFE | FS | 20 | 0.607 (8/15) | 0.629 (7/15) | 1.46 (7/15) | 4/4 (1/15) | 0.050 (13/15) | 0 (11/15) | 0.111 (6/15) |
| Mammostrat-5 | pub | 5 | 0.605 (10/15) | 0.615 (13/15) | 1.44 (10/15) | 4/4 (1/15) | 0.400 (6/15) | 1 (7/15) | 0.000 (8/15) |
| MKI67-only | pub | 1 | 0.605 (11/15) | 0.625 (10/15) | 1.41 (13/15) | 3/4 (12/15) | 1.000 (1/15) | 0 (11/15) | 0.000 (8/15) |
| PAM50 | pub | 49 | 0.601 (12/15) | 0.625 (11/15) | 1.42 (11/15) | 4/4 (1/15) | 0.612 (4/15) | 50 (1/15) | 0.292 (3/15) |
| **pathway-4split-20** | **pathway (ours)** | 1 | 0.600 (13/15) | 0.608 (14/15) | 1.42 (11/15) | 4/4 (1/15) | 1.000 (1/15) | 0 (11/15) | 0.000 (8/15) |
| MammaPrint-70 | pub | 61 | 0.589 (14/15) | 0.617 (12/15) | 1.32 (15/15) | 3/4 (12/15) | 0.295 (7/15) | 26 (2/15) | 0.174 (5/15) |
| FBED | FS | 20 | 0.584 (15/15) | 0.602 (15/15) | 1.34 (14/15) | 3/4 (12/15) | 0.200 (10/15) | 2 (5/15) | 0.067 (7/15) |

## CESC — 15 panels (7 published, 6 FS, 1 deployed, 1 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| **ours-25** | **deployed (ours)** | 25 | 0.636 (1/15) | 0.663 (2/15) | 1.51 (2/15) | 1/2 (2/15) | 0.120 (9/9) | 2 (5/9) | 0.000 (2/9) |
| Inflammatory5-Wu | pub | 5 | 0.635 (2/15) | 0.668 (1/15) | 1.53 (1/15) | 1/2 (2/15) | 0.400 (6/9) | 1 (7/9) | 0.000 (2/9) |
| Ferroptosis-Qin4 | pub | 4 | 0.614 (3/15) | 0.650 (3/15) | 1.48 (3/15) | 2/2 (1/15) | 0.250 (7/9) | 0 (8/9) | 0.000 (2/9) |
| Glycolysis-Cai6 | pub | 6 | 0.572 (4/15) | 0.573 (5/15) | 1.30 (4/15) | 1/2 (2/15) | 0.500 (4/9) | 5 (3/9) | 0.167 (1/9) |
| **pathway-4split-20** | **pathway (ours)** | 5 | 0.562 (5/15) | 0.604 (4/15) | 1.22 (6/15) | 0/2 (5/15) | 0.200 (8/9) | 0 (8/9) | 0.000 (2/9) |
| naive-24 | null | 25 | 0.556 | — | — | — | — | — | — |
| Ayers-IFNg-10 | pub | 10 | 0.554 (6/15) | 0.559 (9/15) | 1.23 (5/15) | 0/2 (5/15) | 0.800 (2/9) | 19 (1/9) | 0.000 (2/9) |
| SES | FS | 20 | 0.554 (7/15) | 0.560 (7/15) | 1.21 (7/15) | 0/2 (5/15) | — | — | — |
| Univariate-Cox | FS | 20 | 0.554 (7/15) | 0.560 (7/15) | 1.21 (7/15) | 0/2 (5/15) | — | — | — |
| Immune3-Zuo | pub | 3 | 0.545 (9/15) | 0.534 (13/15) | 1.16 (9/15) | 0/2 (5/15) | 1.000 (1/9) | 8 (2/9) | 0.000 (2/9) |
| Immune7-Dai | pub | 7 | 0.543 (10/15) | 0.568 (6/15) | 1.14 (10/15) | 0/2 (5/15) | 0.429 (5/9) | 2 (5/9) | 0.000 (2/9) |
| RFE | FS | 20 | 0.532 (11/15) | 0.543 (11/15) | 1.09 (12/15) | 0/2 (5/15) | — | — | — |
| LASSO-Cox | FS | 20 | 0.530 (12/15) | 0.535 (12/15) | 1.11 (11/15) | 0/2 (5/15) | — | — | — |
| FBED | FS | 20 | 0.529 (13/15) | 0.552 (10/15) | 1.09 (13/15) | 0/2 (5/15) | — | — | — |
| random-24 | null | 25 | 0.488 | — | — | — | — | — | — |
| Random-Forest | FS | 20 | 0.465 (14/15) | 0.472 (14/15) | 0.89 (14/15) | 0/2 (5/15) | — | — | — |
| Cuproptosis-Lei7 | pub | 7 | 0.457 (15/15) | 0.450 (15/15) | 0.85 (15/15) | 0/2 (5/15) | 0.714 (3/9) | 5 (3/9) | 0.000 (2/9) |

## COADREAD — 12 panels (4 published, 6 FS, 1 deployed, 1 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| RFE | FS | 20 | 0.605 (1/12) | 0.637 (3/12) | 1.40 (2/12) | 2/2 (1/12) | 0.100 (9/12) | 0 (9/12) | 0.000 (4/12) |
| LASSO-Cox | FS | 20 | 0.604 (2/12) | 0.640 (1/12) | 1.38 (4/12) | 2/2 (1/12) | 0.250 (5/12) | 2 (4/12) | 0.000 (4/12) |
| SES | FS | 20 | 0.604 (2/12) | 0.638 (2/12) | 1.36 (6/12) | 2/2 (1/12) | 0.100 (9/12) | 0 (9/12) | 0.000 (4/12) |
| Univariate-Cox | FS | 20 | 0.603 (4/12) | 0.637 (4/12) | 1.37 (5/12) | 2/2 (1/12) | 0.150 (7/12) | 1 (7/12) | 0.000 (4/12) |
| Random-Forest | FS | 20 | 0.599 (5/12) | 0.623 (6/12) | 1.41 (1/12) | 2/2 (1/12) | 0.100 (9/12) | 3 (3/12) | 0.000 (4/12) |
| FBED | FS | 20 | 0.597 (6/12) | 0.627 (5/12) | 1.38 (3/12) | 2/2 (1/12) | 0.300 (3/12) | 2 (4/12) | 0.000 (4/12) |
| **ours-17** | **deployed (ours)** | 17 | 0.587 (7/12) | 0.608 (8/12) | 1.34 (7/12) | 2/2 (1/12) | 0.235 (6/12) | 2 (4/12) | 0.000 (4/12) |
| ColDx-537 | pub | 515 | 0.580 (8/12) | 0.613 (7/12) | 1.23 (9/12) | 2/2 (1/12) | 0.108 (8/12) | 0 (9/12) | 0.120 (2/12) |
| Oncotype-colon-7 | pub | 7 | 0.574 (9/12) | 0.573 (10/12) | 1.30 (8/12) | 1/2 (9/12) | 0.571 (1/12) | 8 (2/12) | 0.143 (1/12) |
| **pathway-4split-20** | **pathway (ours)** | 7 | 0.556 (10/12) | 0.574 (9/12) | 1.18 (10/12) | 1/2 (9/12) | 0.571 (1/12) | 1 (7/12) | 0.000 (4/12) |
| ColoPrint-17 | pub | 17 | 0.529 (11/12) | 0.539 (11/12) | 1.10 (11/12) | 0/2 (12/12) | 0.294 (4/12) | 9 (1/12) | 0.062 (3/12) |
| MKI67-only | pub | 1 | 0.522 (12/12) | 0.527 (12/12) | 1.08 (12/12) | 1/2 (9/12) | 0.000 (12/12) | 0 (9/12) | 0.000 (4/12) |

## DLBC — 14 panels (5 published, 6 FS, 1 deployed, 2 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| **ours-DLBC** | **deployed (ours)** | 16 | 0.651 (1/14) | 0.673 (2/14) | 1.64 (1/14) | 4/5 (1/14) | 0.250 (10/14) | 2 (10/14) | 0.000 (4/14) |
| LASSO-Cox | FS | 15 | 0.647 (2/14) | 0.684 (1/14) | 1.59 (3/14) | 4/5 (1/14) | 0.200 (11/14) | 3 (6/14) | 0.000 (4/14) |
| SES | FS | 15 | 0.642 (3/14) | 0.662 (5/14) | 1.61 (2/14) | 4/5 (1/14) | 0.200 (11/14) | 4 (4/14) | 0.000 (4/14) |
| FBED | FS | 15 | 0.638 (4/14) | 0.669 (3/14) | 1.56 (4/14) | 4/5 (1/14) | 0.267 (7/14) | 3 (6/14) | 0.000 (4/14) |
| Random-Forest | FS | 15 | 0.627 (5/14) | 0.665 (4/14) | 1.50 (5/14) | 4/5 (1/14) | 0.067 (13/14) | 0 (11/14) | 0.000 (4/14) |
| RFE | FS | 15 | 0.620 (6/14) | 0.649 (7/14) | 1.47 (7/14) | 4/5 (1/14) | 0.267 (7/14) | 3 (6/14) | 0.000 (4/14) |
| Univariate-Cox | FS | 15 | 0.616 (7/14) | 0.644 (10/14) | 1.50 (6/14) | 4/5 (1/14) | 0.267 (7/14) | 3 (6/14) | 0.000 (4/14) |
| Lossos-6 | pub | 6 | 0.601 (8/14) | 0.646 (9/14) | 1.45 (9/14) | 3/5 (9/14) | 1.000 (1/14) | 13 (1/14) | 0.000 (4/14) |
| Lymph2Cx-COO | pub | 14 | 0.597 (9/14) | 0.623 (12/14) | 1.45 (8/14) | 3/5 (9/14) | 0.333 (6/14) | 0 (11/14) | 0.000 (4/14) |
| Hans-3 | pub | 3 | 0.593 (10/14) | 0.594 (13/14) | 1.36 (12/14) | 3/5 (9/14) | 1.000 (1/14) | 0 (11/14) | 0.000 (4/14) |
| **pathway-4split-10** | **pathway (ours)** | 10 | 0.589 (11/14) | 0.649 (8/14) | 1.38 (10/14) | 3/5 (9/14) | 0.600 (4/14) | 4 (4/14) | 0.200 (2/14) |
| **pathway-4split-20** | **pathway (ours)** | 15 | 0.586 (12/14) | 0.650 (6/14) | 1.37 (11/14) | 3/5 (9/14) | 0.533 (5/14) | 11 (2/14) | 0.133 (3/14) |
| MYC-BCL2 | pub | 2 | 0.577 (13/14) | 0.631 (11/14) | 1.31 (13/14) | 4/5 (1/14) | 1.000 (1/14) | 6 (3/14) | 0.500 (1/14) |
| MKI67-only | pub | 1 | 0.516 (14/14) | 0.495 (14/14) | 1.06 (14/14) | 2/5 (14/14) | 0.000 (14/14) | 0 (11/14) | 0.000 (4/14) |

## HNSC — 14 panels (6 published, 6 FS, 1 deployed, 1 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| **ours-15** | **deployed (ours)** | 15 | 0.647 (1/14) | 0.681 (1/14) | 1.52 (1/14) | 2/2 (1/14) | 0.200 (8/14) | 2 (6/14) | 0.000 (4/14) |
| Glycolysis3 | pub | 3 | 0.617 (2/14) | 0.669 (2/14) | 1.40 (4/14) | 2/2 (1/14) | 0.000 (14/14) | 0 (11/14) | 0.333 (1/14) |
| HNSCCSig7 | pub | 7 | 0.616 (3/14) | 0.641 (4/14) | 1.40 (4/14) | 2/2 (1/14) | 0.429 (6/14) | 3 (5/14) | 0.000 (4/14) |
| SES-12 | FS | 15 | 0.615 (4/14) | 0.635 (5/14) | 1.39 (7/14) | 2/2 (1/14) | 0.333 (7/14) | 4 (4/14) | 0.000 (4/14) |
| **pathway4split-6** | **pathway (ours)** | 6 | 0.612 (5/14) | 0.651 (3/14) | 1.40 (4/14) | 1/2 (8/14) | 0.667 (2/14) | 1 (8/14) | 0.167 (2/14) |
| Immune6 | pub | 6 | 0.604 (6/14) | 0.624 (6/14) | 1.41 (2/14) | 2/2 (1/14) | 0.500 (4/14) | 2 (6/14) | 0.000 (4/14) |
| RFE-12 | FS | 15 | 0.598 (7/14) | 0.622 (7/14) | 1.40 (3/14) | 1/2 (8/14) | 0.200 (8/14) | 0 (11/14) | 0.000 (4/14) |
| LASSO-Cox-12 | FS | 15 | 0.597 (8/14) | 0.607 (11/14) | 1.35 (9/14) | 2/2 (1/14) | 0.133 (10/14) | 0 (11/14) | 0.000 (4/14) |
| FBED-12 | FS | 15 | 0.590 (9/14) | 0.616 (9/14) | 1.35 (8/14) | 2/2 (1/14) | 0.133 (10/14) | 1 (8/14) | 0.000 (4/14) |
| EMT9 | pub | 9 | 0.586 (10/14) | 0.621 (8/14) | 1.35 (9/14) | 1/2 (8/14) | 0.444 (5/14) | 6 (3/14) | 0.000 (4/14) |
| Random-Forest-12 | FS | 15 | 0.585 (11/14) | 0.595 (12/14) | 1.24 (12/14) | 1/2 (8/14) | 0.133 (10/14) | 1 (8/14) | 0.000 (4/14) |
| DAHANCA-Hypoxia15 | pub | 14 | 0.581 (12/14) | 0.613 (10/14) | 1.24 (12/14) | 1/2 (8/14) | 0.643 (3/14) | 7 (2/14) | 0.071 (3/14) |
| Univariate-Cox-12 | FS | 15 | 0.572 (13/14) | 0.595 (13/14) | 1.27 (11/14) | 1/2 (8/14) | 0.133 (10/14) | 0 (11/14) | 0.000 (4/14) |
| Ayers-IFNg10 | pub | 10 | 0.538 (14/14) | 0.530 (14/14) | 1.17 (14/14) | 0/2 (14/14) | 0.800 (1/14) | 19 (1/14) | 0.000 (4/14) |

## KIRC — 14 panels (5 published, 6 FS, 1 deployed, 2 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| **ours-deployed25** | **deployed (ours)** | 21 | 0.730 (1/14) | 0.730 (1/14) | 2.26 (1/14) | 2/2 (1/14) | 0.240 (7/14) | 5 (4/14) | 0.000 (6/14) |
| Oncotype-RCC | pub | 10 | 0.720 (2/14) | 0.723 (2/14) | 2.21 (2/14) | 2/2 (1/14) | 0.727 (1/14) | 22 (1/14) | 0.000 (6/14) |
| FBED | FS | 25 | 0.695 (3/14) | 0.712 (3/14) | 2.07 (3/14) | 2/2 (1/14) | 0.040 (13/14) | 0 (11/14) | 0.000 (6/14) |
| RFE | FS | 25 | 0.692 (4/14) | 0.708 (4/14) | 2.03 (4/14) | 2/2 (1/14) | 0.160 (9/14) | 1 (8/14) | 0.000 (6/14) |
| SES | FS | 25 | 0.683 (5/14) | 0.693 (5/14) | 2.00 (5/14) | 2/2 (1/14) | 0.200 (8/14) | 1 (8/14) | 0.000 (6/14) |
| Univariate-Cox | FS | 25 | 0.683 (5/14) | 0.693 (5/14) | 2.00 (5/14) | 2/2 (1/14) | 0.280 (6/14) | 2 (6/14) | 0.000 (6/14) |
| LASSO-Cox | FS | 25 | 0.679 (7/14) | 0.673 (8/14) | 1.95 (7/14) | 2/2 (1/14) | 0.120 (10/14) | 2 (6/14) | 0.000 (6/14) |
| Ferroptosis-11 | pub | 10 | 0.669 (8/14) | 0.660 (9/14) | 1.95 (7/14) | 2/2 (1/14) | 0.636 (2/14) | 5 (4/14) | 0.091 (5/14) |
| ClearCode34 | pub | 33 | 0.667 (9/14) | 0.679 (7/14) | 1.92 (9/14) | 2/2 (1/14) | 0.324 (5/14) | 9 (2/14) | 0.000 (6/14) |
| Random-Forest | FS | 25 | 0.651 (10/14) | 0.611 (12/14) | 1.60 (12/14) | 2/2 (1/14) | 0.120 (10/14) | 0 (11/14) | 0.000 (6/14) |
| **pathway-4split-20** | **pathway (ours)** | 20 | 0.630 (11/14) | 0.656 (10/14) | 1.66 (10/14) | 1/2 (11/14) | 0.450 (3/14) | 7 (3/14) | 0.100 (3/14) |
| Ferroptosis-5 | pub | 4 | 0.623 (12/14) | 0.583 (13/14) | 1.62 (11/14) | 1/2 (11/14) | 0.400 (4/14) | 1 (8/14) | 0.400 (2/14) |
| **pathway-4split-10** | **pathway (ours)** | 10 | 0.599 (13/14) | 0.624 (11/14) | 1.58 (13/14) | 1/2 (11/14) | 0.100 (12/14) | 0 (11/14) | 0.100 (3/14) |
| m6A-3 | pub | 3 | 0.597 (14/14) | 0.564 (14/14) | 1.44 (14/14) | 1/2 (11/14) | 0.000 (14/14) | 0 (11/14) | 0.667 (1/14) |

## LAML — 12 panels (4 published, 6 FS, 1 deployed, 1 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| SES | FS | 15 | 0.586 (1/12) | 0.632 (4/12) | 1.35 (6/12) | 5/6 (8/12) | 0.200 (6/12) | 2 (2/12) | 0.071 (3/12) |
| **pathway-4split-20** | **pathway (ours)** | 3 | 0.585 (2/12) | 0.647 (2/12) | 1.44 (1/12) | 5/6 (8/12) | 0.667 (2/12) | 1 (4/12) | 0.333 (1/12) |
| **ours-LAML-H** | **deployed (ours)** | 18 | 0.585 (3/12) | 0.624 (7/12) | 1.38 (3/12) | 4/5 (10/12) | 0.429 (4/12) | 5 (1/12) | 0.056 (9/12) |
| LASSO-Cox | FS | 15 | 0.581 (4/12) | 0.625 (6/12) | 1.30 (8/12) | 6/6 (1/12) | 0.200 (6/12) | 1 (4/12) | 0.071 (3/12) |
| Random-Forest | FS | 15 | 0.579 (5/12) | 0.629 (5/12) | 1.35 (5/12) | 6/6 (1/12) | 0.200 (6/12) | 0 (11/12) | 0.071 (3/12) |
| Univariate-Cox | FS | 15 | 0.572 (6/12) | 0.606 (8/12) | 1.32 (7/12) | 6/6 (1/12) | 0.133 (9/12) | 1 (4/12) | 0.071 (3/12) |
| LSC17 | pub | 13 | 0.568 (7/12) | 0.653 (1/12) | 1.38 (2/12) | 6/6 (1/12) | 0.235 (5/12) | 1 (4/12) | 0.062 (8/12) |
| RFE | FS | 15 | 0.564 (8/12) | 0.598 (9/12) | 1.30 (9/12) | 6/6 (1/12) | 0.133 (9/12) | 1 (4/12) | 0.071 (3/12) |
| LSC6 | pub | 5 | 0.561 (9/12) | 0.642 (3/12) | 1.36 (4/12) | 6/6 (1/12) | 0.833 (1/12) | 2 (2/12) | 0.167 (2/12) |
| FBED | FS | 15 | 0.556 (10/12) | 0.586 (10/12) | 1.21 (10/12) | 6/6 (1/12) | 0.133 (9/12) | 1 (4/12) | 0.000 (10/12) |
| MKI67-only | pub | 1 | 0.509 (11/12) | 0.489 (12/12) | 1.01 (12/12) | 0/6 (12/12) | 0.000 (12/12) | 0 (11/12) | 0.000 (10/12) |
| HighRisk-5 | pub | 5 | 0.497 (12/12) | 0.504 (11/12) | 1.04 (11/12) | 2/6 (11/12) | 0.600 (3/12) | 1 (4/12) | 0.000 (10/12) |

## LGG — 12 panels (3 published, 6 FS, 1 deployed, 2 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| SES | FS | 20 | 0.731 (1/12) | 0.836 (3/12) | 2.19 (1/12) | 4/4 (1/12) | 0.200 (6/12) | 2 (5/12) | 0.000 (4/12) |
| LASSO-Cox | FS | 20 | 0.730 (2/12) | 0.839 (1/12) | 2.19 (1/12) | 4/4 (1/12) | 0.150 (10/12) | 1 (8/12) | 0.000 (4/12) |
| RFE | FS | 20 | 0.729 (3/12) | 0.837 (2/12) | 2.16 (3/12) | 4/4 (1/12) | 0.200 (6/12) | 2 (5/12) | 0.000 (4/12) |
| Univariate-Cox | FS | 20 | 0.722 (4/12) | 0.827 (5/12) | 2.12 (5/12) | 4/4 (1/12) | 0.150 (10/12) | 1 (8/12) | 0.000 (4/12) |
| FBED | FS | 20 | 0.721 (5/12) | 0.833 (4/12) | 2.12 (4/12) | 4/4 (1/12) | 0.200 (6/12) | 1 (8/12) | 0.000 (4/12) |
| Random-Forest | FS | 20 | 0.715 (6/12) | 0.820 (6/12) | 2.07 (6/12) | 4/4 (1/12) | 0.300 (4/12) | 3 (4/12) | 0.000 (4/12) |
| **pathway-4split-10** | **pathway (ours)** | 10 | 0.708 (7/12) | 0.802 (7/12) | 1.95 (10/12) | 4/4 (1/12) | 0.200 (6/12) | 0 (11/12) | 0.100 (2/12) |
| **pathway-4split-20** | **pathway (ours)** | 20 | 0.708 (7/12) | 0.800 (8/12) | 1.99 (9/12) | 4/4 (1/12) | 0.450 (3/12) | 4 (3/12) | 0.105 (1/12) |
| **ours-48** | **deployed (ours)** | 48 | 0.705 (9/12) | 0.785 (10/12) | 2.01 (7/12) | 5/5 (1/12) | 0.300 (4/12) | 5 (2/12) | 0.059 (3/12) |
| IRSS-6 | pub | 6 | 0.696 (10/12) | 0.798 (9/12) | 2.00 (8/12) | 4/4 (1/12) | 0.667 (2/12) | 6 (1/12) | 0.000 (4/12) |
| LGG-4 | pub | 4 | 0.635 (11/12) | 0.690 (11/12) | 1.55 (11/12) | 4/4 (1/12) | 0.750 (1/12) | 2 (5/12) | 0.000 (4/12) |
| MKI67-only | pub | 1 | 0.587 (12/12) | 0.629 (12/12) | 1.32 (12/12) | 2/4 (12/12) | 0.000 (12/12) | 0 (11/12) | 0.000 (4/12) |

## LIHC — 15 panels (6 published, 6 FS, 1 deployed, 2 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| **ours-12** | **deployed (ours)** | 12 | 0.697 (1/15) | 0.736 (3/15) | 2.17 (1/15) | 2/2 (1/15) | 0.250 (12/15) | 1 (10/15) | 0.091 (13/15) |
| LASSO-Cox-12 | FS | 12 | 0.691 (2/15) | 0.738 (1/15) | 2.17 (1/15) | 2/2 (1/15) | 0.333 (10/15) | 1 (10/15) | 0.100 (11/15) |
| Nault-5 | pub | 5 | 0.691 (2/15) | 0.703 (8/15) | 2.04 (5/15) | 2/2 (1/15) | 0.000 (14/15) | 0 (13/15) | 0.200 (7/15) |
| SES-12 | FS | 12 | 0.690 (4/15) | 0.736 (2/15) | 2.17 (1/15) | 2/2 (1/15) | 0.167 (13/15) | 0 (13/15) | 0.100 (11/15) |
| RFE-12 | FS | 12 | 0.685 (5/15) | 0.730 (4/15) | 2.05 (4/15) | 2/2 (1/15) | 0.500 (6/15) | 5 (6/15) | 0.182 (8/15) |
| Univariate-Cox-12 | FS | 12 | 0.680 (6/15) | 0.730 (4/15) | 1.96 (6/15) | 2/2 (1/15) | 0.417 (8/15) | 2 (8/15) | 0.182 (8/15) |
| Zhu-Metab-10 | pub | 10 | 0.677 (7/15) | 0.707 (6/15) | 1.96 (6/15) | 2/2 (1/15) | 0.900 (1/15) | 7 (3/15) | 0.300 (4/15) |
| FBED-12 | FS | 12 | 0.662 (8/15) | 0.695 (10/15) | 1.76 (10/15) | 2/2 (1/15) | 0.333 (10/15) | 1 (10/15) | 0.000 (14/15) |
| Wu-Metab-6 | pub | 6 | 0.658 (9/15) | 0.705 (7/15) | 1.80 (8/15) | 2/2 (1/15) | 0.833 (2/15) | 4 (7/15) | 0.333 (3/15) |
| Hoshida-186 | pub | 185 | 0.655 (10/15) | 0.702 (9/15) | 1.68 (14/15) | 2/2 (1/15) | 0.665 (4/15) | 143 (1/15) | 0.120 (10/15) |
| Liang-Ferr-10 | pub | 10 | 0.650 (11/15) | 0.684 (11/15) | 1.75 (11/15) | 2/2 (1/15) | 0.800 (3/15) | 7 (3/15) | 0.300 (4/15) |
| **pathway4split-10** | **pathway (ours)** | 10 | 0.636 (12/15) | 0.669 (12/15) | 1.70 (12/15) | 1/2 (12/15) | 0.500 (6/15) | 6 (5/15) | 0.500 (2/15) |
| **pathway4split-13** | **pathway (ours)** | 13 | 0.636 (12/15) | 0.669 (12/15) | 1.70 (12/15) | 1/2 (12/15) | 0.615 (5/15) | 9 (2/15) | 0.615 (1/15) |
| Random-Forest-12 | FS | 12 | 0.633 (14/15) | 0.668 (14/15) | 1.79 (9/15) | 1/2 (12/15) | 0.417 (8/15) | 2 (8/15) | 0.000 (14/15) |
| Xie-m6A-4 | pub | 4 | 0.570 (15/15) | 0.600 (15/15) | 1.22 (15/15) | 1/2 (12/15) | 0.000 (14/15) | 0 (13/15) | 0.250 (6/15) |

## LUAD — 13 panels (5 published, 6 FS, 1 deployed, 1 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| MKI67-only | pub | 1 | 0.648 (1/13) | 0.685 (2/13) | 1.50 (3/13) | 2/2 (1/13) | 0.000 (12/13) | 0 (9/13) | 0.000 (4/13) |
| RFE | FS | 20 | 0.644 (2/13) | 0.695 (1/13) | 1.49 (4/13) | 2/2 (1/13) | 0.250 (4/13) | 2 (3/13) | 0.000 (4/13) |
| LASSO-Cox | FS | 20 | 0.633 (3/13) | 0.674 (5/13) | 1.52 (2/13) | 2/2 (1/13) | 0.150 (10/13) | 0 (9/13) | 0.000 (4/13) |
| Univariate-Cox | FS | 20 | 0.632 (4/13) | 0.681 (4/13) | 1.44 (7/13) | 2/2 (1/13) | 0.250 (4/13) | 2 (3/13) | 0.000 (4/13) |
| FBED | FS | 20 | 0.629 (5/13) | 0.669 (7/13) | 1.47 (6/13) | 2/2 (1/13) | 0.150 (10/13) | 0 (9/13) | 0.000 (4/13) |
| SES | FS | 20 | 0.628 (6/13) | 0.672 (6/13) | 1.49 (5/13) | 2/2 (1/13) | 0.200 (7/13) | 1 (7/13) | 0.000 (4/13) |
| **ours-23** | **deployed (ours)** | 23 | 0.625 (7/13) | 0.683 (3/13) | 1.41 (8/13) | 2/2 (1/13) | 0.217 (6/13) | 4 (2/13) | 0.053 (3/13) |
| Chen-5 | pub | 5 | 0.621 (8/13) | 0.655 (8/13) | 1.56 (1/13) | 2/2 (1/13) | 0.800 (1/13) | 5 (1/13) | 0.000 (4/13) |
| Lau-3 | pub | 3 | 0.610 (9/13) | 0.637 (9/13) | 1.40 (9/13) | 2/2 (1/13) | 0.333 (2/13) | 0 (9/13) | 0.000 (4/13) |
| Random-Forest | FS | 20 | 0.609 (10/13) | 0.633 (10/13) | 1.40 (9/13) | 2/2 (1/13) | 0.200 (7/13) | 2 (3/13) | 0.000 (4/13) |
| Zhu-15 | pub | 13 | 0.562 (11/13) | 0.593 (11/13) | 1.26 (11/13) | 1/2 (11/13) | 0.200 (7/13) | 2 (3/13) | 0.077 (2/13) |
| Boutros-6 | pub | 6 | 0.539 (12/13) | 0.572 (12/13) | 1.13 (12/13) | 0/2 (12/13) | 0.333 (2/13) | 1 (7/13) | 0.167 (1/13) |
| **pathway-4split-20** | **pathway (ours)** | 1 | 0.518 (13/13) | 0.541 (13/13) | 1.06 (13/13) | 0/2 (12/13) | 0.000 (12/13) | 0 (9/13) | 0.000 (4/13) |

## LUSC — 13 panels (5 published, 6 FS, 1 deployed, 1 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| **pathway-4split-20** | **pathway (ours)** | 14 | 0.611 (1/13) | 0.651 (1/13) | 1.45 (1/13) | 2/3 (1/13) | 0.500 (2/13) | 7 (1/13) | 0.071 (3/13) |
| Chen-5 | pub | 5 | 0.590 (2/13) | 0.607 (3/13) | 1.27 (2/13) | 1/3 (2/13) | 0.800 (1/13) | 5 (3/13) | 0.000 (5/13) |
| FBED | FS | 20 | 0.576 (3/13) | 0.602 (4/13) | 1.25 (3/13) | 0/3 (5/13) | 0.200 (8/13) | 5 (3/13) | 0.000 (5/13) |
| Random-Forest | FS | 20 | 0.576 (4/13) | 0.621 (2/13) | 1.22 (9/13) | 0/3 (5/13) | 0.200 (8/13) | 2 (7/13) | 0.059 (4/13) |
| SES | FS | 20 | 0.564 (5/13) | 0.576 (8/13) | 1.22 (5/13) | 0/3 (5/13) | 0.350 (3/13) | 6 (2/13) | 0.000 (5/13) |
| RFE | FS | 20 | 0.561 (6/13) | 0.576 (7/13) | 1.22 (5/13) | 0/3 (5/13) | 0.250 (7/13) | 4 (5/13) | 0.000 (5/13) |
| Univariate-Cox | FS | 20 | 0.558 (7/13) | 0.573 (9/13) | 1.22 (5/13) | 0/3 (5/13) | 0.300 (6/13) | 4 (5/13) | 0.000 (5/13) |
| **ours-5** | **deployed (ours)** | 5 | 0.555 (8/13) | 0.540 (10/13) | 1.17 (10/13) | 0/3 (5/13) | 0.000 (12/13) | 0 (11/13) | 0.000 (5/13) |
| LASSO-Cox | FS | 20 | 0.554 (9/13) | 0.581 (6/13) | 1.22 (8/13) | 0/3 (5/13) | 0.100 (11/13) | 2 (7/13) | 0.000 (5/13) |
| Zhu-15 | pub | 15 | 0.541 (10/13) | 0.582 (5/13) | 1.15 (11/13) | 1/3 (2/13) | 0.200 (8/13) | 2 (7/13) | 0.077 (2/13) |
| MKI67-only | pub | 1 | 0.535 (11/13) | 0.503 (11/13) | 1.24 (4/13) | 1/3 (2/13) | 0.000 (12/13) | 0 (11/13) | 0.000 (5/13) |
| Boutros-6 | pub | 6 | 0.495 (12/13) | 0.475 (12/13) | 0.99 (12/13) | 0/3 (5/13) | 0.333 (4/13) | 1 (10/13) | 0.167 (1/13) |
| Lau-3 | pub | 3 | 0.479 (13/13) | 0.461 (13/13) | 0.99 (13/13) | 0/3 (5/13) | 0.333 (4/13) | 0 (11/13) | 0.000 (5/13) |

## MESO — 15 panels (6 published, 6 FS, 1 deployed, 2 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| **BIRC5+CEP55** | **deployed (ours)** | 2 | 0.693 (1/15) | 0.784 (1/15) | 1.90 (1/15) | 1/1 (1/15) | 0.500 (4/15) | 0 (8/15) | 0.500 (3/15) |
| Frontiers6 | pub | 6 | 0.676 (2/15) | 0.782 (2/15) | 1.77 (2/15) | 1/1 (1/15) | 0.667 (3/15) | 5 (4/15) | 0.167 (7/15) |
| Immune5 | pub | 5 | 0.674 (3/15) | 0.770 (4/15) | 1.76 (3/15) | 1/1 (1/15) | 0.800 (2/15) | 1 (5/15) | 0.200 (5/15) |
| Chen5 | pub | 5 | 0.666 (4/15) | 0.773 (3/15) | 1.74 (4/15) | 1/1 (1/15) | 0.200 (9/15) | 0 (8/15) | 0.200 (5/15) |
| Karger10 | pub | 10 | 0.660 (5/15) | 0.762 (5/15) | 1.69 (5/15) | 1/1 (1/15) | 0.500 (4/15) | 9 (2/15) | 0.600 (2/15) |
| FrontOnc3 | pub | 3 | 0.650 (6/15) | 0.757 (6/15) | 1.64 (8/15) | 1/1 (1/15) | 0.333 (7/15) | 0 (8/15) | 0.667 (1/15) |
| FBED | FS | 9 | 0.637 (7/15) | 0.692 (8/15) | 1.60 (10/15) | 1/1 (1/15) | 0.300 (8/15) | 1 (5/15) | 0.000 (9/15) |
| LASSO-Cox | FS | 10 | 0.637 (8/15) | 0.676 (10/15) | 1.63 (9/15) | 1/1 (1/15) | 0.100 (12/15) | 0 (8/15) | 0.000 (9/15) |
| **pathway-4split-20** | **pathway (ours)** | 20 | 0.624 (9/15) | 0.664 (11/15) | 1.46 (14/15) | 1/1 (1/15) | 0.400 (6/15) | 7 (3/15) | 0.150 (8/15) |
| **pathway-4split-10** | **pathway (ours)** | 10 | 0.621 (10/15) | 0.678 (9/15) | 1.53 (12/15) | 1/1 (1/15) | 0.200 (9/15) | 0 (8/15) | 0.300 (4/15) |
| iScience6 | pub | 6 | 0.621 (11/15) | 0.724 (7/15) | 1.49 (13/15) | 1/1 (1/15) | 0.833 (1/15) | 11 (1/15) | 0.000 (9/15) |
| SES | FS | 10 | 0.620 (12/15) | 0.648 (12/15) | 1.65 (6/15) | 1/1 (1/15) | 0.200 (9/15) | 1 (5/15) | 0.000 (9/15) |
| RFE | FS | 10 | 0.620 (13/15) | 0.647 (13/15) | 1.65 (7/15) | 1/1 (1/15) | 0.000 (14/15) | 0 (8/15) | 0.000 (9/15) |
| Univariate-Cox | FS | 10 | 0.609 (14/15) | 0.647 (14/15) | 1.55 (11/15) | 1/1 (1/15) | 0.100 (12/15) | 0 (8/15) | 0.000 (9/15) |
| Random-Forest | FS | 10 | 0.520 (15/15) | 0.532 (15/15) | 1.07 (15/15) | 0/1 (15/15) | 0.000 (14/15) | 0 (8/15) | 0.000 (9/15) |

## OV — 9 panels (1 published, 6 FS, 1 deployed, 1 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| Stem7 | pub | 7 | 0.577 (1/9) | 0.611 (1/9) | 1.25 (1/9) | 1/4 (2/9) | 0.571 (2/9) | 2 (4/9) | 0.143 (1/9) |
| LASSO-Cox | FS | 20 | 0.559 (2/9) | 0.594 (2/9) | 1.18 (4/9) | 1/4 (2/9) | 0.150 (7/9) | 0 (7/9) | 0.000 (3/9) |
| **pathway-4split-20** | **pathway (ours)** | 20 | 0.558 (3/9) | 0.592 (3/9) | 1.13 (6/9) | 1/4 (2/9) | 0.650 (1/9) | 14 (1/9) | 0.100 (2/9) |
| **ours-34** | **deployed (ours)** | 34 | 0.557 (4/9) | 0.562 (4/9) | 1.22 (2/9) | 3/4 (1/9) | 0.029 (9/9) | 0 (7/9) | 0.000 (3/9) |
| SES | FS | 20 | 0.554 (5/9) | 0.562 (4/9) | 1.19 (3/9) | 1/4 (2/9) | 0.300 (4/9) | 3 (3/9) | 0.000 (3/9) |
| Univariate-Cox | FS | 20 | 0.548 (6/9) | 0.556 (6/9) | 1.18 (4/9) | 1/4 (2/9) | 0.350 (3/9) | 6 (2/9) | 0.000 (3/9) |
| FBED | FS | 20 | 0.520 (7/9) | 0.546 (7/9) | 1.04 (8/9) | 0/4 (8/9) | 0.100 (8/9) | 0 (7/9) | 0.000 (3/9) |
| RFE | FS | 20 | 0.520 (8/9) | 0.529 (8/9) | 1.05 (7/9) | 1/4 (2/9) | 0.250 (5/9) | 2 (4/9) | 0.000 (3/9) |
| Random-Forest | FS | 20 | 0.496 (9/9) | 0.495 (9/9) | 0.98 (9/9) | 0/4 (8/9) | 0.200 (6/9) | 1 (6/9) | 0.000 (3/9) |

## PAAD — 8 panels (0 published, 6 FS, 1 deployed, 1 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| **ours** | **deployed (ours)** | 6 | 0.617 (1/8) | 0.639 (4/8) | 1.48 (1/8) | 3/3 (1/8) | 0.500 (1/8) | 0 (2/8) | 0.000 (2/8) |
| **pathway4split-5** | **pathway (ours)** | 5 | 0.611 (2/8) | 0.715 (1/8) | 1.46 (2/8) | 3/3 (1/8) | 0.200 (4/8) | 0 (2/8) | 0.400 (1/8) |
| Univariate-Cox-12 | FS | 6 | 0.601 (3/8) | 0.619 (6/8) | 1.41 (4/8) | 3/3 (1/8) | 0.000 (6/8) | 0 (2/8) | 0.000 (2/8) |
| LASSO-Cox-12 | FS | 6 | 0.590 (4/8) | 0.618 (7/8) | 1.34 (6/8) | 2/3 (4/8) | 0.167 (5/8) | 0 (2/8) | 0.000 (2/8) |
| Random-Forest-12 | FS | 6 | 0.590 (5/8) | 0.585 (8/8) | 1.33 (7/8) | 1/3 (8/8) | 0.500 (1/8) | 2 (1/8) | 0.000 (2/8) |
| SES-12 | FS | 6 | 0.588 (6/8) | 0.624 (5/8) | 1.33 (7/8) | 2/3 (4/8) | 0.000 (6/8) | 0 (2/8) | 0.000 (2/8) |
| FBED-12 | FS | 6 | 0.584 (7/8) | 0.658 (3/8) | 1.45 (3/8) | 2/3 (4/8) | 0.000 (6/8) | 0 (2/8) | 0.000 (2/8) |
| RFE-12 | FS | 6 | 0.579 (8/8) | 0.659 (2/8) | 1.36 (5/8) | 2/3 (4/8) | 0.500 (1/8) | 0 (2/8) | 0.000 (2/8) |

## SKCM — 14 panels (6 published, 6 FS, 1 deployed, 1 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| Ayers-IFNg-10 | pub | 10 | 0.635 (1/14) | 0.745 (1/14) | 1.59 (1/14) | 3/3 (1/14) | 0.800 (2/8) | 19 (2/8) | 0.000 (2/8) |
| TIS-18 | pub | 18 | 0.619 (2/14) | 0.744 (2/14) | 1.50 (3/14) | 3/3 (1/14) | 0.722 (3/8) | 21 (1/8) | 0.000 (2/8) |
| Ferr-Ping-10 | pub | 10 | 0.618 (3/14) | 0.690 (5/14) | 1.51 (2/14) | 2/3 (3/14) | 0.400 (5/8) | 4 (5/8) | 0.000 (2/8) |
| Immune-Wang-5 | pub | 5 | 0.611 (4/14) | 0.687 (7/14) | 1.46 (4/14) | 2/3 (3/14) | 0.400 (5/8) | 1 (8/8) | 0.000 (2/8) |
| DecisionDx-31GEP | pub | 27 | 0.602 (5/14) | 0.688 (6/14) | 1.42 (5/14) | 2/3 (3/14) | 0.259 (8/8) | 2 (7/8) | 0.037 (1/8) |
| **ours-25 (MS panel)** | **deployed (ours)** | 25 | 0.600 (6/14) | 0.703 (4/14) | 1.37 (6/14) | 1/3 (8/14) | 0.320 (7/8) | 8 (4/8) | 0.000 (2/8) |
| Random-Forest | FS | 20 | 0.587 (7/14) | 0.646 (12/14) | 1.36 (7/14) | 2/3 (3/14) | — | — | — |
| Ferr-Xu-8 | pub | 8 | 0.586 (8/14) | 0.681 (8/14) | 1.31 (8/14) | 2/3 (3/14) | 0.875 (1/8) | 3 (6/8) | 0.000 (2/8) |
| FBED | FS | 20 | 0.581 (9/14) | 0.678 (9/14) | 1.27 (9/14) | 0/3 (11/14) | — | — | — |
| **pathway-4split-20** | **pathway (ours)** | 13 | 0.578 (10/14) | 0.623 (13/14) | 1.25 (11/14) | 1/3 (8/14) | 0.538 (4/8) | 9 (3/8) | 0.000 (2/8) |
| SES | FS | 20 | 0.569 (11/14) | 0.719 (3/14) | 1.27 (10/14) | 1/3 (8/14) | — | — | — |
| Univariate-Cox | FS | 20 | 0.568 (12/14) | 0.670 (10/14) | 1.24 (12/14) | 0/3 (11/14) | — | — | — |
| naive-25 | null | 24 | 0.564 | — | — | — | — | — | — |
| LASSO-Cox | FS | 20 | 0.563 (13/14) | 0.655 (11/14) | 1.21 (13/14) | 0/3 (11/14) | — | — | — |
| RFE | FS | 20 | 0.546 (14/14) | 0.614 (14/14) | 1.17 (14/14) | 0/3 (11/14) | — | — | — |
| random-25 | null | 24 | 0.459 | — | — | — | — | — | — |

## STAD — 11 panels (3 published, 6 FS, 1 deployed, 1 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| Consensus9 | pub | 9 | 0.623 (1/11) | 0.660 (1/11) | 1.62 (1/11) | 3/3 (1/11) | 0.222 (5/11) | 0 (6/11) | 0.000 (2/11) |
| Robust13 | pub | 13 | 0.613 (2/11) | 0.635 (2/11) | 1.46 (2/11) | 3/3 (1/11) | 0.000 (10/11) | 0 (6/11) | 0.000 (2/11) |
| Univariate-Cox | FS | 20 | 0.593 (3/11) | 0.607 (3/11) | 1.40 (3/11) | 3/3 (1/11) | 0.100 (8/11) | 0 (6/11) | 0.000 (2/11) |
| RFE | FS | 20 | 0.590 (4/11) | 0.603 (4/11) | 1.38 (4/11) | 3/3 (1/11) | 0.150 (6/11) | 1 (3/11) | 0.000 (2/11) |
| FBED | FS | 20 | 0.589 (5/11) | 0.602 (6/11) | 1.37 (5/11) | 3/3 (1/11) | 0.150 (6/11) | 0 (6/11) | 0.000 (2/11) |
| SES | FS | 20 | 0.589 (5/11) | 0.603 (5/11) | 1.36 (6/11) | 3/3 (1/11) | 0.100 (8/11) | 0 (6/11) | 0.000 (2/11) |
| LASSO-Cox | FS | 20 | 0.586 (7/11) | 0.599 (7/11) | 1.34 (7/11) | 3/3 (1/11) | 0.300 (3/11) | 3 (1/11) | 0.000 (2/11) |
| Random-Forest | FS | 20 | 0.575 (8/11) | 0.588 (8/11) | 1.28 (9/11) | 3/3 (1/11) | 0.300 (3/11) | 2 (2/11) | 0.000 (2/11) |
| **ours-12** | **deployed (ours)** | 12 | 0.570 (9/11) | 0.588 (9/11) | 1.29 (8/11) | 2/3 (9/11) | 0.000 (10/11) | 0 (6/11) | 0.000 (2/11) |
| **pathway-4split-20** | **pathway (ours)** | 5 | 0.561 (10/11) | 0.570 (10/11) | 1.27 (10/11) | 2/3 (9/11) | 0.600 (1/11) | 1 (3/11) | 0.000 (2/11) |
| Immune6 | pub | 6 | 0.531 (11/11) | 0.529 (11/11) | 1.16 (11/11) | 2/3 (9/11) | 0.500 (2/11) | 1 (3/11) | 0.167 (1/11) |

## UVM — 10 panels (2 published, 6 FS, 1 deployed, 1 pathway)

| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| RFE | FS | 17 | 0.734 (1/10) | 0.809 (3/10) | 2.48 (5/10) | 1/1 (1/10) | 0.294 (3/10) | 2 (1/10) | 0.000 (1/10) |
| **ours-17** | **deployed (ours)** | 17 | 0.732 (2/10) | 0.830 (1/10) | 2.62 (1/10) | 1/1 (1/10) | 0.235 (5/10) | 1 (3/10) | 0.000 (1/10) |
| LASSO-Cox | FS | 17 | 0.731 (3/10) | 0.821 (2/10) | 2.53 (2/10) | 1/1 (1/10) | 0.294 (3/10) | 2 (1/10) | 0.000 (1/10) |
| DecisionDx-UM-12 | pub | 12 | 0.727 (4/10) | 0.796 (6/10) | 2.18 (8/10) | 1/1 (1/10) | 0.167 (8/10) | 1 (3/10) | 0.000 (1/10) |
| FBED | FS | 17 | 0.721 (5/10) | 0.784 (8/10) | 2.27 (6/10) | 1/1 (1/10) | 0.000 (9/10) | 0 (7/10) | 0.000 (1/10) |
| Random-Forest | FS | 17 | 0.719 (6/10) | 0.804 (4/10) | 2.26 (7/10) | 1/1 (1/10) | 0.000 (9/10) | 0 (7/10) | 0.000 (1/10) |
| SES | FS | 17 | 0.717 (7/10) | 0.791 (7/10) | 2.52 (3/10) | 1/1 (1/10) | 0.176 (6/10) | 1 (3/10) | 0.000 (1/10) |
| Univariate-Cox | FS | 17 | 0.716 (8/10) | 0.798 (5/10) | 2.50 (4/10) | 1/1 (1/10) | 0.176 (6/10) | 1 (3/10) | 0.000 (1/10) |
| **pathway-4split-20** | **pathway (ours)** | 2 | 0.669 (9/10) | 0.691 (9/10) | 1.79 (9/10) | 1/1 (1/10) | 0.500 (2/10) | 0 (7/10) | 0.000 (1/10) |
| PRAME-only | pub | 1 | 0.596 (10/10) | 0.639 (10/10) | 1.38 (10/10) | 1/1 (1/10) | 1.000 (1/10) | 0 (7/10) | 0.000 (1/10) |
