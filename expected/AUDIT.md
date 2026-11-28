# Audit of the recovered pipeline — what holds, what doesn't

Independent check of `MS/Pipeline` against its own staged data. Every number below was
recomputed from `output/pathway4split_crossarm.tsv`, `output/aggregated_rivals.tsv` and
`stability/inputs/*/12_stability_jaccard.py`. Scope: methodological symmetry and whether
stated claims follow from the stated evidence.

Overall: the documentation is unusually self-critical and most claims survive checking.
The problems concentrate in **one logic error in the central novel claim**, and in
**biology comparisons that are not size-matched and have no random baseline**.

---

## A. What holds (verified, no change needed)

1. **The 4/16 aggregated-rivals result reproduces exactly.** Recomputing "ours still #1"
   from `output/aggregated_rivals.tsv` gives COADREAD, DLBC, KIRC, LUAD = **4/16**, matching
   the published table.
2. **The headline rank claims are NOT inflated by small competitor pools.** This was the
   obvious worry given pools range 8–17. It does not hold up: deployed #1 finishes cluster in
   the *largest* pools (BRCA 15, LIHC 15, KIRC 15, DLBC 14, HNSC 14), and mean rank percentile
   is *higher* in large pools (0.780) than small (0.611). The claim is safe.
3. **Competitor-set completeness is good** — 15/17 arms carry all six FS methods; only CESC
   and SKCM lack them, exactly as caveat 4 states.
4. **`RESULTS_SUMMARY.md`'s stability framing is honest** and matches the data: it leads with
   the correction, states the 4/16 result, and draws the selector-agnostic conclusion.
5. **The KIRC cohort-exclusion rule is principled** — a pre-stated threshold (median C < 0.50
   across panels) that trips exactly one cohort, logged to `output/excluded_cohorts.tsv`.

---

## B. What is wrong or still asymmetric

### B1. The dissociation verdict does not follow from its own test *(most serious)*

`dissociation/output/dissociation.md` states, for **all three** biology metrics:

> "— NOT within the ±0.10 equivalence margin."

and then concludes:

> "**Verdict.** ... External discrimination and cell-intrinsic biology are **statistically
> independent**"

A failed equivalence test cannot establish equivalence. The document reports that the test
did not pass and asserts the conclusion anyway. As written, the study's "most novel finding"
is not supported by the analysis offered for it.

It is also internally contradictory: for `frac_dep` the arm-controlled slope is
**−0.269 [−0.476, −0.062]**, a CI that *excludes zero*. That is a detected **negative**
association, which is the opposite of independence, not a form of it.

### B2. The negative slope is heterogeneous and does not survive a per-arm check

Recomputing within-arm Spearman of external C vs `frac_dep` (arms with ≥8 panels):

| statistic | value |
|---|---|
| range across arms | **−0.786 (KIRC) … +0.672 (LAML)** |
| arms negative | 10/17 |
| mean within-arm ρ | −0.057 |
| Wilcoxon (mean ρ = 0) | **p = 0.64** |

The sign flips across tumour types, and aggregating per-arm estimates gives no significant
effect. The mixed model has more power than this cruder estimator, so this does not prove the
−0.269 wrong — but the model assumes **one common slope**, and slopes running from −0.79 to
+0.67 violate that badly. A single-slope summary hides the heterogeneity that is arguably the
real result.

### B3. The "fair like-for-like" stability test is still not like-for-like

`04_aggregated_rivals.py` claims "the IDENTICAL aggregation." Three asymmetries remain:

1. **Inner breadth differs.** Ours uses `M_INNER=40` (each bootstrap contributes its top-40)
   — confirmed in every `stability/inputs/*/12_stability_jaccard.py`. The rivals'
   `aggregated_panel()` collects `sel_fn(bi)`, which returns **top-20**. A wider inner net
   yields a smoother selection-frequency distribution and generally a more stable top-20, so
   ours retains an aggregation advantage the rivals do not get.
2. **Ours is never recomputed in this harness.** `frozen_ours_phi()` reads a number from the
   frozen upstream `stability_jaccard.tsv`; the rivals are computed live. The comparison
   therefore spans two code paths rather than one.
3. **Unpaired RNG.** Ours draws bootstraps from `default_rng(seed)`, rivals from
   `default_rng(2000+seed)`. Not a bias, but the comparison is unpaired where it could
   cheaply be paired.

### B4. The fair test omits half the rivals

`output/aggregated_rivals.tsv` contains only **LASSO-Cox, SES and FBED**. Missing:
**Univariate-Cox, Random-Forest, RFE** (RF/RFE documented as too slow; Univariate-Cox is in
the script's own default `SELECTORS` list but absent from the output). Univariate-Cox is the
cheapest selector in the set, so its omission is unexplained — and in independent testing it
is among the *most* stable base statistics, meaning its inclusion would likely push ours below
4/16 rather than above.

### B5. `stability/output/stability_headline.md` contradicts the corrected result

That file still presents the unmatched 16/16 comparison as

> "the strongest and most exceptionless result in the study"

with the correction demoted to a one-line caveat. `RESULTS_SUMMARY.md` says the opposite and
is right. Two files in one repo make contradictory claims about the same headline; the one
named "headline" is the wrong one.

### B6. Biology comparisons are not size-matched

`n_enriched` scales with panel size (**Spearman ρ = +0.321, p = 1e-6**) and
`biological_support` scales *inversely* (**ρ = −0.227, p = 0.0007**). The headline biology
table compares deployed panels (median 18 genes) against published signatures (median 7, max
515) without matching. Restricting both groups to 10–30 genes:

| metric | deployed (n=16) | published (n=31) | Mann-Whitney p |
|---|--:|--:|--:|
| n_enriched | 4.06 | 8.00 | **0.124 (n.s.)** |
| frac_dep_pan | 0.027 | 0.118 | **0.233 (n.s.)** |
| biological_support | 0.253 | 0.482 | 0.013 |

The two headline biology gaps — the ones behind "the deployed panel is biologically hollow" —
are **not statistically significant once size is matched**. Only `biological_support` survives,
and that is the hand-curated driver metric the README itself calls the softer number, while
`n_enriched` (the "harder number") is the one that loses significance.

This cuts *against* the paper's own self-criticism: the "biologically hollow" claim is
overstated relative to the evidence. The effect sizes remain large (0.027 vs 0.118) and the
comparison is underpowered, so the honest statement is "directionally consistent but not
established," not either extreme.

### B7. The biology metrics have no random baseline

The six `null-control` panels (`random-20`, `random-24`, `naive-25`, …) carry `meanC_ext` but
**`n_enriched` and `frac_dep_pan` are `NaN`** — the random controls were scored for accuracy
and never for biology. Without that baseline, "the deployed panel yields 3.6 enriched
pathways" is uninterpretable: the reader cannot tell whether that is above or below what 20
arbitrary genes from the same pre-screen would score. This is the cheapest high-value gap to
close in the whole package.

### B8. Two of the seven deployed #1 finishes are against incomplete fields

CESC ranks #1 in a pool with **zero FS methods**; PAAD ranks #1 in a pool with **zero
published signatures**. The honest phrasing is "#1 in 5 arms against the complete competitor
set, plus 2 against partial fields," not a flat 7.

---

## C. What would most improve the paper, in order

1. **Fix the dissociation claim (B1/B2).** Two defensible options; pick one and commit.
   *(a)* Drop "independence" and report the honest result: **no consistent association, with
   strong between-arm heterogeneity (ρ −0.79…+0.67)** — then test that heterogeneity (random
   slopes, or I²) and make it the finding. Heterogeneity across tumour types is more
   interesting than a null and is what the data actually show.
   *(b)* Keep an equivalence framing only if a TOST actually passes at a pre-registered
   margin. On present numbers it does not, so (a) is the realistic route.
   This is the single highest-value change: it converts an unsupported claim into a supported
   one without losing novelty.
2. **Add the random-panel biology baseline (B7).** Score the existing `null-control` panels
   for `n_enriched`/`frac_dep` with the same ORA. One short run; it makes every biology number
   in the paper interpretable and pre-empts the obvious reviewer question.
3. **Re-run the fair stability test with matched inner breadth, all six rivals, and ours
   recomputed in-harness (B3/B4).** Give rivals `M_INNER=40` too, add Univariate-Cox (cheap),
   and compute ours inside the same script. This is the table a methods reviewer will read
   line by line, and it is currently attackable on three counts.
4. **Size-match every biology comparison (B6)**, or report size-adjusted effects with CIs.
   Then restate "biologically hollow" at the strength the evidence supports.
5. **Delete or rewrite `stability_headline.md` (B5).** Contradictory headline files inside a
   submitted package are a credibility problem independent of which is right.
6. **Qualify the 7 deployed #1 finishes (B8)** and keep the honest denominator of 16 cancers
   (ALL/TARGET_ALL are one cohort — already flagged in caveat 2 but still totalled as 17).

---

## D. Not checked

Leakage discipline (train-only variance ranking, frozen cut-points), external-cohort
harmonisation, and the ground-zero bit-identity claim for LUSC were taken as given and not
re-verified here.
