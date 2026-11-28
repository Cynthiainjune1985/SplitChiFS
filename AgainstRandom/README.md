# AgainstRandom — what a blind pick achieves, and what beats it

A `C = 0.62` on external validation is only meaningful next to the C a **random gene set of the
same size** reaches on the same cohorts through the same model. This module supplies that null,
and re-tests every panel against it.

The question came from a co-author: *测试下随机选几组 features 作为 control，看看是不是 C-index
都达到 0.6 以上了，看看你的方法和这个盲选的有没有明显拉开差距.* It is the right question and it
had not been asked properly anywhere in this project.

```bash
python AgainstRandom/code/run_survmarker.py        # SurvMarker, both directions
python AgainstRandom/code/run_random_control.py         # the random-panel null   <- the point
python AgainstRandom/code/deployed_vs_each_selector.py  # head-to-head vs all seven selectors
```

Read-only on the rest of the package: expression, cohorts and competitor panels are read from
`../data` and `../inputs`, and nothing outside `AgainstRandom/` is written. `verify.py` at the
package root is unaffected.

---

> **Arm set.** The analysis set is **19 cancers**. GBM and TARGET_ALL are excluded under one
> redundancy rule -- TARGET_ALL duplicates ALL exactly (same panel, same MP2PRT cohort, identical
> C) and GBM duplicates LGG as glioma with a fifth of the external evidence. `run_random_control.py`
> applies the same exclusion, so the random-null figures, the paired tests and the canonical panel
> set are all on the same 19 arms. Each arm's null is independent -- drawn from that arm's own
> candidate pool, scored on that arm's own cohorts -- so the exclusion changes only the denominator.

## 1. The random null

Per cancer: 50 random gene sets, each the size of that arm's deployed panel, drawn from the
**same top-1,000-by-training-variance pool every method selects from**, scored through the
identical protocol — CGB-on-rank, 300 estimators, lr 0.1, seed 42, fitted on the TCGA train
fold, evaluated on the external cohorts, 36-month AUC landmark.

Drawing from all ~20,000 genes would be a flattering control. The variance screen already
enriches for genes that vary and every method starts there, so the honest question is: **once
you are inside the candidate pool, does the selection step add anything, or would any 20 genes
do?**

**A random panel is not expected to sit at 0.5.** Correlated expression means any set of
high-variance genes carries some prognostic signal. The finding is the size of the gap.

| | |
|---|---|
| mean random C across the benchmarked cancers | **0.575** |
| range | 0.516 (PAAD) – 0.688 (LGG) |
| cancers where **most** random panels reach C ≥ 0.60 | **4** — KIRC, LGG, LIHC, UVM |
| worst case | **LGG: 100% of random panels ≥ 0.60, mean 0.688** |
| cleanest cases | COADREAD, STAD — no random panel reaches 0.60 |

A bare "C ≈ 0.6" claim is uninterpretable without its arm's null. In LGG a blind pick of 48
high-variance genes — the size of that arm's deployed panel — averages 0.688, higher than most
published signatures in most cancers.

## 2. Every method against that null

Each panel is compared with **its own arm's** random distribution; p is the fraction of random
draws that match or beat it.

| class | n | mean C | beats random at p<0.05 | median p |
|---|--:|--:|:--:|--:|
| **ours, canonical (one per cancer)** | 19 | 0.633 | 10/19 | 0.040 |
| published + six FS | 189 | 0.605 | 45/189 | 0.140 |
| pathway-seeded | 20 | 0.597 | 3/20 | 0.450 |
| SurvMarker | 11 | 0.581 | 1/11 | 0.440 |

The canonical row is the one to quote: one panel per cancer, no aliases or duplicates double-counted. It beats its own arm's null in 10 of 19 cancers, the best rate of any class -- and still fails in the remaining 9. That is the honest headline.

**Collapsed to one panel per cancer** (`output/deployed_canonical.tsv`, see §4): mean C **0.6326**, beats random in **10 of 19** arms, median p **0.040**.

## 3. SurvMarker, both directions


**SurvMarker** (Gammune Dona & Gu, *BMC Bioinformatics* 2026, 10.1186/s12859-026-06461-9),
ported from `github.com/tjgu/SurvMarker`, not reimplemented from the abstract. Two details the
paper's text alone does not give and that decide the result: PC weights are **eigenvalues**, not
Cox z; and the null **samples non-significant PCs** rather than permuting labels.

* *on our axis*: ours ahead by **+0.062 C (p=0.012)**, +0.081 AUC (p=0.027), +0.313 HR (p=0.003)
  over the 12 arms where it runs. It declines to run on 7 arms where no PC is survival-associated
  — the package's own `stop()`, not a failure here.
* *on its axis*: our genes are **not** enriched under its FDR — 3/24 deployed panels beat a
  size-matched random draw.

Both are true and not contradictory. SurvMarker rewards genes aligned with dominant variance
axes; ours selects genes that predict independently. Each looks unimpressive on the other's
yardstick, and out-of-cohort transfer is the one that matters for a deployable biomarker.

## 4. One panel per cancer

`output/deployed_canonical.tsv`. The scored field contained multiple deployed rows per arm: eight were pure aliases (identical gene sets under two names) and five arms carried genuinely different panels. Resolved to **19** — 16 from the pipeline's `final_panel.tsv`, 3 frozen by author decision.

**The three frozen arms are the ones a re-run will not reproduce**, and Methods must say so:

| arm | shipped | what `run_all.sh` regenerates |
|---|---|---|
| KIRC | ours-deployed25, C 0.731, p=0.04 | ours-26, C 0.696, p=0.40 |
| MESO | BIRC5+CEP55, C 0.693, p=0.00 | BIRC5+CEP55 (author decision; ours-13 / ours-27 superseded) |
| SKCM | ours-25 (MS panel), C 0.600 | ours-24, C 0.571 |

LAML resolves to `discovery_herold/final_panel.tsv`, not the TCGA-trained branch.

## 5. Caveats that belong with these numbers

**KIRC's cohort gate.** `GSE29609` has median C **0.374** across all 18 panels and is excluded —
the only cohort in the set that fails. The gate is decided by the panel field and applied
uniformly to every panel *and* every random draw; excluding it for one and not the other would
be the real error. It lifts KIRC's deployed panel 0.598 → 0.731 and its random baseline to 0.664.

**ALL and TARGET_ALL were not independent** -- same panel, same MP2PRT cohort, identical C -- and
TARGET_ALL is now excluded for that reason, together with GBM. See the arm-set note above.

**MP2PRT carries ~1,035 genes, not the transcriptome.** Panel genes outside that set are imputed
at rank 0.5, so both ALL arms' absolute C is depressed. It applies equally to every panel and to
the random draws, so within-arm comparisons stay fair — 0.586 there does not mean what 0.586
means in BRCA.

**50 draws caps p-value resolution at 0.02.** `p=0.00` means "better than all 50", not a precise
value. Raise `N_RAND` to 500 before publication.

**NCARD is absent** from every cohort loader here, as everywhere else in this package.

## 6. What to claim

> One panel per cancer across 19 tumour types, 16 regenerated end-to-end from the expression matrix, beating a
> size-matched random panel drawn from the same candidate pool in 10 of 19 -- more often than
> any competitor class, and in cancers where the null itself is well below 0.6.

Reporting the null is a strength. It converts the weak arms (SKCM p=0.42, LUAD and STAD p=0.18,
KIRC's other panels) from unexplained underperformance into cancers where this data carries little
transferable signal above chance, and it makes the strong arms mean something.
