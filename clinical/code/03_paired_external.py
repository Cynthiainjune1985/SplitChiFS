"""
STEP 02 -- do the panel CLASSES differ in out-of-cohort added value?

01_external_clinical.py produces one delta-C per (arm, cohort, panel).  Averaging
those by class is not a test: classes are unevenly represented across cohorts, and
a class that happens to appear in the easy cohorts wins on composition alone.  So
the comparison is PAIRED -- within each (arm, cohort), each class is reduced to the
MEAN delta-C over its panels, and the two classes are compared across the cohorts
where both appear.

MEAN, NOT MAX.  The published class contributes 5-8 panels per arm and the deployed
class contributes 1.  Taking each class's best panel would compare a maximum over 8
draws against a single draw and would favour published purely by sampling; taking
the mean asks the question that is actually of interest -- is a panel drawn from this
class better on average.

THE STAGE SPLIT.  Only 18 of 31 cohorts record stage.  In the other 13 the clinical
model is whatever else survived curation -- age, grade, or in CPTAC's case grade
alone -- a much weaker comparator, so every panel's delta-C is inflated there
(0.054 vs 0.028 for the deployed class).  Pooling the two lets the weak-baseline
cohorts drive the result, so the test is reported three ways: all cohorts,
stage-adjusted, and no-stage.  The stage-adjusted stratum is the one that answers
the clinical question and is the one to quote.

Wilcoxon signed-rank, two-sided, on the paired per-cohort differences.

Outputs: output/external_paired.tsv
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = pd.read_csv(f"{ROOT}/output/external_clinical.tsv", sep="\t")
R["has_stage"] = R.covariates.str.contains("stage")

# class names follow this package's vocabulary (deployed / pathway-4split), not
# Pipeline260805's (ours-deployed / ours-pathway)
PAIRS = [("deployed", "published"), ("deployed", "FS-method"),
         ("pathway-4split", "published"), ("pathway-4split", "FS-method"),
         ("FS-method", "published")]
STRATA = [("all", R), ("stage-adjusted", R[R.has_stage]), ("no-stage", R[~R.has_stage])]

# EVENT-WEIGHTED COMPANION.  The Wilcoxon below is a cohort-level test: every cohort is one
# paired observation, so METABRIC's 1,143 events count exactly as much as a 21-event cohort.
# That is the right default (it stops one huge cohort deciding a pan-cancer claim), but it
# also means adding large cohorts cannot move it, which is misleading if the reader assumes
# more patients = more power.  So the weighted mean difference is reported alongside, with a
# 10,000-draw bootstrap over cohorts, weights = events.  Neither is "the" answer; disagreement
# between them is itself the finding.
def weighted(d, w, B=10000, seed=42):
    rng = np.random.default_rng(seed)
    w = np.asarray(w, float); d = np.asarray(d, float)
    if w.sum() <= 0 or len(d) < 3: return np.nan, np.nan, np.nan
    est = float((d * w).sum() / w.sum())
    idx = rng.integers(0, len(d), size=(B, len(d)))
    bs = (d[idx] * w[idx]).sum(1) / w[idx].sum(1)
    return est, float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


rows = []
for tag, D in STRATA:
    EV = D.groupby(["arm", "cohort"]).events.first()
    M = D.groupby(["arm", "cohort", "kind"]).deltaC.mean().unstack()
    for a, b in PAIRS:
        if a not in M.columns or b not in M.columns:
            continue
        m = M[[a, b]].dropna()
        if len(m) < 4:
            continue
        d = m[a] - m[b]
        wv = EV.reindex(m.index).values
        west, wlo, whi = weighted(d.values, wv)
        rows.append(dict(stratum=tag, A=a, B=b, n_cohorts=len(m),
                         mean_A=round(m[a].mean(), 4), mean_B=round(m[b].mean(), 4),
                         diff=round(d.mean(), 4), A_wins=f"{int((d > 0).sum())}/{len(m)}",
                         p=float(f"{wilcoxon(m[a], m[b]).pvalue:.3g}"),
                         events=int(np.nansum(wv)),
                         diff_wt=round(west, 4) if west == west else np.nan,
                         wt_lo=round(wlo, 4) if wlo == wlo else np.nan,
                         wt_hi=round(whi, 4) if whi == whi else np.nan))

T = pd.DataFrame(rows)
T.to_csv(f"{ROOT}/output/external_paired.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
for tag, _ in STRATA:
    S = T[T.stratum == tag]
    n = dict(STRATA)[tag]
    print(f"\n=== {tag}: {n.cohort.nunique()} cohorts, {n.arm.nunique()} arms ===")
    print(S.drop(columns="stratum").to_string(index=False))
print(f"\n[written] {ROOT}/output/external_paired.tsv")
