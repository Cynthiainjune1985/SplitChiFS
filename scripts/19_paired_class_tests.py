"""STEP 19 -- paired class differences: each arm of our pipeline against each reference class.

    python scripts/19_paired_class_tests.py        # -> output/paired_class_tests.tsv

WHY THIS EXISTS.  Table 9 and the Results paragraphs that quote it were built from
`output/paired_class_tests.tsv`, and **nothing in the package wrote that file**. It shipped frozen
from 2026-08-07, so it predates every correction made since -- the training cohorts counted as
external in three arms, MESO's own panels sitting in the published class, the unpinned frozen
panels, CESC/SKCM's missing selectors, and the 19-arm set. A manuscript table sourced from a file
no code regenerates is exactly how a number outlives the analysis that produced it.

WHAT IT COMPUTES.  For each of the two arms of our pipeline (deployed, pathway-4split) against each
external reference class (published, FS-method), per cancer, with the comparator class reduced to
its MEAN rather than its best member -- published contributes 4-8 panels per cancer against our one,
so a max would compare many draws with a single draw. Six axes: external C, AUC, HR per SD, KEGG
support, n_enriched, frac_dep. Wilcoxon signed-rank, two-sided, paired by cancer. Holm is applied
across all 24 tests in the table, which is what the manuscript states.

The analysis set is the 19 cancers (see scripts/_arm_io.py::EXCLUDE_ARMS).

Input : output/pathway4split_crossarm.tsv
Output: output/paired_class_tests.tsv
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, f"{ROOT}/scripts")

X = pd.read_csv(f"{ROOT}/output/pathway4split_crossarm.tsv", sep="\t")
X = X[X.kind.isin(["deployed", "published", "FS-method", "pathway-4split"])]

AXES = [("external C", "meanC_ext"), ("external AUC", "meanAUC_ext"), ("HR per SD", "meanHR_ext"),
        ("KEGG support", "biological_support"), ("n_enriched", "n_enriched"),
        ("frac_dep", "frac_dep_pan")]
rows = []
for label, col in AXES:
    for A in ("deployed", "pathway-4split"):
        for B in ("published", "FS-method"):
            a, b, arms = [], [], []
            for arm, g in X.groupby("arm"):
                ga = g[g.kind == A][col].dropna()
                gb = g[g.kind == B][col].dropna()
                if not len(ga) or not len(gb):
                    continue
                a.append(float(ga.mean())); b.append(float(gb.mean())); arms.append(arm)
            if len(a) < 5:
                continue
            a, b = np.array(a), np.array(b)
            d = a - b
            try:
                p = float(wilcoxon(d).pvalue)
            except Exception:
                p = np.nan
            rows.append(dict(metric=label, A=A, B=B, n=len(d),
                             A_mean=round(a.mean(), 4), B_mean=round(b.mean(), 4),
                             diff=round(float(d.mean()), 4),
                             wins=f"{int((d > 0).sum())}/{len(d)}", p=p))

R = pd.DataFrame(rows).sort_values("p").reset_index(drop=True)
# Holm across all tests in the table, declared before looking at which pass
m, alive = len(R), True
holm = []
for i, p in enumerate(R.p):
    alive = alive and (p <= 0.05 / (m - i))
    holm.append("yes" if alive else "no")
R["holm_p05"] = holm
R.to_csv(f"{ROOT}/output/paired_class_tests.tsv", sep="\t", index=False)

print(R.to_string(index=False))
print(f"\n{int((R.holm_p05 == 'yes').sum())} of {len(R)} tests survive Holm "
      f"(threshold {0.05/len(R):.4f} for the smallest p)")
print(f"[written] {ROOT}/output/paired_class_tests.tsv")
