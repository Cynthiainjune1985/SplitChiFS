"""STEP 20 -- the method leaderboard: mean external performance per panel class.

    python scripts/20_method_leaderboard.py      # -> output/method_leaderboard.tsv

WHY THIS EXISTS.  Figure 4 and Table 5 are both built from `output/method_leaderboard.tsv`, and
**nothing in the package wrote it**. It shipped frozen from 2026-08-07 -- 22 deployed panels and 98
published, against the 19 and 87 the corrected benchmark actually has -- so both the figure and the
table were reporting a panel field that no longer exists. This is the second such orphan found
(see scripts/19_paired_class_tests.py for the first); a manuscript display sourced from a file no
code regenerates is how a number outlives its analysis.

Each of the six standard selectors is reported separately, because the interesting comparison is
against the best of them rather than their average -- collapsing them hides that LASSO-Cox and SES
are the ones our panel has to beat.

Input : output/pathway4split_crossarm.tsv
Output: output/method_leaderboard.tsv
"""
import os
import re

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
X = pd.read_csv(f"{ROOT}/output/pathway4split_crossarm.tsv", sep="\t")
FS = ["LASSO-Cox", "Univariate-Cox", "Random-Forest", "RFE", "FBED", "SES"]


def stats(d, label):
    return dict(method=label, C=d.meanC_ext.mean(), AUC=d.meanAUC_ext.mean(),
                HR=d.meanHR_ext.mean(), n_panels=len(d))


rows = [stats(X[X.kind == "deployed"], "Ge pipeline (ours)")]
for m in FS:                                    # match "SES" and "SES-20" alike
    d = X[(X.kind == "FS-method") &
          (X.panel.astype(str).str.replace(r"-\d+$", "", regex=True) == m)]
    if len(d):
        rows.append(stats(d, m))
rows.append(stats(X[X.kind == "pathway-4split"], "pathway-seeded (ours)"))
rows.append(stats(X[X.kind == "published"], "published signatures"))

L = pd.DataFrame(rows)
L.to_csv(f"{ROOT}/output/method_leaderboard.tsv", sep="\t", index=False)
print(L.round(4).to_string(index=False))
print(f"\n{int(L.n_panels.sum())} panels across {X.arm.nunique()} cancers")
print(f"[written] {ROOT}/output/method_leaderboard.tsv")
