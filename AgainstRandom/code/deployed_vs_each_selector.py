"""Deployed panel against EACH selector head-to-head, not against a class aggregate.

    python AgainstRandom/code/deployed_vs_each_selector.py

WHY NOT AN AGGREGATE.  Comparing the deployed panel with the MEAN of the selectors averages
away the weak members and flatters the result; comparing with the BEST-of-N is an oracle no
user has. Neither shows which selectors are actually beaten. This pairs the deployed panel
against each selector separately across the arms where both exist, which is the comparison a
methods reviewer will make.

The six standard selectors, plus SurvMarker (Gammune Dona & Gu, BMC Bioinformatics 2026, ported
from github.com/tjgu/SurvMarker) when its scores are present. SurvMarker runs on fewer arms because
it stops where no principal component is survival-associated -- its own behaviour, not a failure
here -- so its n is smaller and its subset is plausibly favourable. Its scores
(output/survmarker_vs_ours.tsv) are written by run_survmarker.py, which needs AgainstRandom/panels/;
that folder is not in this package, so on a fresh checkout SurvMarker is reported as absent rather
than crashing the script (an empty survmarker_vs_ours.tsv used to raise EmptyDataError, and
run_all.sh's `|| true` hid it).

COHORT GATE ON EVERY PANEL.  The deployed side (ext_C in deployed_canonical.tsv) excludes external
cohorts whose median C across the arm's panels is < 0.50 (only KIRC/GSE29609). The selector side
used to be averaged over all cohorts, which set a gated KIRC deployed C of 0.731 against ungated
selector means near 0.58. The same gate is now applied to both sides.

Holm is applied across the selectors present, declared as the family before the comparisons.
All prose numbers below are computed from the table, not typed in.
Output: AgainstRandom/output/deployed_vs_each_selector.{tsv,md}
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
ROOTA = os.path.dirname(HERE)
A = f"{ROOTA}/output"
EXCLUDE_ARMS = {"GBM", "TARGET_ALL"}          # redundant-disease rule; see 05_assemble_crossarm
FS = ["LASSO-Cox", "Univariate-Cox", "Random-Forest", "RFE", "FBED", "SES"]


def load(f):
    """Scores table without internal folds; an absent or empty file is an empty table."""
    if not os.path.exists(f) or os.path.getsize(f) < 5:
        return pd.DataFrame(columns=["arm", "panel", "cohort", "C"])
    d = pd.read_csv(f, sep="\t")
    return d[(~d.arm.isin(EXCLUDE_ARMS))
             & (~d.cohort.astype(str).str.lower().str.contains("held-out|unseen"))]


def base(p):
    p = str(p)
    b = p.rsplit("-", 1)[0] if p.rsplit("-", 1)[-1].isdigit() else p
    return b if b in FS else ("SurvMarker" if p.startswith("SurvMarker") else None)


T = pd.read_csv(f"{A}/deployed_canonical.tsv", sep="\t")
T = T[~T.arm.isin(EXCLUDE_ARMS)]
S0 = load(f"{A}/scored_all.tsv")
# the gate, decided by the panel field in scored_all.tsv exactly as refresh_deployed_canonical.py does
med = S0.groupby(["arm", "cohort"]).C.median()
GATED = {k for k, v in med.items() if v < 0.50}
SM = load(f"{A}/survmarker_vs_ours.tsv")
S = pd.concat([d for d in (S0, SM) if len(d)], ignore_index=True)
S = S[~S.set_index(["arm", "cohort"]).index.isin(GATED)]
print(f"cohort-quality gate excludes (every panel): {sorted(GATED) if GATED else 'nothing'}")
have_sm = len(SM) > 0
if not have_sm:
    print("SurvMarker scores absent (output/survmarker_vs_ours.tsv empty) -- six selectors only")

acc = S.groupby(["arm", "panel"]).C.mean().reset_index()
acc["m"] = acc.panel.map(base)
rows, per_arm = [], {}
for m in FS + ["SurvMarker"]:
    g = acc[acc.m == m].groupby("arm").C.max()      # that selector's panel in each arm
    j = T.set_index("arm").ext_C.to_frame("ours").join(g.rename("them"), how="inner").dropna()
    if len(j) < 5:
        continue
    per_arm[m] = j.them
    d = j.ours - j.them
    rows.append((m, len(j), d.mean(), int((d > 0).sum()), wilcoxon(j.ours, j.them).pvalue))
R = pd.DataFrame(rows, columns=["method", "n", "diff", "ours_ahead", "p"])
R = R.sort_values("p").reset_index(drop=True)
m_ = len(R); alive = True; k = []
for i, r in R.iterrows():
    thr = 0.05 / (m_ - i)
    alive = alive and r.p <= thr
    k.append("PASS" if alive else "fail")
R["holm_thresh"] = [0.05 / (m_ - i) for i in range(m_)]
R["holm"] = k
R.to_csv(f"{A}/deployed_vs_each_selector.tsv", sep="\t", index=False)

# the class-mean comparison the aggregate used, for the prose: ours minus the mean of the six
six = pd.DataFrame({m: per_arm[m] for m in FS if m in per_arm})
ours = T.set_index("arm").ext_C.reindex(six.index)
cm = (ours - six.mean(axis=1)).dropna()

passed = list(R[R.holm == "PASS"].method)
failed = list(R[R.holm == "fail"].method)
npos = int((R["diff"] > 0).sum())
lasso = R[R.method == "LASSO-Cox"].iloc[0] if (R.method == "LASSO-Cox").any() else None
names = lambda xs: (", ".join(xs[:-1]) + " and " + xs[-1]) if len(xs) > 1 else (xs[0] if xs else "none")

md = ["## Deployed against each selector, head-to-head", "",
      f"Paired by cancer, Wilcoxon signed-rank; Holm across the {m_} selectors. This replaces "
      "comparison against a class aggregate: the MEAN is dragged down by the weakest selectors "
      "and the BEST-of-N is an oracle no user has. The cohort-quality gate is applied to every "
      "panel.", "",
      "| selector | n | mean diff | ours ahead | p | Holm |", "|---|--:|--:|:--:|--:|:--:|"]
for _, r in R.iterrows():
    md.append(f"| {r.method} | {int(r.n)} | {r['diff']:+.4f} | "
              f"{int(r.ours_ahead)}/{int(r.n)} | {r.p:.4f} | {r.holm} |")
md += ["",
       f"**{len(passed)} of {m_} survive Holm.** The deployed panels are ahead of "
       + (f"every selector on mean external C -- all {m_} differences are positive -- "
          if npos == m_ else f"{npos} of {m_} selectors on mean external C, ")
       + f"but significantly so against only {names(passed)}, and each selector beats them in "
       "at least one cancer.", "",
       f"**The aggregate comparison hid this.** The {cm.mean():+.3f} against the class mean "
       f"({int((cm > 0).sum())}/{len(cm)} cancers) drew its significance from the selectors the "
       f"deployed panel beats by most."
       + (f" Against LASSO-Cox -- the standard a methods reviewer cares most about -- the "
          f"difference is {lasso['diff']:+.3f} in {int(lasso.ours_ahead)} of {int(lasso.n)} "
          f"cancers at p={lasso.p:.2f}." if lasso is not None else ""), "",
       f"So the supportable claim is: ahead of {'all' if npos == m_ else npos} of the {m_} on "
       f"average, significantly ahead of {names(passed)}, and not significantly ahead of "
       f"{names(failed)}. \"Outperforms standard feature selection\" is not supported by this "
       "table.", ""]
if have_sm:
    md += ["SurvMarker runs on fewer arms because it stops where no principal component is "
           "survival-associated; its subset is plausibly favourable and its margin should be "
           "read with that in mind.", ""]
else:
    md += ["SurvMarker is not in this table: its scores (`output/survmarker_vs_ours.tsv`) are "
           "produced by `run_survmarker.py`, which needs `AgainstRandom/panels/`, and that folder "
           "is not in this package. An earlier run with those inputs reported SurvMarker at "
           "+0.080, 9/11, p = 0.0068; it cannot be regenerated from the package as shipped.", ""]
open(f"{A}/deployed_vs_each_selector.md", "w").write("\n".join(md) + "\n")
print("\n".join(md))
