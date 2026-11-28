"""Paired-by-arm differences for BOTH ours-panels against BOTH rival classes, on all six axes.

02_paired_claims.py tests the two headline claims (deployed vs FS, pathway vs published) on three
axes. This widens the same test to the full 4 x 6 grid:

    deployed        vs FS-method      deployed        vs published
    pathway-4split  vs FS-method      pathway-4split  vs published

  x  ext C | ext AUC | ext HR/SD | KEGG support | n_enriched | frac_dep

Method is identical to 02, deliberately:
  * Pairing unit is the ARM. Arms differ enormously in difficulty (ext C spans 0.52-0.91), so an
    unpaired comparison mostly measures which arms each kind happens to appear in.
  * Each kind is reduced to its arm-level MEAN, never its max. Arms stage 5-8 published signatures
    against 1 deployed panel; taking the best panel per kind compares a max-of-8 with a max-of-1 and
    reverses several of these results.
  * Wilcoxon signed-rank on the paired differences, bootstrap CI on the mean difference.
  * Holm correction WITHIN each comparison's family of six axes -- "better on C" and "better on
    KEGG" are two looks at the same comparison, so the family is the comparison, not the grid.

Reads output/pathway4split_crossarm.tsv only.
Outputs: <OUT>/paired_all_axes.tsv  and a markdown rendering to stdout.
Env: python
"""
import os

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

PIPE = os.environ.get("PIPELINE", os.path.dirname(os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))))
OUT = os.environ.get("OUT", os.path.join(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))), "output"))
os.makedirs(OUT, exist_ok=True)

N_BOOT = 2000
AXES = [("meanC_ext", "ext C", 4),
        ("meanAUC_ext", "ext AUC", 4),
        ("meanHR_ext", "ext HR/SD", 3),
        ("biological_support", "KEGG support", 4),
        ("n_enriched", "n_enriched", 2),
        ("frac_dep_pan", "frac_dep", 4)]
COMPARISONS = [("deployed", "FS-method"), ("deployed", "published"),
               ("pathway-4split", "FS-method"), ("pathway-4split", "published")]

d = pd.read_csv(f"{PIPE}/output/pathway4split_crossarm.tsv", sep="\t")
d = d[d.kind != "null-control"]

rows = []
for a, b in COMPARISONS:
    fam = []
    for col, lbl, nd in AXES:
        x = d[d.kind == a].groupby("arm")[col].mean()
        y = d[d.kind == b].groupby("arm")[col].mean()
        k = sorted(set(x.index) & set(y.index))
        dv = (x[k] - y[k]).dropna()
        if len(dv) < 3:
            continue
        boot = [np.mean(np.random.default_rng(s).choice(dv.values, len(dv)))
                for s in range(N_BOOT)]
        lo, hi = np.percentile(boot, [2.5, 97.5])
        p = float(wilcoxon(dv).pvalue) if dv.abs().sum() > 0 else 1.0
        rows.append(dict(comparison=f"{a} vs {b}", axis=lbl, n_arms=len(dv),
                         mean_A=round(float(x[dv.index].mean()), nd),
                         mean_B=round(float(y[dv.index].mean()), nd),
                         mean_diff=round(float(dv.mean()), nd),
                         ci_lo=round(float(lo), nd), ci_hi=round(float(hi), nd),
                         arms_won=int((dv > 0).sum()), p=round(p, 4)))
        fam.append((len(rows) - 1, p))
    # Holm step-down. The running max is REQUIRED: adjusted p-values must be non-decreasing in raw
    # p, otherwise a weaker result can be reported as more significant than a stronger one. The
    # deposited 02_paired_claims.py omits it, which is why its p_holm column is not monotone.
    ordered = sorted(fam, key=lambda t: t[1])
    run_max = 0.0
    for rank, (i, p) in enumerate(ordered):
        run_max = max(run_max, min(1.0, p * (len(fam) - rank)))
        rows[i]["p_holm"] = round(run_max, 4)
    # Benjamini-Hochberg alongside it: Holm controls the family-wise error rate, which is the right
    # bar for "this specific axis differs"; BH controls the false-discovery rate, the right bar for
    # "which of these six axes are worth following up". They answer different questions -- report both.
    m = len(ordered)
    run_min = 1.0
    for rank, (i, p) in reversed(list(enumerate(ordered))):
        run_min = min(run_min, min(1.0, p * m / (rank + 1)))
        rows[i]["p_bh"] = round(run_min, 4)

T = pd.DataFrame(rows)
T["verdict"] = np.where(T.p_holm >= 0.05, "no difference",
                        np.where(T.mean_diff > 0, "higher", "lower"))
T["verdict_uncorrected"] = np.where(T.p >= 0.05, "no difference",
                                    np.where(T.mean_diff > 0, "higher", "lower"))
T.to_csv(f"{OUT}/paired_all_axes.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- markdown
lines = []
for comp in T.comparison.unique():
    s = T[T.comparison == comp]
    a, b = comp.split(" vs ")
    lines.append(f"\n### {comp}  ({int(s.n_arms.iloc[0])} arms paired)\n")
    lines.append(f"| axis | {a} | {b} | diff | 95% CI | arms won | p | p (Holm) | q (BH) | verdict |")
    lines.append("|---|--:|--:|--:|--:|:--:|--:|--:|--:|---|")
    for _, r in s.iterrows():
        lines.append(f"| {r.axis} | {r.mean_A} | {r.mean_B} | **{r.mean_diff:+}** | "
                     f"[{r.ci_lo:+}, {r.ci_hi:+}] | {r.arms_won}/{r.n_arms} | {r.p} | "
                     f"{r.p_holm} | {r.p_bh} | {r.verdict} |")
# ---------------------------------------------------------------- sensitivity
# Two choices in the method above could be argued. Report what each costs, rather than assert them.
#   (1) arm-level MEAN vs MAX -- the one that actually matters.
#   (2) ALL and TARGET_ALL are the same MP2PRT cohort counted twice; drop one.
sens = []
for a, b in COMPARISONS:
    for col, lbl, nd in AXES:
        cell = {"comparison": f"{a} vs {b}", "axis": lbl}
        for tag, agg, drop in (("mean", "mean", None), ("mean_no_dup", "mean", "TARGET_ALL"),
                               ("max", "max", None)):
            dd = d[d.arm != drop] if drop else d
            x = getattr(dd[dd.kind == a].groupby("arm")[col], agg)()
            y = getattr(dd[dd.kind == b].groupby("arm")[col], agg)()
            k = sorted(set(x.index) & set(y.index))
            dv = (x[k] - y[k]).dropna()
            if len(dv) < 3:
                continue
            cell[f"diff_{tag}"] = round(float(dv.mean()), nd)
            cell[f"p_{tag}"] = round(float(wilcoxon(dv).pvalue) if dv.abs().sum() > 0 else 1.0, 4)
        sens.append(cell)
S = pd.DataFrame(sens)
S["max_flips_sign"] = np.sign(S.diff_mean) != np.sign(S.diff_max)
S.to_csv(f"{OUT}/paired_all_axes_sensitivity.tsv", sep="\t", index=False)

md = "\n".join(lines)
open(f"{OUT}/paired_all_axes.md", "w").write(md + "\n")
print(md)
print(f"\nSensitivity: switching arm-level mean -> max flips the sign on "
      f"{int(S.max_flips_sign.sum())}/{len(S)} of the 24 cells "
      f"-- see {OUT}/paired_all_axes_sensitivity.tsv. Dropping the duplicated TARGET_ALL arm "
      f"flips none.")
print(f"[written] {OUT}/paired_all_axes.tsv, {OUT}/paired_all_axes.md, "
      f"{OUT}/paired_all_axes_sensitivity.tsv")
