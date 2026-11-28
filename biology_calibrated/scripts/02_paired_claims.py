"""
Paired-by-arm tests behind the two comparative claims in RESULTS_SUMMARY.md.

The summary states its by-kind orderings as means. Means alone cannot support
"equal or better" or "indistinguishable" -- both are statistical claims and need
a paired test, because arms differ enormously in difficulty (ext C ranges ~0.52
to ~0.91) and an unpaired comparison mostly measures which arms each kind
happens to appear in.

Pairing unit is the ARM: each kind is reduced to its arm-level mean, then the
two kinds are compared on the arms where both exist. Wilcoxon signed-rank, with
a bootstrap CI on the mean difference.

  claim 1  deployed        vs the six FS methods
  claim 2  pathway-4split  vs the bespoke published signatures

Holm correction is reported within each claim's family of three axes, because
"better on C" and "better on KEGG" are two looks at the same comparison.

Reads output/pathway4split_crossarm.tsv only.
Outputs: <OUT>/paired_claims.tsv
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

PIPE = os.environ.get("PIPELINE", "/UPSTREAM/MS/Pipeline")
OUT = os.environ.get("OUT", os.path.join(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))), "tables"))
os.makedirs(OUT, exist_ok=True)
N_BOOT = 2000
AXES = {"meanC_ext": "C", "frac_dep_pan": "frac_dep", "biological_support": "KEGG support"}
CLAIMS = [("deployed", "FS-method"), ("pathway-4split", "published")]

d = pd.read_csv(f"{PIPE}/output/pathway4split_crossarm.tsv", sep="\t")
d = d[d.kind != "null-control"]

rows = []
for a, b in CLAIMS:
    ps = []
    for col, lbl in AXES.items():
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
        rows.append(dict(claim=f"{a} vs {b}", axis=lbl, n_arms=len(dv),
                         mean_diff=round(float(dv.mean()), 4),
                         ci_lo=round(float(lo), 4), ci_hi=round(float(hi), 4),
                         arms_won=int((dv > 0).sum()), p=round(p, 4)))
        ps.append((len(rows) - 1, p))
    # Holm within this claim's three axes
    for rank, (i, p) in enumerate(sorted(ps, key=lambda t: t[1])):
        rows[i]["p_holm"] = round(min(1.0, p * (len(ps) - rank)), 4)

T = pd.DataFrame(rows)
T["verdict"] = np.where(T.p_holm >= 0.05, "no difference",
                        np.where(T.mean_diff > 0, "higher", "lower"))
T["verdict_uncorrected"] = np.where(T.p >= 0.05, "no difference",
                                    np.where(T.mean_diff > 0, "higher", "lower"))
T.to_csv(f"{OUT}/paired_claims.tsv", sep="\t", index=False)

pd.set_option("display.width", 200)
print(T.to_string(index=False))
print(f"\n[written] {OUT}/paired_claims.tsv")
