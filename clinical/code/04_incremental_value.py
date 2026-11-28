"""
STEP 04 -- incremental value over a standard clinical model: the clinically decisive comparison.

A prognostic signature earns its place in practice only if it adds to what a clinician already has.
Step 02 computes per cohort x panel: C of a clinical-covariate model, C of the panel alone, and C of
both together, with the panel frozen on the TCGA train fold and nothing refitted externally. This
step turns that into the two statements a clinical reader needs, and guards the trap in between.

  1. STRATIFY BY WHETHER STAGE IS IN THE BASELINE.  Only 20 of 31 external cohorts carry stage; the
     other 11 have an age- or grade-only clinical model, which is a much weaker thing to beat.
     Pooling them nearly DOUBLES the apparent gain (deployed dC = +0.052 pooled vs +0.038
     stage-adjusted). The stage-adjusted subset is the honest number for a clinical claim and is
     what this script reports first.

  2. PAIR THE CLASSES WITHIN COHORT.  "Deployed adds 0.038 and published adds 0.021" compares two
     means over partly different cohorts. The clinical question is sharper: in the SAME cohort, does
     our panel add more to the clinical model than an existing signature does? Paired by cohort,
     Wilcoxon signed-rank, deployed vs the MEAN of the published signatures available there (a max
     would flatter published, which contributes 4-8 panels per cohort against our one).

Inputs : output/external_clinical.tsv (step 02)
Outputs: output/incremental_value.tsv, output/incremental_value.md
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
OUT = os.path.join(ROOT, "output")

D = pd.read_csv(f"{OUT}/external_clinical.tsv", sep="\t")
D["has_stage"] = D.covariates.str.contains("stage")
KINDS = ["deployed", "published", "FS-method", "pathway-4split"]

rows = []
for lab, g in [("stage-adjusted (the quotable subset)", D[D.has_stage]),
               ("no stage in the baseline", D[~D.has_stage]),
               ("all cohorts pooled", D)]:
    for k in KINDS:
        h = g[g.kind == k]
        if not len(h):
            continue
        rows.append(dict(subset=lab, kind=k, cohorts=h.cohort.nunique(), arms=h.arm.nunique(),
                         panels=len(h), C_clinical=round(h.C_clinical.mean(), 4),
                         C_panel_alone=round(h.C_panel.mean(), 4),
                         C_clinical_plus_panel=round(h.C_both.mean(), 4),
                         delta_C=round(h.deltaC.mean(), 4),
                         pct_LR_significant=round(100 * (h.LR_p < 0.05).mean(), 1)))
S = pd.DataFrame(rows)

# ---- paired within cohort: ours vs the mean published signature -------------------------
pair_rows = []
for lab, g in [("stage-adjusted", D[D.has_stage]), ("all cohorts", D)]:
    dep = g[g.kind == "deployed"].groupby("cohort").deltaC.mean()
    for rival in ("published", "FS-method", "pathway-4split"):
        riv = g[g.kind == rival].groupby("cohort").deltaC.mean()
        both = sorted(set(dep.index) & set(riv.index))
        if len(both) < 6:
            continue
        d = pd.Series({c: dep[c] - riv[c] for c in both})
        pair_rows.append(dict(subset=lab, comparison=f"deployed - mean {rival}",
                              cohorts=len(d), mean_diff=round(float(d.mean()), 4),
                              ahead=f"{int((d > 0).sum())}/{len(d)}",
                              p=f"{wilcoxon(d).pvalue:.4f}" if d.abs().sum() > 0 else "—"))
P = pd.DataFrame(pair_rows)

# ---- per arm, stage-adjusted, deployed only ---------------------------------------------
A = (D[D.has_stage & (D.kind == "deployed")]
     .groupby("arm").agg(cohorts=("cohort", "nunique"), events=("events", "sum"),
                         C_clinical=("C_clinical", "mean"), C_both=("C_both", "mean"),
                         delta_C=("deltaC", "mean"), LR_p=("LR_p", "min")).round(4)
     .sort_values("delta_C", ascending=False))

def md_table(df, index=False):
    """Markdown table without pandas.to_markdown -- `tabulate` is not in environment.yml and the
    package must not acquire a new dependency for one formatting call."""
    cols = ([df.index.name or ""] if index else []) + [str(c) for c in df.columns]
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for k, r in df.iterrows():
        cells = ([str(k)] if index else []) + [("" if pd.isna(v) else str(v)) for v in r]
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


S.to_csv(f"{OUT}/incremental_value.tsv", sep="\t", index=False)
md = ["# Incremental value over a standard clinical model", "",
      "Panel frozen on the TCGA train fold; nothing refitted in the external cohort. `delta_C` is",
      "C(clinical + panel) - C(clinical alone).", "",
      "## By panel class, split on whether STAGE is in the clinical baseline", "",
      md_table(S), "",
      "**Read the stage-adjusted block.** The 11 cohorts without stage have an age- or grade-only",
      "baseline, which is far easier to improve on; pooling them nearly doubles the apparent gain.",
      "", "## Paired within cohort — does ours add more than an existing signature?", "",
      md_table(P), "",
      "## Per arm, stage-adjusted, deployed panel", "", md_table(A, index=True), ""]
open(f"{OUT}/incremental_value.md", "w").write("\n".join(md) + "\n")

print(S.to_string(index=False)); print()
print(P.to_string(index=False)); print()
print(A.to_string())
print(f"\n[written] {OUT}/incremental_value.{{tsv,md}}")
