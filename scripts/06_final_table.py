"""STEP 02 -- deployed vs pathway-4split per cancer, each metric ranked among all competing panels.

Consumes output/pathway4split_crossarm.tsv (written by 01_assemble_crossarm.py) and emits the
headline table: two rows per cancer (the deployed `ours-*` panel and the pathway-4split panel),
with every metric shown as `value (rank/pool)`.

RANKING POOL = deployed + published + all six FS-method panels + pathway-4split, per cancer.
Null controls (random-*, naive-*) are excluded from the pool so they cannot inflate ranks.
Ties take the better rank (method="min"). A metric with no value in an arm shows as "—" and that
arm's pool for that metric shrinks to the number of panels that do have it (hence per-cell
denominators can differ within a row).

Outputs: output/ours_vs_pathway_rank.tsv   (tidy)
         output/ours_vs_pathway_rank.md    (markdown, as reported)
Env: python
"""
import os
import numpy as np, pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.environ.get("P4S_OUTPUT", os.path.join(_HERE, "..", "output"))
SRC = os.path.join(OUTDIR, "pathway4split_crossarm.tsv")

MET = [("meanC_ext", "ext C"), ("meanAUC_ext", "ext AUC"), ("meanHR_ext", "ext HR/SD"),
       ("sig_num", "sig"), ("biological_support", "KEGG support"),
       ("n_enriched", "n_enr"), ("frac_dep_pan", "frac_dep")]
POOL_KINDS = ["deployed", "published", "FS-method", "pathway-4split"]


def sig_fraction(x):
    """'2/3' -> 0.667 so `sig` can be ranked like any other metric."""
    try:
        a, b = str(x).split("/")
        return float(a) / float(b)
    except Exception:
        return np.nan


def fmt(o, col, value):
    if col == "sig_num":
        return str(o.sig_ext)
    if col == "n_enriched":
        return str(int(value))
    if col == "meanHR_ext":
        return f"{value:.2f}"
    return f"{value:.3f}"


def cell(pool, o, col):
    v = o[col]
    valid = pool[col].notna()
    m = int(valid.sum())
    if pd.isna(v) or m == 0:
        return "—"
    r = int(pool.loc[valid, col].rank(ascending=False, method="min").loc[o.name])
    return f"{fmt(o, col, v)} ({r}/{m})"


T = pd.read_csv(SRC, sep="\t")
P = T[T.kind.isin(POOL_KINDS)].copy()
P["sig_num"] = P.sig_ext.map(sig_fraction)

rows = []
for arm in sorted(P.arm.unique()):
    pool = P[P.arm == arm]
    picks = [("deployed", pool[pool.kind == "deployed"]),
             ("pathway", pool[pool.kind == "pathway-4split"])]
    for label, sub in picks:
        sub = sub.sort_values("meanC_ext", ascending=False)
        if not len(sub):
            rows.append({"cancer": arm, "row": label, "panel": "— none —",
                         **{lab: "—" for _, lab in MET}})
            continue
        o = sub.iloc[0]        # best-scoring panel of that kind in this arm
        rows.append({"cancer": arm, "row": label, "panel": o.panel,
                     **{lab: cell(pool, o, col) for col, lab in MET}})

R = pd.DataFrame(rows)
R.to_csv(f"{OUTDIR}/ours_vs_pathway_rank.tsv", sep="\t", index=False)

lines = ["| cancer | row | panel | " + " | ".join(lab for _, lab in MET) + " |",
         "|---|---|---|" + "--:|" * len(MET)]
for _, r in R.iterrows():
    head = f"**{r.cancer}**" if r.row == "deployed" else ""
    lines.append(f"| {head} | {r.row} | {r.panel} | "
                 + " | ".join(str(r[lab]) for _, lab in MET) + " |")
md = "\n".join(lines)
open(f"{OUTDIR}/ours_vs_pathway_rank.md", "w").write(md + "\n")
print(md)

firsts = [r.cancer for _, r in R.iterrows()
          if any(str(r[lab]).endswith("(1/" + str(n) + ")")
                 for _, lab in [MET[0]] for n in range(2, 40))]
print(f"\n{R.cancer.nunique()} cancers | deployed-or-pathway ranked #1 on ext C in: "
      f"{len(set(firsts))} -> {sorted(set(firsts))}")
print(f"saved -> {OUTDIR}/ours_vs_pathway_rank.tsv, {OUTDIR}/ours_vs_pathway_rank.md")
