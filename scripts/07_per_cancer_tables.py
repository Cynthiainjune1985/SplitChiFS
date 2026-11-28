"""STEP 07 -- one full table per cancer: EVERY panel, every metric as `value (rank / pool)`.

Extends the two-row headline (deployed vs pathway) to the complete competitor set: the deployed
`ours-*` panel, the pathway-4split panel(s), all six feature-selection methods, and every published
signature. Rows sorted by mean external C. Each metric cell carries the panel's rank within that
cancer's pool for that metric (ties -> better rank; a panel missing a metric shrinks that metric's
pool, so per-cell denominators can differ). Null controls (random-*, naive-*) are shown unranked
for reference and excluded from the pool.

Consumes output/pathway4split_crossarm.tsv (post cohort-quality gate, so KIRC is corrected).
Output: output/per_cancer_full_tables.md
Env: python
"""
import os
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.environ.get("P4S_OUTPUT", os.path.join(HERE, "..", "output"))
SRC = os.path.join(OUTDIR, "pathway4split_crossarm.tsv")

MET = [("meanC_ext", "ext C"), ("meanAUC_ext", "ext AUC"), ("meanHR_ext", "ext HR/SD"),
       ("sig_num", "sig"), ("biological_support", "KEGG support"),
       ("n_enriched", "n_enr"), ("frac_dep_pan", "frac_dep")]
POOL_KINDS = ["deployed", "published", "FS-method", "pathway-4split"]


def sig_fraction(x):
    try:
        a, b = str(x).split("/"); return float(a) / float(b)
    except Exception:
        return np.nan


def fmt(o, col, v):
    if col == "sig_num": return str(o.sig_ext)
    if col == "n_enriched": return str(int(v))
    if col == "meanHR_ext": return f"{v:.2f}"
    return f"{v:.3f}"


def cell(pool, o, col):
    v = o[col]
    valid = pool[col].notna(); m = int(valid.sum())
    if pd.isna(v) or m == 0: return "—"
    r = int(pool.loc[valid, col].rank(ascending=False, method="min").loc[o.name])
    return f"{fmt(o, col, v)} ({r}/{m})"


T = pd.read_csv(SRC, sep="\t")
T["sig_num"] = T.sig_ext.map(sig_fraction)

lines = [
    "# Full per-cancer benchmark — every panel, every metric ranked\n",
    "One table per cancer. Each metric is `value (rank / pool)`; **pool = deployed + pathway-4split +"
    " six FS methods + all published signatures** for that cancer (null controls shown unranked, "
    "excluded from the pool). Ties take the better rank; a blank (`—`) shrinks that metric's pool. "
    "KIRC reflects the GSE29609 cohort-quality gate. Source: `output/pathway4split_crossarm.tsv`.\n",
    "**kind** — `deployed` = ours (gene-level 4-split), `pathway` = ours (pathway-4split), "
    "`FS` = standard selector, `pub` = published/commercial signature, `null` = random/naive control.\n",
]

KIND_SHORT = {"deployed": "**deployed (ours)**", "pathway-4split": "**pathway (ours)**",
              "FS-method": "FS", "published": "pub", "null-control": "null"}

for arm in sorted(T.arm.unique()):
    g = T[T.arm == arm].copy()
    pool = g[g.kind.isin(POOL_KINDS)]
    g = g.sort_values("meanC_ext", ascending=False)
    kc = pool.kind.value_counts().to_dict()
    lines.append(f"\n## {arm} — {len(pool)} panels "
                 f"({kc.get('published',0)} published, {kc.get('FS-method',0)} FS, "
                 f"{kc.get('deployed',0)} deployed, {kc.get('pathway-4split',0)} pathway)\n")
    lines.append("| panel | kind | n | ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |")
    lines.append("|---|---|--:|--:|--:|--:|--:|--:|--:|--:|")
    for _, o in g.iterrows():
        ranked = o.kind in POOL_KINDS
        nm = o.panel
        if o.kind in ("deployed", "pathway-4split"): nm = f"**{nm}**"
        n = "—" if pd.isna(o["n"]) else str(int(o["n"]))
        cells = []
        for col, _lab in MET:
            if ranked:
                cells.append(cell(pool, o, col))
            else:  # null controls: show the raw value, no rank
                v = o[col]
                cells.append("—" if pd.isna(v) else fmt(o, col, v))
        lines.append(f"| {nm} | {KIND_SHORT.get(o.kind, o.kind)} | {n} | " + " | ".join(cells) + " |")

md = "\n".join(lines)
open(f"{OUTDIR}/per_cancer_full_tables.md", "w").write(md + "\n")
print(f"wrote {OUTDIR}/per_cancer_full_tables.md  ({T.arm.nunique()} cancers, {len(T)} panels)")
