"""STEP 10 -- score every panel a SECOND time under meanZ+rank, the capacity-controlled scorer.

    python scripts/10_score_meanzrank.py [ARM ...]        default: every arm in inputs/

WHY A SECOND SCORER.  Everything else in this package uses CGB-on-rank, the pre-specified
primary model.  CGB fits a boosted model per panel, so a 27-gene panel is handed more
effective capacity than a 2-gene one, and a reviewer will reasonably ask whether "our panel
beats the published ones" is really "our panel is bigger".  meanZ+rank is the control:

    within-cohort quantile rank  ->  standardise by the TCGA-TRAIN mean/sd
      ->  multiply by sign(univariate Cox coefficient, fitted on TRAIN)
      ->  unweighted mean across genes

One parameter per gene -- a sign -- and nothing fitted per panel, so capacity is fixed by
construction and cannot scale with panel size.  11_capacity_check.py regresses the two
against gene count; if a class gap survives under both, size is not what produced it.

IDENTICAL EVERYWHERE ELSE.  Same cohorts, same train fold, same rank encoding, same
missing-gene convention (absent gene -> rank 0.5), so the only difference from the CGB
tables is the scoring function.  The 36-month landmark is irrelevant here: only C-index is
computed, because C is the axis the capacity argument is about.

COVERAGE.  Scoring needs the actual gene list, which the frozen benchmark tables do not
carry.  Lists are read from each arm's *panels.json, final_panel.tsv and pathway4split panel
files; 253 of 261 panels resolve.  The eight that do not are reported per arm at the end and
are simply absent from the comparison rather than imputed.

Output: output/meanzrank_scored.tsv  (arm, panel, cohort, n_genes, C)
"""
import os, sys, json, glob, warnings
sys_path_added = True
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = f"{ROOT}/data"
norm = lambda x: str(x).lower().replace("-", "").replace("_", "")


from _arm_io import rank_vec, gene_col, panels_for, load_arm, EXCLUDE_ARMS, norm as _n
sys.path.insert(0, os.path.join(ROOT, "AgainstRandom", "code"))
from _cohort_loaders import is_internal  # noqa: E402

rows, gaps = [], {}
ARMS = sys.argv[1:] or sorted(os.path.basename(x) for x in glob.glob(f"{ROOT}/inputs/*")
                              if os.path.isdir(x) and os.path.basename(x) not in EXCLUDE_ARMS)
CROSS = pd.read_csv(f"{ROOT}/output/pathway4split_crossarm.tsv", sep="\t")
CROSS = CROSS[CROSS.kind != "null-control"]

for arm in ARMS:
    got = load_arm(arm)
    if not got:
        print(f"[skip] {arm}: no expression/clinical/split"); continue
    tx, TR, ttr, etr, COH = got
    # external cohorts only: the arm's own discovery cohort and held-out fold are training material
    # (the same shared rule as run_ours_benchmark.py; DLBC's cache holds GSE181063, LAML's TCGA-LAML)
    COH = [c for c in COH if not is_internal(c[0], arm)]
    if not COH:
        print(f"[skip] {arm}: no external cohort"); continue
    P = panels_for(arm)
    want = list(CROSS[CROSS.arm == arm].panel.astype(str))
    miss = [w for w in want if norm(w) not in P]
    if miss: gaps[arm] = miss
    n = 0
    for w in want:
        if norm(w) not in P: continue
        _, genes = P[norm(w)]
        use = [g for g in dict.fromkeys(genes) if g in tx.index and tx.loc[g, TR].nunique() > 1]
        if not use: continue
        # per-gene TRAIN reference: rank -> z on train -> sign of univariate Cox
        Rtr = np.column_stack([rank_vec(pd.to_numeric(tx.loc[g, TR], errors="coerce")
                                        .astype(float).values) for g in use])
        mu, sd = Rtr.mean(0), np.where(Rtr.std(0) == 0, 1.0, Rtr.std(0))
        sgn = []
        for j in range(len(use)):
            try:
                r = CoxPHFitter().fit(pd.DataFrame({"x": (Rtr[:, j] - mu[j]) / sd[j],
                                                    "time": np.clip(ttr, 1e-3, None),
                                                    "event": etr}), "time", "event").summary.loc["x"]
                sgn.append(1.0 if float(r["coef"]) >= 0 else -1.0)
            except Exception:
                sgn.append(1.0)
        sgn = np.array(sgn)
        for nm_c, E, ss, t, e in COH:
            F = np.column_stack([rank_vec(pd.to_numeric(E.loc[g, ss], errors="coerce")
                                          .astype(float).values) if g in E.index
                                 else np.full(len(ss), 0.5) for g in use])
            s = (((F - mu) / sd) * sgn).mean(axis=1)
            if np.std(s) == 0: continue
            rows.append(dict(arm=arm, panel=w, cohort=nm_c, n_genes=len(use),
                             C=round(concordance_index(t, -s, e), 4)))
            n += 1
    print(f"{arm:<11} {len(COH)} cohorts, {n} panel x cohort rows", flush=True)

R = pd.DataFrame(rows)
R.to_csv(f"{ROOT}/output/meanzrank_scored.tsv", sep="\t", index=False)
print(f"\n{R.panel.nunique() if len(R) else 0} panels / {R.arm.nunique() if len(R) else 0} arms "
      f"-> output/meanzrank_scored.tsv")
if gaps:
    print("panels with no resolvable gene list (absent from the capacity check, not imputed):")
    for a, m in sorted(gaps.items()): print(f"  {a}: {', '.join(m)}")
