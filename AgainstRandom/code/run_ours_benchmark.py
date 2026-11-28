"""EXTERNAL C / AUC / HR / p for every panel in every arm -- the missing first step.

    python AgainstRandom/code/run_ours_benchmark.py [ARM ...]      default: every arm in inputs/

WHY THIS EXISTS.  `output/scored_all.tsv` is the input to the cohort-quality gate in
`run_random_control.py`, to `deployed_vs_each_selector.py`, and -- through it -- to the canonical
dissociation table. Four documents named this script as the step that writes it
(`RESULTS_SUMMARY.md`, `dissociation/README.md`, `canonical_dissociation.md` and the "reproducing
this table exactly" block inside `03_canonical_dissociation.py`), but the file was absent from the
package: `scored_all.tsv` shipped frozen with nothing able to rebuild it. Everything downstream of
it was therefore unreproducible from the expression matrices.

PROTOCOL, identical to `run_random_control.py` so the real panels and the random draws are
measured the same way:
    within-cohort quantile rank -> CGB (300 estimators, lr 0.1, seed 42) fitted on the TCGA train
    fold -> evaluated on each external cohort -> C, 36-month AUC, HR per SD, Cox p.
A panel gene absent from a cohort's matrix is imputed at rank 0.5, as everywhere else here.

NOT GATED.  The below-chance cohort gate is deliberately NOT applied. This table is what the gate
is computed FROM (`run_random_control.gated_cohorts()` takes the median C per cohort across the
whole panel field), so gating here would make the rule circular. KIRC/GSE29609 is present in this
output and removed downstream.

INTERNAL COHORTS ARE EXCLUDED.  An arm's own TCGA data is training material, not external
validation, whether it is labelled `TCGA-unseen`, `held-out`, or -- in MESO, DLBC and LAML --
`TCGA-<ARM>`. The last spelling was previously missed by every consumer of this table, so the
training cohort was being averaged into "mean external C".

Output: AgainstRandom/output/scored_all.tsv   (arm, panel, kind, cohort, n_genes, C, AUC, HR, p)
"""
import os, sys, glob, warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOTA = os.path.dirname(HERE)                     # AgainstRandom/
SRC = os.path.dirname(ROOTA)                      # package root, read-only
sys.path.insert(0, f"{SRC}/scripts"); sys.path.insert(0, HERE)
from _arm_io import panels_for, load_arm, EXCLUDE_ARMS
from _cohort_loaders import meso_cohorts, mp2prt_cohort, is_internal
from run_survmarker import feats, metrics         # metrics() -> (C, AUC@36, HR/SD, p)

from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB

SEED = 42
norm = lambda s: str(s).lower().replace("-", "").replace("_", "")



# PANEL CLASS LABELS. Preferred source is each arm's own frozen benchmark table, which carries the
# label the arm's discovery code wrote (`focus` for MESO's own BIRC5+CEP55 panels, `pathway4split`,
# `FS-method`, `published`). The cross-arm table is only a fallback, and is read if present.
#
# This must NOT hard-depend on the cross-arm table: 05_assemble_crossarm.py now reads MESO's core
# from THIS script's output, so requiring the cross-arm table here would make the two circular and
# break a fresh checkout, where neither exists yet.
KIND = {}
X = f"{SRC}/output/pathway4split_crossarm.tsv"
if os.path.exists(X):
    C0 = pd.read_csv(X, sep="\t")
    KIND = {(a, norm(p)): k for a, p, k in zip(C0.arm, C0.panel, C0.kind)}
KMAP = {"focus": "deployed", "pathway4split": "pathway-4split"}
for bf in sorted(glob.glob(f"{SRC}/inputs/*/*benchmark*.tsv")):
    arm0 = os.path.basename(os.path.dirname(bf))
    try:
        F0 = pd.read_csv(bf, sep="\t")
    except Exception:
        continue
    if "panel" not in F0.columns or "kind" not in F0.columns:
        continue
    for pn, kd in zip(F0.panel, F0.kind):
        if pd.notna(kd):
            KIND[(arm0, norm(pn))] = KMAP.get(str(kd).strip(), str(kd).strip())

rows, skipped = [], []
# 19 arms, not the 21 directories under inputs/ -- see _arm_io.EXCLUDE_ARMS.
ARMS = sys.argv[1:] or sorted(os.path.basename(x) for x in glob.glob(f"{SRC}/inputs/*")
                              if os.path.isdir(x) and os.path.basename(x) not in EXCLUDE_ARMS)
for arm in ARMS:
    got = load_arm(arm)
    if not got:
        skipped.append(f"{arm}: no expression/clinical/split"); continue
    tx, TR, ttr, etr, COH = got
    if arm == "MESO" and not COH:
        COH = meso_cohorts()
    if arm in ("ALL", "TARGET_ALL") and not COH:
        COH = mp2prt_cohort(arm)
    # INCLUDE_INTERNAL=1 keeps the arm's own TCGA folds (held-out / unseen / TCGA-<ARM>) in the
    # table, for the sensitivity view that asks what the numbers look like when internal folds are
    # counted. They are NOT external validation and the default excludes them; the flag writes to a
    # separate file so scored_all.tsv can never be overwritten with internal-inflated numbers.
    if os.environ.get("INCLUDE_INTERNAL", "0") != "1":
        COH = [c for c in COH if not is_internal(c[0], arm)]
    if not COH:
        skipped.append(f"{arm}: no external cohort"); continue

    ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
    P = panels_for(arm)
    n = 0
    for key, (name, genes) in sorted(P.items()):
        use = [g for g in dict.fromkeys(genes) if g in tx.index and tx.loc[g, TR].nunique() > 1]
        if not use:
            continue
        try:
            mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(
                feats(tx, TR, use), ytr)
        except Exception:
            continue
        for cn, E, ss, t, e in COH:
            m = metrics(mdl.predict(feats(E, ss, use)), t, e)
            if not m:
                continue
            C, A, HR, pv = m
            rows.append(dict(arm=arm, panel=name, kind=KIND.get((arm, norm(name))),
                             cohort=cn, n_genes=len(use), C=C, AUC=A, HR=HR, p=pv))
            n += 1
    print(f"{arm:<11} {len(COH)} external cohorts, {n} panel x cohort rows "
          f"({', '.join(c[0] for c in COH)})", flush=True)

R = pd.DataFrame(rows)
out = (f"{ROOTA}/output/scored_all_with_internal.tsv"
       if os.environ.get("INCLUDE_INTERNAL", "0") == "1" else f"{ROOTA}/output/scored_all.tsv")
R.to_csv(out, sep="\t", index=False)
print(f"\n{len(R)} rows / {R.panel.nunique()} panels / {R.arm.nunique()} arms -> {out}")
if skipped:
    print("skipped:")
    for s in skipped:
        print(f"  {s}")
