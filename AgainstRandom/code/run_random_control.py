"""RANDOM-PANEL CONTROL: does a blind pick also reach C ~ 0.6?

    python run_random_control.py

The control a reviewer should ask for and that this project had never run properly. Every panel
here -- ours, SurvMarker's, the six selectors, the published signatures -- lands somewhere near
C = 0.6 on external cohorts. That number only means something if a RANDOM gene set of the same
size, drawn from the same candidate pool and pushed through the same model, does not.

DESIGN, per cancer:
  * draw N_RAND random gene sets from the SAME top-1,000-by-training-variance pool every method
    selects from, each the same size as that arm's deployed panel
  * score each through the IDENTICAL protocol: CGB-on-rank, 300 estimators, lr 0.1, seed 42,
    fitted on the TCGA train fold, evaluated on the external cohorts, 36-month AUC landmark
  * report the random distribution and, for each real panel, the empirical p =
    fraction of random draws that match or beat it

WHY THE POOL MATTERS.  Drawing from all ~20,000 genes would be a weaker, flattering control:
the top-1,000-variance screen already enriches for genes that vary, and every method starts
there. Drawing from the same 1,000 asks the harder and more honest question -- once you are
inside the candidate pool, does the SELECTION step add anything, or would any 20 genes do?

A random panel is not expected to sit at C = 0.5. Correlated expression means a random set of
high-variance genes carries some prognostic signal in most tumours. The question is the GAP.

Read-only on GenomeMedicineRep. Outputs: random_control.tsv, RANDOM_CONTROL.md
"""
import os, sys, json, glob, warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOTA = os.path.dirname(HERE)                     # AgainstRandom/
SRC = os.path.dirname(ROOTA)                      # package root, read-only
sys.path.insert(0, f"{SRC}/scripts"); sys.path.insert(0, HERE)
from _arm_io import rank_vec, panels_for, load_arm, EXCLUDE_ARMS
# Same internal-cohort rule as the panel benchmark. Without it this script scored the real panels
# AND the random draws on an arm's own TCGA cohort (TCGA-DLBC, TCGA-LAML), while
# run_ours_benchmark.py excluded it -- so scored_all.tsv and random_control.tsv disagreed about
# what "external" means for those two arms.
from _cohort_loaders import meso_cohorts, mp2prt_cohort, is_internal
from run_survmarker import survmarker, feats, metrics

from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB

SEED, N_RAND, POOL_N = 42, 50, 1000

# ---------------------------------------------------------------------------------------
# COHORT-QUALITY GATE, applied to every panel and every random draw alike.
# An external cohort is dropped when the MEDIAN C across all panels scored in it falls below
# 0.50 -- i.e. the whole field does worse than a coin flip there, which indicts the cohort
# rather than the panels. The gate is decided by the panel field (from scored_all.tsv) and then
# applied uniformly, so it cannot be tuned per method. KIRC/GSE29609 is the only cohort that
# fails: median C 0.374 across 18 panels. Leaving it in drags KIRC's deployed panel from 0.730
# to 0.598 and would equally depress the random draws, so excluding it for one and not the
# other would be the real error.
def gated_cohorts():
    f = f"{ROOTA}/output/scored_all.tsv"
    if not os.path.exists(f):
        return set()
    S = pd.read_csv(f, sep="\t")
    S = S[~S.cohort.astype(str).str.lower().str.contains("held-out|unseen")]
    g = S.groupby(["arm", "cohort"]).C.median()
    return {(a, c) for (a, c), v in g.items() if v < 0.50}


BAD = gated_cohorts()
print(f"cohort-quality gate excludes: {sorted(BAD) if BAD else 'nothing'}")

rows = []
# THE ANALYSIS SET IS 19 CANCERS, not the 21 arm directories under inputs/. The same
# redundant-disease rule the dissociation script applies is applied here, so every table in the
# package reports the same denominator: TARGET_ALL duplicates ALL exactly (same deployed panel,
# same MP2PRT cohort, identical C -- one measurement counted twice) and GBM duplicates LGG as
# glioma with a fifth of the external evidence. This script previously looped over all 21, which
# is how "11 of 21" reached RESULTS_SUMMARY.md while deployed_canonical.tsv carried 19 rows.
# Each arm's null is independent -- it is drawn from that arm's own candidate pool and scored on
# that arm's own cohorts -- so excluding two arms changes no remaining arm's numbers.
ARMS = sorted(os.path.basename(x) for x in glob.glob(f"{SRC}/inputs/*") if os.path.isdir(x))
ARMS = [a for a in ARMS if a not in EXCLUDE_ARMS]
print(f"analysis set: {len(ARMS)} cancers (excluded: {', '.join(sorted(EXCLUDE_ARMS))})")
for arm in ARMS:
    got = load_arm(arm)
    if not got:
        continue
    tx, TR, ttr, etr, COH = got
    if arm == "MESO" and not COH:
        COH = meso_cohorts()
    if arm in ("ALL", "TARGET_ALL") and not COH:
        COH = mp2prt_cohort(arm)
    COH = [c for c in COH if not is_internal(c[0], arm)]
    if not COH:
        print(f"[skip] {arm}", flush=True); continue

    var = tx[TR].var(axis=1).sort_values(ascending=False)
    pool = [g for g in var.head(POOL_N).index if tx.loc[g, TR].nunique() > 1]
    ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))

    P = {nm: g for _, (nm, g) in panels_for(arm).items()}
    # SIZE-MATCH THE NULL TO THE CANONICAL DEPLOYED PANEL. The README's design says each random
    # draw is "the size of that arm's deployed panel", and the canonical panel is the one named in
    # deployed_canonical.tsv -- which is not always the first `ours*` key panels_for() happens to
    # return, and need not be an `ours*` name at all (MESO ships BIRC5+CEP55). Guessing from
    # panels_for silently drew the wrong size whenever those disagreed.
    K = None
    dcf = f"{ROOTA}/output/deployed_canonical.tsv"
    if os.path.exists(dcf):
        DC = pd.read_csv(dcf, sep="\t")
        row = DC[DC.arm == arm]
        if len(row) and pd.notna(row.iloc[0].n_genes):
            K = max(2, int(row.iloc[0].n_genes))
    if K is None:
        dep = next((g for nm, g in P.items() if str(nm).startswith("ours")), [])
        K = max(5, len(dep)) if dep else 15

    # the method panels we want a p-value for
    named = {}
    for nm, g in P.items():
        named[nm] = g
    sp = f"{ROOTA}/output/survmarker_panels.json"
    if os.path.exists(sp):
        smp = json.load(open(sp)).get(arm, {}).get("panel")
        if smp:
            named[f"SurvMarker-{len(smp)}"] = smp

    def score(genes):
        use = [g for g in dict.fromkeys(genes) if g in tx.index and tx.loc[g, TR].nunique() > 1]
        if not use:
            return None
        try:
            mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(
                feats(tx, TR, use), ytr)
        except Exception:
            return None
        cs = []
        for cn, E, ss, t, e in COH:
            if (arm, cn) in BAD:
                continue
            m = metrics(mdl.predict(feats(E, ss, use)), t, e)
            if m:
                cs.append(m[0])
        return float(np.mean(cs)) if cs else None

    rng = np.random.default_rng(SEED)
    rand_c = []
    for _ in range(N_RAND):
        c = score(list(rng.choice(pool, size=min(K, len(pool)), replace=False)))
        if c is not None:
            rand_c.append(c)
    if not rand_c:
        continue
    rc = np.array(rand_c)
    print(f"{arm:<11} K={K:2d}  random C: mean={rc.mean():.3f} "
          f"p50={np.percentile(rc,50):.3f} p95={np.percentile(rc,95):.3f} max={rc.max():.3f} "
          f"| frac>=0.60: {(rc>=0.60).mean():.2f}", flush=True)
    rows.append(dict(arm=arm, panel="RANDOM (distribution)", K=K, n_draws=len(rc),
                     C=round(rc.mean(), 4), C_p50=round(float(np.percentile(rc, 50)), 4),
                     C_p95=round(float(np.percentile(rc, 95)), 4), C_max=round(rc.max(), 4),
                     frac_ge_060=round(float((rc >= 0.60).mean()), 3), p_vs_random=np.nan))

    for nm, g in named.items():
        c = score(g)
        if c is None:
            continue
        rows.append(dict(arm=arm, panel=nm, K=len(g), n_draws=len(rc), C=round(c, 4),
                         C_p50=np.nan, C_p95=np.nan, C_max=np.nan, frac_ge_060=np.nan,
                         p_vs_random=round(float((rc >= c).mean()), 4)))

D = pd.DataFrame(rows)
D.to_csv(f"{ROOTA}/output/random_control.tsv", sep="\t", index=False)
print(f"\n[written] {ROOTA}/output/random_control.tsv")
