"""STEP 01 -- per-patient risk scores for every panel on every external cohort.

    python 01_score_patients.py [ARM ...]          default: the 19-arm analysis set

Every confidence interval for external discrimination in the package treats CANCERS as the
sampling unit: the per-arm C values are fixed and the 19 arms are resampled. That captures how
much the result varies across tumour types but not how precisely each C is measured -- an external
cohort of 39 patients and one of 3,409 are treated as equally exact. A patient-level interval
needs the per-patient risk scores, which no step in the package keeps (each scorer reduces a cohort
to one C before writing). This step regenerates them.

PROTOCOL -- identical to AgainstRandom/code/run_ours_benchmark.py and run_random_control.py, by
importing their pieces rather than copying them: panels from _arm_io.panels_for(); cohorts from
_arm_io.load_arm() plus the MESO and MP2PRT loaders; the arm's own TCGA cohorts excluded with
_cohort_loaders.is_internal(); features = within-cohort quantile rank; model = CGB (300 estimators,
lr 0.1, seed 42) fitted on the TCGA train fold; panel genes that are absent from a cohort are
imputed at rank 0.5.

THE RANDOM NULL is regenerated draw for draw: same top-1,000-variance pool, same size K (the
canonical deployed panel's n_genes), same generator (default_rng(42)) consumed in the same order,
50 draws. Its per-patient scores let the null be carried into the patient-level bootstrap.

VALIDATION.  Each (arm, panel, cohort) C recomputed here is compared with scored_all.tsv, and each
arm's random-draw mean with random_control.tsv; both are written to output/score_validation.tsv.
A patient-level interval is only meaningful if its point estimate is the package's point estimate.

Outputs: output/patient_scores/<ARM>.pkl, output/score_validation.tsv
"""
import os
import sys
import glob
import pickle
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "output")
PKG = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, f"{PKG}/scripts")
sys.path.insert(0, f"{PKG}/AgainstRandom/code")
from _arm_io import panels_for, load_arm, EXCLUDE_ARMS                      # noqa: E402
from _cohort_loaders import meso_cohorts, mp2prt_cohort, is_internal        # noqa: E402
from run_survmarker import feats                                            # noqa: E402
from lifelines.utils import concordance_index                               # noqa: E402
from sksurv.util import Surv                                                # noqa: E402
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB  # noqa: E402

SEED, N_RAND, POOL_N = 42, 50, 1000


def arm_inputs(arm):
    got = load_arm(arm)
    if not got:
        return None
    tx, TR, ttr, etr, COH = got
    if arm == "MESO" and not COH:
        COH = meso_cohorts()
    if arm in ("ALL", "TARGET_ALL") and not COH:
        COH = mp2prt_cohort(arm)
    COH = [c for c in COH if not is_internal(c[0], arm)]
    return tx, TR, ttr, etr, COH


def fit_predict(tx, TR, ytr, genes, COH):
    """CGB-on-rank exactly as the package scores a panel; returns (genes used, {cohort: risk})."""
    use = [g for g in dict.fromkeys(genes) if g in tx.index and tx.loc[g, TR].nunique() > 1]
    if not use:
        return None
    try:
        mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, use), ytr)
    except Exception:
        return None
    return use, {cn: np.asarray(mdl.predict(feats(E, ss, use)), float) for cn, E, ss, t, e in COH}


def score_arm(arm, extra_panels=None, with_random=True):
    """Per-patient scores for every panel of `arm` (plus optional extra {name: genes})."""
    got = arm_inputs(arm)
    if not got or not got[4]:
        return None
    tx, TR, ttr, etr, COH = got
    ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
    cohorts = {cn: dict(samples=list(ss), time=np.asarray(t, float), event=np.asarray(e, int))
               for cn, E, ss, t, e in COH}
    panels = {}
    todo = [(name, genes, "panel") for _, (name, genes) in sorted(panels_for(arm).items())]
    todo += [(name, genes, "extra") for name, genes in (extra_panels or {}).items()]
    for name, genes, src in todo:
        r = fit_predict(tx, TR, ytr, genes, COH)
        if r is None:
            continue
        use, risk = r
        panels[name] = dict(source=src, genes=use, n_genes=len(use), risk=risk)

    random = []
    if with_random:
        var = tx[TR].var(axis=1).sort_values(ascending=False)
        pool = [g for g in var.head(POOL_N).index if tx.loc[g, TR].nunique() > 1]
        DC = pd.read_csv(f"{PKG}/AgainstRandom/output/deployed_canonical.tsv", sep="\t")
        row = DC[DC.arm == arm]
        K = max(2, int(row.iloc[0].n_genes))
        rng = np.random.default_rng(SEED)
        for i in range(N_RAND):
            draw = list(rng.choice(pool, size=min(K, len(pool)), replace=False))
            r = fit_predict(tx, TR, ytr, draw, COH)
            if r is None:
                continue
            random.append(dict(draw=i, genes=r[0], risk=r[1]))
    return dict(arm=arm, cohorts=cohorts, panels=panels, random=random,
                n_train=len(TR), events_train=int(etr.sum()))


def _job(arm):
    res = score_arm(arm)
    if res is None:
        return arm, None
    os.makedirs(f"{OUT}/patient_scores", exist_ok=True)
    with open(f"{OUT}/patient_scores/{arm}.pkl", "wb") as fh:
        pickle.dump(res, fh)
    return arm, (len(res["panels"]), len(res["random"]), len(res["cohorts"]))


def validate(arms):
    S = pd.read_csv(f"{PKG}/AgainstRandom/output/scored_all.tsv", sep="\t")
    RC = pd.read_csv(f"{PKG}/AgainstRandom/output/random_control.tsv", sep="\t")
    rows = []
    for arm in arms:
        f = f"{OUT}/patient_scores/{arm}.pkl"
        if not os.path.exists(f):
            continue
        res = pickle.load(open(f, "rb"))
        C = {}
        for name, p in res["panels"].items():
            for cn, risk in p["risk"].items():
                co = res["cohorts"][cn]
                if np.std(risk) == 0:
                    continue
                C[(name, cn)] = concordance_index(co["time"], -risk, co["event"])
                ref = S[(S.arm == arm) & (S.panel.astype(str) == name) & (S.cohort.astype(str) == cn)]
                rows.append(dict(arm=arm, item=name, cohort=cn, C_here=C[(name, cn)],
                                 C_package=float(ref.C.iloc[0]) if len(ref) else np.nan))
        # gate as the package derives it: median C across the arm's panels, per cohort
        med = pd.Series(C).groupby(level=1).median()
        bad = {c for c, v in med.items() if v < 0.50}
        rc = []
        for d in res["random"]:
            cs = [concordance_index(res["cohorts"][cn]["time"], -r, res["cohorts"][cn]["event"])
                  for cn, r in d["risk"].items() if cn not in bad and np.std(r) > 0]
            if cs:
                rc.append(np.mean(cs))
        ref = RC[(RC.arm == arm) & (RC.panel == "RANDOM (distribution)")]
        rows.append(dict(arm=arm, item="RANDOM mean of 50 draws", cohort="gated",
                         C_here=float(np.mean(rc)) if rc else np.nan,
                         C_package=float(ref.C.iloc[0]) if len(ref) else np.nan))
    V = pd.DataFrame(rows)
    V["abs_diff"] = (V.C_here - V.C_package).abs()
    V.to_csv(f"{OUT}/score_validation.tsv", sep="\t", index=False)
    real = V[V.item != "RANDOM mean of 50 draws"]
    print(f"\nvalidation: {len(real)} panel x cohort C values; "
          f"{int((real.abs_diff < 1e-4).sum())} match scored_all.tsv to 1e-4, "
          f"{int(real.C_package.isna().sum())} absent from scored_all.tsv, "
          f"max |diff| = {real.abs_diff.max():.2e}")
    rv = V[V.item == "RANDOM mean of 50 draws"]
    print(f"random null: {len(rv)} arms; max |diff| vs random_control.tsv = {rv.abs_diff.max():.2e} "
          "(random_control.tsv rounds to 4 dp)")
    return V


if __name__ == "__main__":
    arms = sys.argv[1:] or sorted(os.path.basename(x) for x in glob.glob(f"{PKG}/inputs/*")
                                  if os.path.isdir(x) and os.path.basename(x) not in EXCLUDE_ARMS)
    with ProcessPoolExecutor(max_workers=int(os.environ.get("NPROC", 8))) as ex:
        for arm, info in ex.map(_job, arms):
            print(f"{arm:<10} " + ("no external cohorts" if info is None else
                                   f"{info[0]} panels, {info[1]} random draws, {info[2]} cohorts"),
                  flush=True)
    validate(arms)
