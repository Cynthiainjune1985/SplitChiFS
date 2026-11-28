"""STEP 02 -- does the panel add anything over stage and age, OUT OF COHORT?

    python clinical/code/02_external_clinical.py [ARM ...]

The question a clinical reviewer asks first, asked in the hardest venue available: a cohort
that shares no patients, no platform, no country and no era with the training data.

DESIGN, per cohort, per panel:
  1. the panel score comes from CGB-on-rank (n_estimators=300, learning_rate=0.1, seed 42)
     FROZEN on that arm's TCGA 80% train fold -- the package's primary scorer, and nothing
     is refitted on the external cohort
  2. three Cox models are fitted IN the external cohort: clinical / panel / clinical+panel
  3. added value = likelihood-ratio test of clinical+panel vs clinical.  The score is a
     single pre-computed covariate, so this is a legitimate 1-df test
  4. delta-C = C(clinical+panel) - C(clinical), on the same samples

WHAT THE CLINICAL MODEL IS varies by cohort, because the annotation does.  `covariates`
records which of age/stage/grade actually entered.  03_paired_external.py splits on whether
stage is present, and that split is not cosmetic: delta-C over an age-only baseline is
systematically larger than delta-C over age+stage, so pooling the two lets the
weakly-annotated cohorts drive the result.

INCLUSION: >=50 samples with covariates, >=20 events, and at least one covariate that is
>70% complete with more than one distinct value.  Stated here rather than tuned later.

Outputs: output/external_clinical.tsv, output/external_clinical_summary.tsv
"""
import os, sys, glob, warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PIPE = os.path.dirname(ROOT)
sys.path.insert(0, f"{PIPE}/scripts")
from _arm_io import rank_vec, panels_for, load_arm, norm

from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
from scipy.stats import chi2 as chi2dist

SEED = 42
CROSS = pd.read_csv(f"{PIPE}/output/pathway4split_crossarm.tsv", sep="\t")
CROSS = CROSS[CROSS.kind != "null-control"]


def feats(E, ss, genes):
    return np.column_stack([rank_vec(pd.to_numeric(E.loc[g, ss], errors="coerce")
                                     .astype(float).values) if g in E.index
                            else np.full(len(ss), 0.5) for g in genes])


def fit(df, cols, t, e):
    d = pd.DataFrame({c: np.asarray(df[c], float) for c in cols})
    d["time"] = np.clip(t, 1e-3, None); d["event"] = e
    m = CoxPHFitter(penalizer=0.1).fit(d, "time", "event")
    # Discrete covariates (stage, grade) give a risk score with a handful of distinct values, and
    # last-bit floating noise can split a tied group, turning a 0.5 pair into 0 or 1 -- C then moves
    # by up to 0.0007 between runs (OV GSE17260, HNSC GSE41613). Rounding to 1e-9 treats numerically
    # equal predictions as the ties they are; reviewerpush/03 03_bootstrap_clinical.py does the same.
    return float(m.log_likelihood_), np.round(m.predict_partial_hazard(d[cols]).values, 9)


ARMS = sys.argv[1:] or sorted(os.path.basename(x) for x in glob.glob(f"{PIPE}/inputs/*")
                              if os.path.isdir(x))
rows = []
for arm in ARMS:
    got = load_arm(arm)
    if not got:
        continue
    tx, TR, ttr, etr, COH = got
    # keep only cohorts that ship curated covariates
    COH = [c for c in COH if os.path.exists(
        next(iter(glob.glob(f"{PIPE}/data/{arm}/external*/{c[0]}/covariates_ext.tsv")), ""))]
    if not COH:
        continue
    ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
    P = panels_for(arm)
    want = list(CROSS[CROSS.arm == arm].panel.astype(str))
    kind = dict(zip(CROSS[CROSS.arm == arm].panel.astype(str), CROSS[CROSS.arm == arm].kind))
    models = {}
    for w in want:
        if norm(w) not in P:
            continue
        genes = [g for g in dict.fromkeys(P[norm(w)][1])
                 if g in tx.index and tx.loc[g, TR].nunique() > 1]
        if not genes:
            continue
        try:
            models[w] = (CGB(n_estimators=300, learning_rate=0.1, random_state=SEED)
                         .fit(feats(tx, TR, genes), ytr), genes)
        except Exception:
            continue
    if not models:
        continue

    for nm, E, ss, t, e in COH:
        cf = glob.glob(f"{PIPE}/data/{arm}/external*/{nm}/covariates_ext.tsv")[0]
        C = pd.read_csv(cf, sep="\t", comment="#", index_col=0)
        C.index = C.index.astype(str)
        keep = [s for s in ss if s in C.index]
        if len(keep) < 50:
            print(f"  {arm}/{nm}: {len(keep)} samples with covariates -> skipped"); continue
        pos = {s: i for i, s in enumerate(ss)}
        ix = np.array([pos[s] for s in keep])
        tt, ee = np.asarray(t)[ix], np.asarray(e)[ix]
        if ee.sum() < 20:
            print(f"  {arm}/{nm}: {int(ee.sum())} events -> skipped"); continue
        Cl = C.loc[keep]
        use = [c for c in ("age", "stage", "grade")
               if c in Cl.columns and Cl[c].notna().mean() > 0.70 and Cl[c].nunique() > 1]
        if not use:
            print(f"  {arm}/{nm}: no usable covariate -> skipped"); continue
        Cl = Cl[use].apply(pd.to_numeric, errors="coerce")
        Cl = Cl.apply(lambda s: s.fillna(s.median()))
        ll0, lp0 = fit(Cl, use, tt, ee)
        c_clin = concordance_index(tt, -lp0, ee)
        for w, (mdl, genes) in models.items():
            s = mdl.predict(feats(E, ss, genes))[ix]
            if np.std(s) == 0:
                continue
            D = Cl.copy(); D["panel"] = (s - s.mean()) / (s.std() or 1)
            try:
                ll1, lp1 = fit(D, use + ["panel"], tt, ee)
                _, lpP = fit(D, ["panel"], tt, ee)
            except Exception:
                continue
            lr = 2 * (ll1 - ll0)
            cb = concordance_index(tt, -lp1, ee)
            rows.append(dict(arm=arm, cohort=nm, panel=w, kind=kind.get(w, "other"),
                             n=len(keep), events=int(ee.sum()), covariates="+".join(use),
                             C_clinical=round(c_clin, 4),
                             C_panel=round(concordance_index(tt, -lpP, ee), 4),
                             C_both=round(cb, 4), deltaC=round(cb - c_clin, 4),
                             LR_chi2=round(float(lr), 2),
                             LR_p=float(f"{chi2dist.sf(max(lr, 0), 1):.3g}")))
        print(f"  {arm}/{nm}: n={len(keep)} events={int(ee.sum())} cov={use} "
              f"C_clin={c_clin:.3f}", flush=True)

R = pd.DataFrame(rows)
R.to_csv(f"{ROOT}/output/external_clinical.tsv", sep="\t", index=False)
if len(R):
    S = (R.groupby("kind").agg(rows=("panel", "size"), cohorts=("cohort", "nunique"),
                               arms=("arm", "nunique"), C_clinical=("C_clinical", "mean"),
                               C_panel=("C_panel", "mean"), C_both=("C_both", "mean"),
                               deltaC=("deltaC", "mean"),
                               pct_sig=("LR_p", lambda s: round((s < 0.05).mean() * 100, 1)))
         .round(4))
    S.to_csv(f"{ROOT}/output/external_clinical_summary.tsv", sep="\t")
    k = R.groupby(["arm", "cohort"]).agg(n=("n", "first"), ev=("events", "first")).reset_index()
    pd.set_option("display.width", 200)
    print("\n" + "=" * 96)
    print(f"ADDED VALUE OVER CLINICAL, OUT OF COHORT -- {len(k)} cohorts, {k.arm.nunique()} arms, "
          f"{int(k.n.sum())} patients, {int(k.ev.sum())} events")
    print("=" * 96)
    print(S.to_string())
print(f"\n[written] {ROOT}/output/external_clinical.tsv")
