"""STEP 03 -- patient-level confidence intervals for the added value over stage and age.

    python 03_bootstrap_clinical.py            (B_CLIN=1000 by default; NPROC=50 workers)

WHAT THE PACKAGE REPORTS.  clinical/code/02-04 compute, per external cohort and panel,
dC = C(clinical + panel) - C(clinical) from Cox models fitted IN the cohort (ridge 0.1), with the
panel score frozen on the TCGA train fold. Class means and paired differences are then tested
across COHORTS (Wilcoxon), with an event-weighted bootstrap that again resamples cohorts. Neither
propagates the sampling error of dC within a cohort, which for a 51-event cohort is large.

WHAT THIS ADDS.  A stratified patient bootstrap of the same analysis. In each replicate, patients
are resampled with replacement within every cohort; the clinical model and every clinical+panel
model are REFITTED on the resample (the in-cohort fitting is part of the estimator, so it must be
inside the bootstrap), the panel score is re-standardised on the resample as step 02 does on the
full cohort, and dC is recomputed. Covariate imputation (median fill) is done once on the full
cohort, as in step 02, because it is a curation step rather than part of the model. All panels of a
cohort share each resample, so class comparisons stay paired.

Point estimates are recomputed first and checked against clinical/output/external_clinical.tsv
(output/clinical_point_check.tsv); the per-patient panel scores come from step 01, which is
CGB-on-rank exactly as step 02 of the clinical module fits it.

Outputs: output/clinical_ci.tsv, output/clinical_point_check.tsv, output/clinical_replicates.npz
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
from _arm_io import norm                                                    # noqa: E402
from lifelines import CoxPHFitter                                           # noqa: E402
from lifelines.utils import concordance_index                               # noqa: E402
from scipy.stats import wilcoxon                                            # noqa: E402

B = int(os.environ.get("B_CLIN", 1000))
CHUNK = int(os.environ.get("CHUNK", 50))
SEED = 20261002


def fit_c(X, t, e):
    """Ridge-0.1 Cox fitted on (X, t, e) -> apparent C of its linear predictor (step 02's fit())."""
    d = pd.DataFrame(X, columns=[f"x{i}" for i in range(X.shape[1])])
    d["time"] = np.clip(t, 1e-3, None); d["event"] = e
    m = CoxPHFitter(penalizer=0.1).fit(d, "time", "event")
    lp = m.predict_partial_hazard(d.drop(columns=["time", "event"])).values
    # Discrete covariates (stage, grade) give a linear predictor with a handful of distinct values,
    # and last-bit floating noise can split a tied group, turning a 0.5 pair into 0 or 1. Rounding
    # to 1e-9 treats numerically equal predictions as the ties they are; it reproduces the
    # package's C_clinical exactly where unrounded refits drift by up to 0.0007 (OV GSE17260,
    # HNSC GSE41613).
    return concordance_index(t, -np.round(lp, 9), e)


def delta_c(Xc, S, t, e):
    """dC for every panel score column of S over clinical design Xc. Returns (C_clin, [dC])."""
    try:
        c0 = fit_c(Xc, t, e)
    except Exception:
        return np.nan, np.full(S.shape[1], np.nan)
    out = np.full(S.shape[1], np.nan)
    for k in range(S.shape[1]):
        s = S[:, k]
        if np.std(s) == 0:
            continue
        z = (s - s.mean()) / (s.std() or 1)
        try:
            out[k] = fit_c(np.column_stack([Xc, z]), t, e) - c0
        except Exception:
            pass
    return c0, out


def cohort_inputs():
    """Rebuild step 02's per-cohort design: covariates, inclusion rules, panel scores."""
    CROSS = pd.read_csv(f"{PKG}/output/pathway4split_crossarm.tsv", sep="\t")
    CROSS = CROSS[CROSS.kind != "null-control"]
    items = []
    for f in sorted(glob.glob(f"{OUT}/patient_scores/*.pkl")):
        R = pickle.load(open(f, "rb")); arm = R["arm"]
        bynorm = {norm(p): p for p in R["panels"]}
        want = [(w, k) for w, k in zip(CROSS[CROSS.arm == arm].panel.astype(str),
                                        CROSS[CROSS.arm == arm].kind) if norm(w) in bynorm]
        for cn, co in R["cohorts"].items():
            cf = glob.glob(f"{PKG}/data/{arm}/external*/{cn}/covariates_ext.tsv")
            if not cf:
                continue
            C = pd.read_csv(cf[0], sep="\t", comment="#", index_col=0); C.index = C.index.astype(str)
            ss = co["samples"]
            keep = [s for s in ss if s in C.index]
            if len(keep) < 50:
                continue
            pos = {s: i for i, s in enumerate(ss)}; ix = np.array([pos[s] for s in keep])
            t, e = co["time"][ix], co["event"][ix]
            if e.sum() < 20:
                continue
            Cl = C.loc[keep]
            use = [c for c in ("age", "stage", "grade")
                   if c in Cl.columns and Cl[c].notna().mean() > 0.70 and Cl[c].nunique() > 1]
            if not use:
                continue
            Cl = Cl[use].apply(pd.to_numeric, errors="coerce").apply(lambda s: s.fillna(s.median()))
            names = [w for w, _ in want]
            S = np.column_stack([R["panels"][bynorm[norm(w)]]["risk"][cn][ix] for w in names])
            items.append(dict(arm=arm, cohort=cn, covariates="+".join(use), Xc=Cl.values.astype(float),
                              t=t, e=e, S=S, panels=names, kinds=[k for _, k in want],
                              n=len(keep), events=int(e.sum())))
    return items


def _point(it):
    c0, d = delta_c(it["Xc"], it["S"], it["t"], it["e"])
    return c0, d


def _boot(args):
    it, seed, nrep = args
    rng = np.random.default_rng(seed)
    n = len(it["t"]); out = np.full((it["S"].shape[1], nrep), np.nan)
    for r in range(nrep):
        ix = rng.integers(0, n, size=n)
        _, out[:, r] = delta_c(it["Xc"][ix], it["S"][ix], it["t"][ix], it["e"][ix])
    return out


def pct(x, q):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(np.percentile(x, q)) if len(x) else np.nan


def boot_p(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(min(1.0, max(2 * min((x <= 0).mean(), (x >= 0).mean()), 1 / len(x)))) if len(x) else np.nan


def add_basic(T):
    """Basic (reverse-percentile) patient-level interval, [2*est - hi, 2*est - lo].

    dC is an APPARENT statistic: both Cox models are fitted and evaluated on the same patients, so
    on a bootstrap resample (duplicated patients) adding a covariate gains a little more than on
    the original data. The percentile distribution of a single class's mean dC therefore sits above
    its point estimate (published: estimate 0.021, percentile interval 0.016-0.034). The basic
    interval reflects the percentile interval about the estimate and corrects that shift to first
    order. The PAIRED rows are differences of two such shifts and are less affected, but not
    unaffected (up to 0.003 here); both intervals are written so the reader can see how much the
    choice matters for each row."""
    T["patient_basic_lo"] = 2 * T.estimate - T.patient_hi
    T["patient_basic_hi"] = 2 * T.estimate - T.patient_lo
    return T


if __name__ == "__main__":
    items = cohort_inputs()
    print(f"{len(items)} cohorts with usable covariates, {sum(len(i['panels']) for i in items)} "
          f"panel x cohort rows, {sum(i['n'] for i in items)} patients, "
          f"{sum(i['events'] for i in items)} events", flush=True)
    nproc = int(os.environ.get("NPROC", 50))
    with ProcessPoolExecutor(max_workers=nproc) as ex:
        pts = list(ex.map(_point, items))

    # ---- point check against the package
    ref = pd.read_csv(f"{PKG}/clinical/output/external_clinical.tsv", sep="\t")
    chk = []
    for it, (c0, d) in zip(items, pts):
        for w, k, dc in zip(it["panels"], it["kinds"], d):
            r = ref[(ref.arm == it["arm"]) & (ref.cohort == it["cohort"]) & (ref.panel == w)]
            chk.append(dict(arm=it["arm"], cohort=it["cohort"], panel=w, kind=k,
                            C_clinical_here=c0, deltaC_here=dc,
                            C_clinical_pkg=float(r.C_clinical.iloc[0]) if len(r) else np.nan,
                            deltaC_pkg=float(r.deltaC.iloc[0]) if len(r) else np.nan))
    CK = pd.DataFrame(chk)
    CK["abs_diff"] = (CK.deltaC_here.round(4) - CK.deltaC_pkg).abs()
    CK.to_csv(f"{OUT}/clinical_point_check.tsv", sep="\t", index=False)
    print(f"point check: {CK.deltaC_pkg.notna().sum()} rows matched to external_clinical.tsv, "
          f"max |dC diff| = {CK.abs_diff.max():.4f} (package rounds to 4 dp)", flush=True)

    # ---- patient bootstrap, chunked over replicates so large cohorts parallelise
    ss = np.random.SeedSequence(SEED)
    jobs, owner = [], []
    for i, it in enumerate(items):
        for c, child in enumerate(ss.spawn(1)[0].spawn((B + CHUNK - 1) // CHUNK)):
            nrep = min(CHUNK, B - c * CHUNK)
            jobs.append((it, int(child.generate_state(1)[0]), nrep)); owner.append(i)
    # larger cohorts first, so the pool finishes evenly
    order = sorted(range(len(jobs)), key=lambda j: -jobs[j][0]["n"] * jobs[j][0]["S"].shape[1])
    res = [None] * len(jobs)
    with ProcessPoolExecutor(max_workers=nproc) as ex:
        for j, out in zip(order, ex.map(_boot, [jobs[j] for j in order], chunksize=1)):
            res[j] = out
    REPS = [np.concatenate([res[j] for j in range(len(jobs)) if owner[j] == i], 1)
            for i in range(len(items))]
    np.savez_compressed(f"{OUT}/clinical_replicates.npz",
                        **{f"{it['arm']}|{it['cohort']}": R for it, R in zip(items, REPS)})

    # ---- aggregation, mirroring clinical/code/03 and 04
    rng = np.random.default_rng(SEED + 7)
    rows = []
    for tag, sel in (("stage-adjusted", lambda it: "stage" in it["covariates"]),
                     ("all cohorts", lambda it: True)):
        idx = [i for i, it in enumerate(items) if sel(it)]
        # (a) class mean dC, panel-weighted over all rows of the class (as 04_incremental_value)
        for k in ("deployed", "published", "FS-method", "pathway-4split"):
            pt, bs = [], []
            for i in idx:
                m = [j for j, kk in enumerate(items[i]["kinds"]) if kk == k]
                pt += [pts[i][1][j] for j in m]; bs += [REPS[i][j] for j in m]
            if not pt:
                continue
            pt = np.array(pt); bs = np.vstack(bs)
            rows.append(dict(subset=tag, statistic=f"mean dC, {k}", n_rows=len(pt),
                             estimate=np.nanmean(pt), patient_lo=pct(np.nanmean(bs, 0), 2.5),
                             patient_hi=pct(np.nanmean(bs, 0), 97.5), patient_p=boot_p(np.nanmean(bs, 0))))
        # (b) paired within cohort: deployed minus the MEAN of a rival class (as 03/04)
        for rival in ("published", "FS-method", "pathway-4split"):
            d_pt, d_bs, ev = [], [], []
            for i in idx:
                kk = items[i]["kinds"]
                dj = [j for j, x in enumerate(kk) if x == "deployed"]
                rj = [j for j, x in enumerate(kk) if x == rival]
                if not dj or not rj:
                    continue
                a = np.nanmean([pts[i][1][j] for j in dj]) - np.nanmean([pts[i][1][j] for j in rj])
                if not np.isfinite(a):
                    continue
                d_pt.append(a)
                d_bs.append(np.nanmean(REPS[i][dj], 0) - np.nanmean(REPS[i][rj], 0))
                ev.append(items[i]["events"])
            if len(d_pt) < 4:
                continue
            d_pt = np.array(d_pt); d_bs = np.vstack(d_bs); ev = np.array(ev, float)
            pat = np.nanmean(d_bs, 0)
            patw = np.nansum(d_bs * ev[:, None], 0) / ev.sum()
            cb = rng.integers(0, len(d_pt), size=(d_bs.shape[1], len(d_pt)))
            both = np.nanmean(d_bs[cb, np.arange(d_bs.shape[1])[:, None]], 1)
            btw = d_pt[cb].mean(1)
            rows.append(dict(subset=tag, statistic=f"deployed - mean {rival} (paired, per cohort)",
                             n_rows=len(d_pt), estimate=d_pt.mean(),
                             ahead=f"{int((d_pt > 0).sum())}/{len(d_pt)}",
                             wilcoxon_p=wilcoxon(d_pt).pvalue,
                             between_lo=pct(btw, 2.5), between_hi=pct(btw, 97.5),
                             patient_lo=pct(pat, 2.5), patient_hi=pct(pat, 97.5), patient_p=boot_p(pat),
                             both_lo=pct(both, 2.5), both_hi=pct(both, 97.5), both_p=boot_p(both),
                             event_weighted=float((d_pt * ev).sum() / ev.sum()),
                             evw_patient_lo=pct(patw, 2.5), evw_patient_hi=pct(patw, 97.5)))
    T = pd.DataFrame(rows)
    T = add_basic(T)
    T.to_csv(f"{OUT}/clinical_ci.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(T.round(4).to_string(index=False))
    print(f"\n[written] {OUT}/clinical_ci.tsv  (B = {B})")
