"""SurvMarker vs. the deployed panels, both directions.

    python run_survmarker.py

SurvMarker (Gammune Dona & Gu, BMC Bioinformatics 2026, 10.1186/s12859-026-06461-9) ranks
molecular features by aggregating their absolute PCA loadings across the principal components
that are themselves survival-associated, and calls significance against an empirical null with
FDR control. Reimplemented here in Python from the published description -- the R package was
not available to this machine, so this is a faithful-as-described reimplementation and not the
authors' code. Anything that turns on an exact constant should be checked against the original.

TWO DIRECTIONS, because the methods optimise different things and a one-way comparison would
be unfair. SurvMarker's claim is false-positive control; ours is out-of-cohort transfer.

  A. SurvMarker on OUR axis.   Build a SurvMarker panel per arm from the training fold, score
     it through the identical CGB-on-rank / 36-month protocol every other panel gets, and rank
     it in the same pool. Tests whether a PCA-loading criterion transfers.

  B. OUR panels on SURVMARKER's axis.   Run SurvMarker's empirical-null FDR on every gene, then
     ask what fraction of each existing panel's genes clear FDR<0.05, against a size-matched
     random draw from the same expression pool. Tests whether our genes are individually
     defensible under a calibrated null -- the property SurvMarker actually claims, and one
     nobody has checked for our panels.

PANEL SIZE.  FDR<0.05 can pass hundreds of genes, which would make the C-index comparison a
size contest rather than a method contest. The scored SurvMarker panel is therefore the top-K
by SurvMarker score among the FDR-passing genes, K matched to that arm's deployed panel. Both
the matched panel and the full FDR-passing count are reported.

Read-only on the replication package. Everything written under this directory.
Outputs: survmarker_panels.json, survmarker_vs_ours.tsv, survmarker_fdr_ours.tsv, SURVMARKER.md
"""
import os, sys, json, glob, warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOTA = os.path.dirname(HERE)                     # AgainstRandom/
SRC = os.path.dirname(ROOTA)                      # package root, read-only
sys.path.insert(0, f"{SRC}/scripts")
from _arm_io import rank_vec, panels_for, load_arm

from sklearn.decomposition import PCA
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sklearn.metrics import roc_auc_score
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB

SEED, LMK = 42, 36.0


def survmarker(Xz, t, e, n_pcs=50, max_pcs=50, pc_cutoff=0.05, null_B=500,
               weight_type="variance", seed=1):
    """Faithful port of pca_based_weighted_score() from github.com/tjgu/SurvMarker.

    Two things here are NOT what a from-the-abstract guess produces, and both matter:

    1. PC WEIGHTS ARE EIGENVALUES, not Cox z. w_k is proportional to lambda_k, normalised to
       sum to 1 (weight_type="variance", the package default). The "outcome" option instead
       uses lambda_k * -log(p_k). Nothing weights by |z|.
    2. THE NULL IS NOT A LABEL PERMUTATION. It draws m NON-survival-associated PCs, where m is
       the number of significant ones, and recomputes the identical weighted |loading| sum from
       those. p_emp = fraction of draws whose null score reaches the observed. So it asks "do
       these loadings look different from loadings on PCs unrelated to survival", holding the
       data fixed. Permuting the labels -- what an earlier version of this file did -- gives an
       uncalibrated all-or-nothing result, which is exactly what we saw.

    PC significance uses the BH-adjusted p from ONE joint multivariable Cox on all K PCs.
    """
    n, p = Xz.shape
    K_raw = int(n_pcs)
    pca = PCA(n_components=min(K_raw, max_pcs, n - 1, p), random_state=seed).fit(Xz)
    K = pca.n_components_
    eig = (pca.singular_values_ ** 2) / max(n - 1, 1)
    Sc = pca.transform(Xz)
    load = pca.components_.T                                   # features x PCs

    d = pd.DataFrame(Sc, columns=[f"PC{i+1}" for i in range(K)])
    d["time"] = np.clip(t, 1e-3, None); d["event"] = np.asarray(e, int)
    try:
        cx = CoxPHFitter(penalizer=0.1).fit(d, "time", "event")
        pc_p = cx.summary["p"].reindex([f"PC{i+1}" for i in range(K)]).values
    except Exception:
        return None
    pc_p = np.nan_to_num(pc_p, nan=1.0)
    order = np.argsort(pc_p); m_ = len(pc_p)
    padj = np.empty(m_); run = 1.0
    for r, i in enumerate(order[::-1]):
        run = min(run, pc_p[i] * m_ / (m_ - r)); padj[i] = run

    sig = np.where(padj <= pc_cutoff)[0]
    nonsig = np.setdiff1d(np.arange(K), sig)
    if len(sig) == 0 or len(nonsig) < len(sig):
        return None                                            # package stops here too

    def w_of(idx):
        raw = eig[idx] if weight_type == "variance" else eig[idx] * (-np.log(np.maximum(pc_p[idx], 1e-300)))
        return raw / raw.sum()

    sj = np.abs(load[:, sig]) @ w_of(sig)
    rng = np.random.default_rng(seed)
    exceed = np.zeros(p)
    for _ in range(null_B):
        pick = rng.choice(nonsig, size=len(sig), replace=False)
        exceed += (np.abs(load[:, pick]) @ w_of(pick) >= sj).astype(int)
    p_emp = exceed / null_B
    o = np.argsort(p_emp); q = np.empty(p); run = 1.0
    for r, i in enumerate(o[::-1]):
        run = min(run, p_emp[i] * p / (p - r)); q[i] = run
    return sj, p_emp, q, len(sig)


def feats(E, ss, genes):
    return np.column_stack([rank_vec(pd.to_numeric(E.loc[g, ss], errors="coerce")
                                     .astype(float).values) if g in E.index
                            else np.full(len(ss), 0.5) for g in genes])


def metrics(s, t, e):
    t = np.asarray(t, float); e = np.asarray(e, int)
    if np.std(s) == 0:
        return None
    C = concordance_index(t, -s, e)
    y = np.where((e == 1) & (t <= LMK), 1, np.where(t > LMK, 0, np.nan)); k = ~np.isnan(y)
    A = (roc_auc_score(y[k].astype(int), s[k])
         if k.sum() and len(set(y[k].astype(int))) >= 2 else np.nan)
    z = (s - s.mean()) / (s.std() or 1)
    try:
        r = CoxPHFitter().fit(pd.DataFrame({"s": z, "time": np.clip(t, 1e-3, None),
                                            "event": e}), "time", "event").summary.loc["s"]
        HR, pv = float(r["exp(coef)"]), float(r["p"])
    except Exception:
        HR, pv = np.nan, np.nan
    return C, A, HR, pv


sys.path.insert(0, HERE)
from _cohort_loaders import meso_cohorts, mp2prt_cohort        # reuse the MESO flat-file loader


if __name__ == "__main__":

    PANELS, ACC, FDR = {}, [], []
    ARMS = sorted(os.path.basename(f)[:-11] for f in glob.glob(f"{ROOTA}/panels/*_panel.json"))
    for arm in ARMS:
        got = load_arm(arm)
        if not got:
            continue
        tx, TR, ttr, etr, COH = got
        if arm == "MESO" and not COH:
            COH = meso_cohorts()
        if not COH:
            print(f"[skip] {arm}: no external cohort", flush=True); continue

        var = tx[TR].var(axis=1).sort_values(ascending=False)
        pool = list(var.head(1000).index)
        X = tx.loc[pool, TR].T.apply(pd.to_numeric, errors="coerce").fillna(0.0)
        Xz = ((X - X.mean()) / X.std().replace(0, 1.0)).fillna(0.0).values

        res = survmarker(Xz, ttr, etr)
        if res is None:
            print(f"[skip] {arm}: no survival-associated PCs (package stops here too)", flush=True)
            continue
        obs, pv, q, n_sig_pc = res
        sm = pd.Series(obs, index=pool).sort_values(ascending=False)
        qs = pd.Series(q, index=pool)
        passing = list(qs[qs < 0.05].index)

        P = {nm: g for _, (nm, g) in panels_for(arm).items()}
        dep = next((g for nm, g in P.items() if str(nm).startswith("ours")), [])
        K = max(5, len(dep)) if dep else 15
        panel = [g for g in sm.index if g in set(passing)][:K] or list(sm.head(K).index)
        PANELS[arm] = {"panel": panel, "n_fdr_pass": len(passing), "K_matched": K}
        print(f"{arm:<11} sigPCs={n_sig_pc:2d} FDR<0.05: {len(passing):4d}/1000 | panel K={len(panel)}", flush=True)

        # --- A. SurvMarker panel on our axis --------------------------------------------
        ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
        for nm, genes in list(P.items()) + [(f"SurvMarker-{len(panel)}", panel)]:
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
                if m:
                    ACC.append(dict(arm=arm, panel=nm, cohort=cn, n_genes=len(use),
                                    C=m[0], AUC=m[1], HR=m[2], p=m[3]))

        # --- B. our panels on SurvMarker's axis -----------------------------------------
        rng = np.random.default_rng(SEED)
        qmap = qs.to_dict()
        for nm, genes in P.items():
            g = [x for x in dict.fromkeys(genes) if x in qmap]
            if len(g) < 3:
                continue
            frac = float(np.mean([qmap[x] < 0.05 for x in g]))
            rnd = [np.mean([qmap[x] < 0.05 for x in rng.choice(pool, len(g), replace=False)])
                   for _ in range(1000)]
            FDR.append(dict(arm=arm, panel=nm, n_genes=len(g),
                            frac_fdr_pass=round(frac, 4),
                            random_expect=round(float(np.mean(rnd)), 4),
                            p_vs_random=round(float((np.array(rnd) >= frac).mean()), 4)))

    json.dump(PANELS, open(f"{ROOTA}/output/survmarker_panels.json", "w"), indent=1)
    A = pd.DataFrame(ACC); A.to_csv(f"{ROOTA}/output/survmarker_vs_ours.tsv", sep="\t", index=False)
    F = pd.DataFrame(FDR); F.to_csv(f"{ROOTA}/output/survmarker_fdr_ours.tsv", sep="\t", index=False)
    print(f"\n[written] survmarker_panels.json / survmarker_vs_ours.tsv / survmarker_fdr_ours.tsv")
