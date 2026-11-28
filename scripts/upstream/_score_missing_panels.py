"""Score the panels that were never benchmarked prognostically, arm by arm.

Several arms produced a pathway-4split panel (and in UVM's case, only a panel) but their
*_pathway4split_function.py emitted DepMap/KEGG tables ONLY -- no C-index, AUC, HR or p. Those rows
therefore showed biology but a dash under every prognostic column.

This scores every panel it can find for an arm through that arm's own pipeline -- CGB-on-rank
(n=300, lr=0.1, seed 42) trained on the arm's 80% train fold, scored on the held-out fold plus each
cohort under external_data/ -- and writes <ARM>/<arm>_scored_panels.tsv in the long format the
cross-arm assembler already understands.

Panels scored: every entry of the arm's *panels.json PLUS every *pathway4split*panel*.tsv.

LANDMARK: 36 months everywhere here (CESC/SKCM/UVM all use OS with 36-mo AUC in their own
scripts). AUC at other landmarks is not comparable across arms -- see PATHWAY4SPLIT_SUMMARY.md.

Usage: python _score_missing_panels.py [ARM ...]     (default: CESC SKCM UVM)
Env: python
"""
import os, sys, json, glob, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB

D = os.path.dirname(os.path.abspath(__file__)); SEED = 42; LMK = 36.0
np.random.seed(SEED)

def rank_vec(v):
    v = np.asarray(v, float); o = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1); return o
def feats(E, s, g):
    av = set(E.index)
    return np.column_stack([rank_vec(pd.to_numeric(E.loc[x, s], errors="coerce").astype(float).values)
                            if x in av else np.full(len(s), 0.5) for x in g])
def metrics(s, t, e):
    t = np.asarray(t, float); e = np.asarray(e, int)
    C = concordance_index(t, -s, e)
    y = np.where((e == 1) & (t <= LMK), 1, np.where(t > LMK, 0, np.nan)); k = ~np.isnan(y)
    A = roc_auc_score(y[k].astype(int), s[k]) if k.sum() and len(set(y[k])) >= 2 else np.nan
    if np.std(s) == 0: return round(C, 3), np.nan, np.nan, np.nan
    sz = (s - s.mean()) / (s.std() or 1)
    try:
        r = CoxPHFitter().fit(pd.DataFrame({"s": sz, "time": t, "event": e}), "time", "event").summary.loc["s"]
        HR, p = float(r["exp(coef)"]), float(r["p"])
    except Exception:
        HR, p = np.nan, np.nan
    return round(C, 3), (round(A, 3) if A == A else np.nan), (round(HR, 2) if HR == HR else np.nan), p

def load_arm(arm):
    p = f"{D}/{arm}"
    # several arms keep the training fold in a subfolder (KIRC/DLBC/LAML: discovery_ours/)
    roots = [p] + sorted(glob.glob(f"{p}/discovery_*"))
    exf = clf = spf = None
    for r in roots:
        e = next((f for f in [f"{r}/blca_log2tpm.tsv", *sorted(glob.glob(f"{r}/*log2tpm.tsv"))]
                  if os.path.exists(f)), None)
        c = next((f for f in [f"{r}/blca_clinical.tsv", *sorted(glob.glob(f"{r}/*clinical.tsv"))]
                  if os.path.exists(f)), None)
        sf = f"{r}/split_ids.tsv"
        if e and c and os.path.exists(sf): exf, clf, spf = e, c, sf; break
    if not (exf and clf and spf and os.path.exists(spf)):
        print(f"  [skip] {arm}: missing expression/clinical/split"); return None
    clin = pd.read_csv(clf, sep="\t", index_col=0)
    sp = pd.read_csv(spf, sep="\t")
    idc = "case_submitter_id" if "case_submitter_id" in sp.columns else sp.columns[0]
    TR = [s for s in sp[sp.split == "train"][idc] if s in clin.index]
    UN = [s for s in sp[sp.split == "unseen"][idc] if s in clin.index]
    tx = pd.read_csv(exf, sep="\t")
    gc = "gene_name" if "gene_name" in tx.columns else tx.columns[0]
    tx = tx[~tx[gc].duplicated(keep="first")].set_index(gc)
    tx = tx[[c for c in tx.columns if c in clin.index]]
    if not TR or not len(tx.columns):
        print(f"  [skip] {arm}: train/expression mismatch"); return None
    ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
    ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
    COH = [("held-out", tx, UN, clin.loc[UN, "time"].values, clin.loc[UN, "event"].astype(int).values)] if UN else []
    cand = []
    for d in sorted(glob.glob(f"{p}/external_data/*/")) + sorted(glob.glob(f"{p}/external_recovered/*/")):
        cand.append((os.path.basename(d.rstrip("/")), f"{d}/expr_symbol.tsv", f"{d}/clinical_os.tsv"))
    for ez in sorted(glob.glob(f"{p}/cache/*_expr.tsv.gz")):     # flat cache layout (DLBC, LAML)
        nm = os.path.basename(ez).replace("_expr.tsv.gz", "")
        cand.append((nm, ez, f"{p}/cache/{nm}_surv.tsv"))
    for nm, ef, cf in cand:
        if not (os.path.exists(ef) and os.path.exists(cf)): continue
        e = pd.read_csv(ef, sep="\t", index_col=0); e = e[~e.index.duplicated(keep="first")]
        cl = pd.read_csv(cf, sep="\t", index_col=0)
        if "time" not in cl.columns or "event" not in cl.columns: continue
        e.columns = e.columns.astype(str); cl.index = cl.index.astype(str)
        ss = [x for x in cl.index if x in e.columns]
        if len(ss) < 10: continue
        COH.append((nm, e, ss, cl.loc[ss, "time"].values.astype(float), cl.loc[ss, "event"].astype(int).values))
    if len(COH) < 2:
        print(f"  [skip] {arm}: <2 usable cohorts"); return None
    PAN = {}
    for f in sorted(glob.glob(f"{p}/*panels.json")):
        try:
            j = json.load(open(f))
            if isinstance(j, dict): PAN.update({k: v for k, v in j.items() if v}); break
        except Exception: pass
    # the deployed panel: several arms (CESC, SKCM) have final_panel.tsv but no panels.json,
    # so `ours` never got AUC/HR/sig
    for r in [p] + sorted(glob.glob(f"{p}/discovery_*")):
        fp = f"{r}/final_panel.tsv"
        if os.path.exists(fp):
            try: g = pd.read_csv(fp, sep="\t").iloc[:, 0].dropna().astype(str).tolist()
            except Exception: g = []
            if g and not any(k.startswith("ours") for k in PAN):
                PAN[f"ours-{len(g)}"] = list(dict.fromkeys(g))
            break
    for f in sorted(glob.glob(f"{p}/*pathway4split*panel*.tsv")):
        try: g = pd.read_csv(f).iloc[:, 0].dropna().astype(str).tolist()
        except Exception: continue
        if g:
            tag = "".join(c for c in os.path.basename(f).split("panel")[-1] if c.isdigit()) or "20"
            PAN[f"pathway-4split-{tag}"] = list(dict.fromkeys(g))
    if not PAN:
        print(f"  [skip] {arm}: no panels"); return None
    return tx, TR, ytr, COH, PAN

for arm in (sys.argv[1:] or ["CESC", "SKCM", "UVM"]):
    got = load_arm(arm)
    if not got: continue
    tx, TR, ytr, COH, PAN = got
    rows = []
    for name, panel in PAN.items():
        use = [g for g in panel if g in tx.index and tx.loc[g, TR].nunique() > 1]
        if not use: continue
        mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, use), ytr)
        for cn, ex, ss, t, e in COH:
            C, A, HR, p = metrics(mdl.predict(feats(ex, ss, use)), t, e)
            rows.append(dict(panel=name, cohort=cn, n=len(ss), events=int(np.sum(e)),
                             n_genes=len(use), C=C, AUC36=A, HR_perSD=HR, p=p))
    if not rows: continue
    L = pd.DataFrame(rows)
    L.to_csv(f"{D}/{arm}/{arm.lower()}_scored_panels.tsv", sep="\t", index=False)
    ext = L[L.cohort != "held-out"]
    su = (ext.groupby("panel").agg(n_genes=("n_genes", "first"), meanC=("C", "mean"),
          meanAUC=("AUC36", "mean"), meanHR=("HR_perSD", "mean"),
          nsig=("p", lambda s: int((s < 0.05).sum())), ncoh=("C", "size")).reset_index()
          .sort_values("meanC", ascending=False))
    for c in ("meanC", "meanAUC", "meanHR"): su[c] = su[c].round(3)
    print(f"\n=== {arm}: {len(PAN)} panels x {len(COH)} cohorts ({', '.join(c[0] for c in COH)}) ===")
    print(su.to_string(index=False))
    print(f"saved -> {arm}/{arm.lower()}_scored_panels.tsv")
