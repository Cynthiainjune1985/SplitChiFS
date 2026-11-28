"""STEP 6 -- External validation of the TCGA-SKCM CGB on 3 independent melanoma cohorts.

Each cohort is stored as symbol-indexed expr_symbol.tsv (genes x samples) +
clinical_os.tsv (sample, time[months], event[, dss]).  The frozen TCGA-SKCM model
(model.pkl) is applied unchanged: features = within-cohort quantile rank [0,1] of
the panel genes (platform-invariant), computed INSIDE each cohort.  Genes absent
from a cohort -> neutral 0.5.

Cohorts:
  EMTAB1980  E-MTAB-1980 (Sato 2013), Agilent GPL6480, Japan, OS (cBioPortal)
  CPTAC      CPTAC-CCRCC (Clark 2019), RNA-seq, OS
  GSE29609   Brannon/Edeline MSKCC, Agilent GPL1708 two-color, OS (+DSS)

Output: external_metrics.tsv
"""
import os, pickle, warnings
import numpy as np, pandas as pd
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sklearn.metrics import roc_auc_score
warnings.filterwarnings("ignore")

DIR = os.path.dirname(os.path.abspath(__file__))
EXT = f"{os.path.dirname(os.path.abspath(__file__))}/external_data"
COHORTS = [("GSE65904", "Illumina (Lund, DSS)"),
           ("GSE54467", "Illumina (Australia, MSS)"),
           ("GSE19234", "Affymetrix (OS)")]

M = pickle.load(open(f"{DIR}/model.pkl", "rb"))
mdl, panel = M["model"], M["panel"]
print(f"panel ({len(panel)}): {panel}\n")

def rank_vec(v):
    v = np.asarray(v, float); o = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1); return o

def evaluate(name, platform):
    E = pd.read_csv(f"{EXT}/{name}/expr_symbol.tsv", sep="\t", index_col=0)
    E.columns = E.columns.astype(str)
    c = pd.read_csv(f"{EXT}/{name}/clinical_os.tsv", sep="\t", index_col=0)
    c.index = c.index.astype(str)
    ids = [s for s in c.index if s in E.columns]
    t = c.loc[ids, "time"].values.astype(float); e = c.loc[ids, "event"].astype(int).values
    av = set(E.index); cov = 0; cols = []
    for g in panel:
        if g in av: cols.append(rank_vec(E.loc[g, ids].values.astype(float))); cov += 1
        else: cols.append(np.full(len(ids), 0.5))
    X = np.column_stack(cols); s = mdl.predict(X)
    C = concordance_index(t, -s, e)
    sz = (s - s.mean()) / (s.std() or 1)
    r = CoxPHFitter().fit(pd.DataFrame({"s": sz, "time": t, "event": e}), "time", "event").summary.loc["s"]
    def auc(T):
        y = np.where((e == 1) & (t <= T), 1, np.where(t > T, 0, np.nan)); k = ~np.isnan(y)
        return roc_auc_score(y[k].astype(int), s[k]) if len(set(y[k])) >= 2 else np.nan
    return dict(cohort=name, platform=platform, endpoint="OS", n=len(ids), events=int(e.sum()),
                genes_cov=f"{cov}/{len(panel)}", C=round(C, 3), AUC60=round(auc(60), 3),
                HR_perSD=round(float(r["exp(coef)"]), 2), HR_lo=round(float(r["exp(coef) lower 95%"]), 2),
                HR_hi=round(float(r["exp(coef) upper 95%"]), 2), HR_p=float(r["p"]))

rows = [evaluate(n, p) for n, p in COHORTS]
out = pd.DataFrame(rows)
out.to_csv(f"{DIR}/external_metrics.tsv", sep="\t", index=False)
pd.set_option("display.width", 220, "display.max_columns", 30)
print("=== EXTERNAL VALIDATION — 3 independent melanoma cohorts (frozen TCGA-SKCM CGB) ===")
print(out.to_string(index=False))
print(f"\nmean external C = {np.mean([r['C'] for r in rows]):.3f}  (n_total={sum(r['n'] for r in rows)})")
print("saved -> external_metrics.tsv")
