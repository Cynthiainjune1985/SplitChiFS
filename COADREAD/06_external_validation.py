"""STEP 6 (COADREAD) -- external validation on two colorectal cohorts (overall survival).

  GSE39582 (Affy GPL570, n=556, Marisa/CIT -- 19 Non-Tumoral samples dropped)
  GSE17536 (Affy GPL570, n=177, Smith/Moffitt)

The frozen COADREAD CGB panel is trained on the TCGA-COADREAD 80% train fold (within-cohort
rank features) and scored on each cohort by gene-symbol match. Reports C / AUC36 / HR-per-SD.
GSE14333 is excluded: it carries DFS only, not OS.
Cohort matrices are prebuilt by 00_build_data.py under external_data/.
"""
import os, warnings
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
warnings.filterwarnings("ignore")
DIR = os.path.dirname(os.path.abspath(__file__)); EXTD = f"{DIR}/external_data"; LMK = 36.0
EXTNAMES = ["GSE39582", "GSE17536"]

def rank_vec(v):
    v = np.asarray(v, float); o = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1); return o
def feats(E, s, g):
    av = set(E.index)
    return np.column_stack([rank_vec(pd.to_numeric(E.loc[x, s], errors="coerce").astype(float).values)
                            if x in av else np.full(len(s), 0.5) for x in g])
def lm(t, e, T):
    y = np.full(len(t), np.nan); y = np.where((e == 1) & (t <= T), 1, y); y = np.where(t > T, 0, y); return y

clin = pd.read_csv(f"{DIR}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{DIR}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
panel = pd.read_csv(f"{DIR}/final_panel.tsv", sep="\t").gene.tolist()
tx = pd.read_csv(f"{DIR}/blca_log2tpm.tsv", sep="\t")
tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tcga = tx[[c for c in tx.columns if c in clin.index]]

use = [g for g in panel if g in tcga.index and len(set(tcga.loc[g, TR])) > 1]
mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=42).fit(
    feats(tcga, TR, use),
    Surv.from_arrays(clin.loc[TR, "event"].astype(bool).values, clin.loc[TR, "time"].values.astype(float)))
print(f"panel genes used for scoring: {len(use)}/{len(panel)}")

rows = []
for nm in EXTNAMES:
    E = pd.read_csv(f"{EXTD}/{nm}/expr_symbol.tsv", sep="\t", index_col=0)
    E = E[~E.index.duplicated(keep="first")]
    cl = pd.read_csv(f"{EXTD}/{nm}/clinical_os.tsv", sep="\t", index_col=0)
    E.columns = E.columns.astype(str); cl.index = cl.index.astype(str)
    samp = [x for x in cl.index if x in E.columns]; cl = cl.loc[samp]
    s = mdl.predict(feats(E, samp, use))
    t = cl.time.values.astype(float); e = cl.event.astype(int).values
    C = concordance_index(t, -s, e); sz = (s - s.mean()) / (s.std() or 1)
    rc = CoxPHFitter().fit(pd.DataFrame({"s": sz, "time": t, "event": e}), "time", "event").summary.loc["s"]
    y = lm(t, e, LMK); k = ~np.isnan(y)
    A = roc_auc_score(y[k].astype(int), s[k]) if len(set(y[k])) >= 2 else np.nan
    rows.append(dict(cohort=nm, n=len(samp), events=int(e.sum()),
                     genes_missing=len([g for g in use if g not in set(E.index)]),
                     C=round(C, 3), AUC36=round(A, 3) if A == A else np.nan,
                     HR_perSD=round(float(rc["exp(coef)"]), 2), HR_p=float(rc["p"])))
out = pd.DataFrame(rows)
out.to_csv(f"{DIR}/external_metrics.tsv", sep="\t", index=False)
print("\n=== TCGA-COADREAD panel -- EXTERNAL validation ===")
print(out.to_string(index=False))
print(f"\nmean external C = {out.C.mean():.3f}")
print("\nsaved -> external_metrics.tsv")
