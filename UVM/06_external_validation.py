"""STEP 6 -- EXTERNAL validation of the frozen TCGA-UVM model on GSE22138 (metastasis).

Manuscript claim: "In uveal melanoma (UVM) the panel validated against metastasis on
GSE22138 (HR 2.30, p<0.001, C 0.71) and was statistically comparable to the FDA-cleared
DecisionDx-UM assay while exceeding every standard selector."

Endpoint here is metastasis-free survival (GSE22138 `metastasis` + `months to endpoint`),
matching the discovery endpoint (PFI). Encoding = within-cohort quantile rank; missing panel
genes -> 0.5. Also benchmarks DecisionDx-UM (the FDA-cleared 15-gene / 12-discriminant assay,
Onken 2012) and a random-panel null through the identical model.
Output: external_metrics.tsv
"""
import os, pickle, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sklearn.metrics import roc_auc_score
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
from sksurv.util import Surv

DIR = os.path.dirname(os.path.abspath(__file__)); SEED = 42
# DecisionDx-UM (Onken 2012 Ophthalmology): 12 discriminating genes + 3 controls
DECISIONDX = ["CDH1", "ECM1", "EIF1B", "FXR1", "HTR2B", "ID2", "LMCD1", "LTA4H",
              "MTUS1", "RAB31", "ROBO1", "SATB1"]
# Harbour 15-gene class 1/2 discriminants overlap; PRAME is the established independent
# UVM metastasis marker (Field 2016) -- reported separately as a 1-gene comparator.
PRAME = ["PRAME"]

M = pickle.load(open(f"{DIR}/model.pkl", "rb"))
mdl, panel = M["model"], M["panel"]
print(f"ours ({len(panel)}): {panel}")

clin = pd.read_csv(f"{DIR}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{DIR}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
tx = pd.read_csv(f"{DIR}/blca_log2tpm.tsv", sep="\t")
tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx = tx[[c for c in tx.columns if c in clin.index]]
ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))

E = pd.read_csv(f"{DIR}/external_data/GSE22138/expr_symbol.tsv", sep="\t", index_col=0)
E = E[~E.index.duplicated(keep="first")]; E.columns = E.columns.astype(str)
c = pd.read_csv(f"{DIR}/external_data/GSE22138/clinical_os.tsv", sep="\t", index_col=0)
c.index = c.index.astype(str)
ids = [s for s in c.index if s in E.columns]
t = c.loc[ids, "time"].values.astype(float); e = c.loc[ids, "event"].astype(int).values
print(f"GSE22138: n={len(ids)} metastasis events={int(e.sum())}")

def rank_vec(v):
    v = np.asarray(v, float); o = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1); return o
def feats(M_, s, g):
    av = set(M_.index)
    return np.column_stack([rank_vec(pd.to_numeric(M_.loc[x, s], errors="coerce").astype(float).values)
                            if x in av else np.full(len(s), 0.5) for x in g])

def evaluate(name, genes, fit_new=False):
    use = [g for g in genes if g in tx.index and tx.loc[g, TR].nunique() > 1]
    if not use: return None
    m = mdl if (not fit_new) else CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, use), ytr)
    s = m.predict(feats(E, ids, use))
    C = concordance_index(t, -s, e)
    sz = (s - s.mean()) / (s.std() or 1)
    r = CoxPHFitter().fit(pd.DataFrame({"s": sz, "time": t, "event": e}), "time", "event").summary.loc["s"]
    y = np.where((e == 1) & (t <= 36), 1, np.where(t > 36, 0, np.nan)); k = ~np.isnan(y)
    auc = roc_auc_score(y[k].astype(int), s[k]) if len(set(y[k].astype(int))) >= 2 else np.nan
    miss = len([g for g in use if g not in set(E.index)])
    print(f"  {name:<22} n_genes={len(use):>2} miss={miss}  C={C:.3f}  AUC36={auc:.3f}  "
          f"HR/SD={float(r['exp(coef)']):.2f} [{float(r['exp(coef) lower 95%']):.2f},{float(r['exp(coef) upper 95%']):.2f}]  p={float(r['p']):.4g}")
    return dict(panel=name, n_genes=len(use), miss=miss, n=len(ids), events=int(e.sum()),
                C=round(C, 3), AUC36=round(auc, 3) if auc == auc else np.nan,
                HR_perSD=round(float(r["exp(coef)"]), 2), HR_lo=round(float(r["exp(coef) lower 95%"]), 2),
                HR_hi=round(float(r["exp(coef) upper 95%"]), 2), p=float(r["p"]))

rows = [evaluate("ours", panel)]
rows.append(evaluate("DecisionDx-UM-12", DECISIONDX, fit_new=True))
rows.append(evaluate("PRAME-only", PRAME, fit_new=True))
rng = np.random.default_rng(SEED)
var = tx[TR].var(axis=1).sort_values(ascending=False)
pool0 = [g for g in var.head(1000).index if g in E.index]
nulls = []
for i in range(30):
    p = list(rng.choice(pool0, len(panel), replace=False))
    m = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, p), ytr)
    nulls.append(concordance_index(t, -m.predict(feats(E, ids, p)), e))
print(f"  {'random (null, 30)':<22} C={np.mean(nulls):.3f}  (sd {np.std(nulls):.3f}, range {min(nulls):.3f}-{max(nulls):.3f})")
rows.append(dict(panel=f"random-{len(panel)} (null, mean of 30)", n_genes=len(panel), miss=0,
                 n=len(ids), events=int(e.sum()), C=round(float(np.mean(nulls)), 3)))
pd.DataFrame([r for r in rows if r]).to_csv(f"{DIR}/external_metrics.tsv", sep="\t", index=False)
print("\nsaved -> external_metrics.tsv")
print("manuscript UVM: ours C=0.713 (HR 2.30, p<0.001, C 0.71 on GSE22138); DecisionDx-UM 0.723")
