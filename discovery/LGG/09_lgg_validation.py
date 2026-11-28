"""TCGA-LGG — reproduce the deployed model and validate on all 5 unseen groups.

Same pipeline as BRCA: seed-42 stratified 80/20 split, within-cohort rank encoding,
ComponentwiseGB (n=300, lr=0.1, seed 42) trained on the TCGA-LGG 80% train fold.
Endpoint = overall survival; 36-month landmark for AUC (glioma cohorts carry OS only).
Validates the frozen 20-gene (panel_lgg20) and 48-gene (final_panel) panels on:
  TCGA-unseen (20%), CGGA-693, CGGA-325, Gravendeel, Rembrandt.
Output: lgg_validation.tsv
"""
import os, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB

SRC=os.path.dirname(os.path.abspath(__file__)); DIR=os.path.dirname(os.path.abspath(__file__))
LMK=36.0; SEED=42

def rank_vec(v):
    v=np.asarray(v,float); o=np.full(len(v),0.5); k=~np.isnan(v)
    if k.sum()<3: return o
    o[k]=(pd.Series(v[k]).rank(method="average").values-1)/(k.sum()-1); return o
def feats(E,s,g):
    av=set(E.index)
    return np.column_stack([rank_vec(pd.to_numeric(E.loc[x,s],errors="coerce").astype(float).values) if x in av else np.full(len(s),0.5) for x in g])
def metrics(s,t,e):
    t=np.asarray(t,float); e=np.asarray(e,int)
    C=concordance_index(t,-s,e)
    y=np.where((e==1)&(t<=LMK),1,np.where(t>LMK,0,np.nan)); k=~np.isnan(y)
    A=roc_auc_score(y[k].astype(int),s[k]) if len(set(y[k]))>=2 else np.nan
    sz=(s-s.mean())/(s.std() or 1)
    r=CoxPHFitter().fit(pd.DataFrame({"s":sz,"time":t,"event":e}),"time","event").summary.loc["s"]
    return round(C,3),round(A,3),round(float(r["exp(coef)"]),2),float(r["p"])

# ---- TCGA train ----
clin=pd.read_csv(f"{SRC}/blca_clinical.tsv",sep="\t",index_col=0)
sp=pd.read_csv(f"{SRC}/split_ids.tsv",sep="\t")
TR=[s for s in sp[sp.split=="train"].case_submitter_id if s in clin.index]
UN=[s for s in sp[sp.split=="unseen"].case_submitter_id if s in clin.index]
tx=pd.read_csv(f"{SRC}/blca_log2tpm.tsv",sep="\t"); tx=tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx=tx[[c for c in tx.columns if c in clin.index]]
ttr=clin.loc[TR,"time"].values.astype(float); etr=clin.loc[TR,"event"].astype(int).values
ytr=Surv.from_arrays(etr.astype(bool),ttr)
print(f"TCGA-LGG train n={len(TR)} (events {int(etr.sum())})  unseen n={len(UN)} (events {int(clin.loc[UN,'event'].sum())})")

# ---- external cohorts (expr_symbol + clinical_os) ----
EXT={}
for coh in ["CGGA_693","CGGA_325","Gravendeel","Rembrandt"]:
    ge=pd.read_csv(f"{SRC}/external_data/{coh}/expr_symbol.tsv",sep="\t",index_col=0); ge=ge[~ge.index.duplicated(keep="first")]
    cl=pd.read_csv(f"{SRC}/external_data/{coh}/clinical_os.tsv",sep="\t",index_col=0)
    ss=[x for x in cl.index if x in ge.columns]
    EXT[coh]=(ge,ss,cl.loc[ss,"time"].values,cl.loc[ss,"event"].astype(int).values)

PANELS={"LGG-20":pd.read_csv(f"{SRC}/panel_lgg20.tsv",sep="\t").gene.tolist(),
        "LGG-48":pd.read_csv(f"{SRC}/final_panel.tsv",sep="\t").gene.tolist()}

rows=[]
for pname,panel in PANELS.items():
    use=[g for g in panel if g in tx.index and tx.loc[g,TR].nunique()>1]
    mdl=CGB(n_estimators=300,learning_rate=0.1,random_state=SEED).fit(feats(tx,TR,use),ytr)
    # TCGA-unseen (OS)
    C,A,HR,p=metrics(mdl.predict(feats(tx,UN,use)),clin.loc[UN,"time"].values,clin.loc[UN,"event"].astype(int).values)
    rows.append(dict(panel=pname,cohort="TCGA-unseen",n=len(UN),events=int(clin.loc[UN,'event'].sum()),
                     miss=len([g for g in use if g not in tx.index]),C=C,AUC36=A,HR_perSD=HR,p=p))
    for coh,(ge,ss,t,e) in EXT.items():
        C,A,HR,p=metrics(mdl.predict(feats(ge,ss,use)),t,e)
        rows.append(dict(panel=pname,cohort=coh,n=len(ss),events=int(np.sum(e)),
                         miss=len([g for g in use if g not in set(ge.index)]),C=C,AUC36=A,HR_perSD=HR,p=p))

out=pd.DataFrame(rows)
out.to_csv(f"{DIR}/lgg_validation.tsv",sep="\t",index=False)
for pname in PANELS:
    sub=out[out.panel==pname]
    ext=sub[sub.cohort!="TCGA-unseen"]
    print(f"\n=== {pname}  (mean external C = {ext.C.mean():.3f}) ===")
    print(sub[["cohort","n","events","miss","C","AUC36","HR_perSD","p"]].to_string(index=False))
print("\nsaved -> lgg_validation.tsv")
