"""Full external validation of the merged pan-MPM model: train each panel (BIRC5+CEP55,
+OXTR, published meso signatures, the 6 FS-selected panels) on the merged 150-sample train
(TCGA+MESOMICS+Bueno), then validate on ALL truly-external cohorts we have:
  NCI2023 (xiao/meso_nci2023), Blum (processed store)   [NCARD excluded — confidential]
plus the merged held-out 172 (internal reference). Endpoint OS, 18-mo landmark.
Panels reused from merged_birc5_panels.json (produced by 12_merged_birc5_cep55.py).
Output: external_validation_all.tsv, external_validation_summary.tsv
"""
import os, json, warnings, numpy as np, pandas as pd, openpyxl
warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from sksurv.util import Surv
from sksurv.metrics import concordance_index_censored
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB

MP="/UPSTREAM/ge/merged_panmpm/split"; XIAO="/UPSTREAM/fs"
PROC=f"{XIAO}/mpm_biomarker_pipeline/data/processed"; FS2="/UPSTREAM/fs2/feature_selection"
DIR=os.path.dirname(os.path.abspath(__file__)); LMK=18.0; SEED=42

def rank_vec(v):
    v=np.asarray(v,float); o=np.full(len(v),0.5); k=~np.isnan(v)
    if k.sum()<3: return o
    o[k]=(pd.Series(v[k]).rank(method="average").values-1)/(k.sum()-1); return o
def feats(M,cols,genes):
    return np.column_stack([rank_vec(pd.to_numeric(M.loc[g,cols],errors="coerce").astype(float).values) if g in M.index else np.full(len(cols),0.5) for g in genes])
def cindex(t,r,e): return concordance_index_censored(e.astype(bool),t,r)[0]
def metrics(score,t,e):
    t=np.asarray(t,float); e=np.asarray(e,int); C=cindex(t,score,e)
    y=np.where((e==1)&(t<=LMK),1,np.where(t>LMK,0,np.nan)); k=~np.isnan(y)
    A=roc_auc_score(y[k].astype(int),score[k]) if len(set(y[k]))>=2 else np.nan
    sz=(score-score.mean())/(score.std() or 1)
    try:
        r=CoxPHFitter().fit(pd.DataFrame({"s":sz,"time":t,"event":e}),"time","event").summary.loc["s"]; HR,p=float(r["exp(coef)"]),float(r["p"])
    except Exception: HR,p=np.nan,np.nan
    return round(C,3),round(A,3),round(HR,2),p

def build_surv():
    rec={}
    t=pd.read_csv(f"{XIAO}/meso_tcga/clinical_survival_merged.tsv",sep="\t")
    for _,r in t.iterrows():
        mo=pd.to_numeric(r["OS.time"],errors="coerce")
        if pd.notna(mo): rec[f"TCGA_{str(r['sample'])[:15]}"]=(mo/30.44,int(pd.to_numeric(r["OS"],errors="coerce")==1))
    wb=openpyxl.load_workbook(f"{XIAO}/meso_mesomics/TableS2-3_SamplesOverview.xlsx",read_only=True)
    rows=list(wb["S2 Sample overview"].iter_rows(values_only=True)); h=[str(c) for c in rows[2]]; ci={c:i for i,c in enumerate(h)}
    for r in rows[3:]:
        sid=r[ci["ID_MESOMICS"]]; mo=pd.to_numeric(pd.Series([r[ci["Survival.Time"]]]),errors="coerce")[0]
        if sid and pd.notna(mo): rec[f"MESOMICS_{sid}"]=(float(mo),int(str(r[ci["Survival.Censor"]]).lower()=="dead"))
    b=pd.read_csv(f"{PROC}/survival_bueno.tsv",sep="\t").dropna(subset=["months","event"])
    for _,r in b.iterrows(): rec[str(r["sample"])]=(float(r["months"]),int(r["event"]))
    s=pd.DataFrame(rec,index=["time","event"]).T; s["time"]=s["time"].clip(lower=0.03); return s

# ---- merged training ----
expr_tr=pd.read_csv(f"{MP}/expression_train.tsv",sep="\t",index_col=0)
expr_va=pd.read_csv(f"{MP}/expression_validation.tsv",sep="\t",index_col=0)
surv=build_surv()
TR=[s for s in expr_tr.columns if s in surv.index]; VA=[s for s in expr_va.columns if s in surv.index]
ttr,etr=surv.loc[TR,"time"].values.astype(float),surv.loc[TR,"event"].values.astype(int)
ytr=Surv.from_arrays(etr.astype(bool),np.clip(ttr,1e-3,None))
print(f"merged train {len(TR)} (ev {int(etr.sum())})")

# ---- external cohorts (salmon gene_name TPM + OS) ----
def load_salmon(path):
    e=pd.read_csv(path,sep="\t"); e=e.drop(columns=["gene_id"],errors="ignore")
    e=e[~e["gene_name"].duplicated(keep="first")].set_index("gene_name"); return e
def surv_frame(ids,t,e):
    return pd.DataFrame({"time":t,"event":e},index=ids)

EXT={}   # NCARD excluded (confidential data)
# NCI2023 (100-patient count matrix; rank encoding is monotone-invariant so raw counts are fine)
NCI23="/UPSTREAM/fs/meso_nci2023/supplementary_tables"
ce=pd.read_excel(f"{NCI23}/TableS3_gene_expression.xlsx",header=3)
ce=ce.drop(columns=["Ensembl_gene_ID"],errors="ignore")
ce=ce[~ce["common_gene_name"].astype(str).duplicated(keep="first")].set_index("common_gene_name")
ci=pd.read_csv(f"{FS2}/NCI/Table_S4_clic.csv"); ci.columns=[c.strip().lstrip("﻿") for c in ci.columns]
oscol=[c for c in ci.columns if "overall survival" in c.lower()][0]; evcol=[c for c in ci.columns if "live/dead" in c.lower()][0]
ci["time"]=pd.to_numeric(ci[oscol],errors="coerce")/30.44; ci["event"]=pd.to_numeric(ci[evcol],errors="coerce")
ci=ci.dropna(subset=["time","event"]); ci=ci[ci["time"]>0]; ci["Patient_ID"]=ci["Patient_ID"].astype(str)
ss=[s for s in ci["Patient_ID"] if s in ce.columns]; ci=ci.set_index("Patient_ID").loc[ss]
EXT["NCI2023"]=(ce,ss,ci["time"].values,ci["event"].astype(int).values)
# Blum (processed store, symbol)
be=pd.read_csv(f"{PROC}/expression_blum_external.tsv.gz",sep="\t",index_col=0); be=be[~be.index.duplicated(keep="first")]
bs=pd.read_csv(f"{PROC}/survival_blum_external.tsv",sep="\t").dropna(subset=["months","event"]); bs=bs[bs["months"]>0].set_index("sample")
ss=[s for s in bs.index if s in be.columns]
EXT["Blum"]=(be,ss,bs.loc[ss,"months"].values.astype(float),bs.loc[ss,"event"].astype(int).values)
for nm,(e,ss,t,ev) in EXT.items(): print(f"  {nm}: n={len(ss)} events={int(np.sum(ev))} genes={e.shape[0]}")

# ---- panels (reuse selection from step 12) ----
ALL=json.load(open(f"{DIR}/merged_birc5_panels.json"))
KIND={}
for k in ALL:
    KIND[k]="focus" if k in("BIRC5+CEP55","BIRC5+CEP55+OXTR") else ("FS-method" if k in("LASSO-Cox","Univariate-Cox","Random-Forest","RFE","FBED","SES") else "published")

COH=[("merged-heldout",expr_va,VA,surv.loc[VA,"time"].values.astype(float),surv.loc[VA,"event"].values.astype(int))]
for nm,(e,ss,t,ev) in EXT.items(): COH.append((nm,e,ss,t,ev))
EXTNAMES=list(EXT.keys())

print("\ntraining+validating each panel on all cohorts ...")
long=[]
for name,panel in ALL.items():
    if not panel: continue
    use=[g for g in panel if g in expr_tr.index and expr_tr.loc[g,TR].nunique()>1]
    if not use: continue
    mdl=CGB(n_estimators=300,learning_rate=0.1,random_state=SEED).fit(feats(expr_tr,TR,use),ytr)
    for cn,expr,ss,t,e in COH:
        C,A,HR,p=metrics(mdl.predict(feats(expr,ss,use)),t,e)
        long.append(dict(panel=name,kind=KIND[name],cohort=cn,n=len(ss),events=int(np.sum(e)),n_genes=len(use),miss=len([g for g in use if g not in set(expr.index)]),C=C,AUC18=A,HR_perSD=HR,p=p))
L=pd.DataFrame(long); L.to_csv(f"{DIR}/external_validation_all.tsv",sep="\t",index=False)

ext=L[L.cohort.isin(EXTNAMES)]
held=L[L.cohort=="merged-heldout"].set_index("panel")
summ=ext.groupby("panel").agg(kind=("kind","first"),n_genes=("n_genes","first"),
        mean_ext_C=("C","mean"),mean_ext_HR=("HR_perSD","mean"),ext_nsig=("p",lambda s:int((s<0.05).sum()))).reset_index()
summ["heldout_C"]=summ["panel"].map(held["C"]); summ["heldout_HR"]=summ["panel"].map(held["HR_perSD"])
for cn,key in [("NCI2023","NCI2023"),("Blum","Blum")]:
    summ[f"C_{cn}"]=summ["panel"].map(L[L.cohort==key].set_index("panel")["C"])
summ=summ[["panel","kind","n_genes","heldout_C","C_NCI2023","C_Blum","mean_ext_C","mean_ext_HR","ext_nsig"]].sort_values("mean_ext_C",ascending=False)
for c in ["heldout_C","mean_ext_C","mean_ext_HR"]: summ[c]=summ[c].round(3)
summ.to_csv(f"{DIR}/external_validation_summary.tsv",sep="\t",index=False)
pd.set_option("display.width",220)
print(f"\n=== RANK: held-out + external ({EXTNAMES}); mean_ext over {len(EXTNAMES)} cohorts (ext_nsig of {len(EXTNAMES)}) ===")
print(summ.to_string(index=False))
print("\nsaved -> external_validation_all.tsv, external_validation_summary.tsv")
