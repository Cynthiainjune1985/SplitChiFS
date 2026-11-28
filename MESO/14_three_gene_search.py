"""What about 3 genes? Find the best BIRC5+CEP55+X third gene, chosen on the merged TRAIN
(5-fold CV C-index) to avoid snooping the external test set, then report its external
validation (NCI2023 + Blum) [NCARD excluded — confidential]. Also: the 6 FS methods restricted to 3 genes, and the
published 3-gene panels, for reference. Same merged pan-MPM training + CGB-on-rank pipeline.
Output: three_gene_search.tsv
"""
import os, json, warnings, numpy as np, pandas as pd, openpyxl
warnings.filterwarnings("ignore")
from sklearn.model_selection import KFold
from lifelines import CoxPHFitter
from sksurv.util import Surv
from sksurv.metrics import concordance_index_censored
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB

MP="/UPSTREAM/ge/merged_panmpm/split"; XIAO="/UPSTREAM/fs"
PROC=f"{XIAO}/mpm_biomarker_pipeline/data/processed"; FS2="/UPSTREAM/fs2/feature_selection"
NCI23="/UPSTREAM/fs/meso_nci2023/supplementary_tables"; SEED=42
FIXED=["BIRC5","CEP55"]

def rank_vec(v):
    v=np.asarray(v,float); o=np.full(len(v),0.5); k=~np.isnan(v)
    if k.sum()<3: return o
    o[k]=(pd.Series(v[k]).rank(method="average").values-1)/(k.sum()-1); return o
def feats(M,cols,genes):
    return np.column_stack([rank_vec(pd.to_numeric(M.loc[g,cols],errors="coerce").astype(float).values) if g in M.index else np.full(len(cols),0.5) for g in genes])
def cidx(t,r,e): return concordance_index_censored(e.astype(bool),t,r)[0]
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

expr_tr=pd.read_csv(f"{MP}/expression_train.tsv",sep="\t",index_col=0)
surv=build_surv()
TR=[s for s in expr_tr.columns if s in surv.index]
ttr=surv.loc[TR,"time"].values.astype(float); etr=surv.loc[TR,"event"].values.astype(int)
ytr=Surv.from_arrays(etr.astype(bool),np.clip(ttr,1e-3,None))

# ---- external cohorts ----
def load_salmon(path):
    e=pd.read_csv(path,sep="\t").drop(columns=["gene_id"],errors="ignore")
    return e[~e["gene_name"].duplicated(keep="first")].set_index("gene_name")
EXT={}   # NCARD excluded (confidential data)
ce=pd.read_excel(f"{NCI23}/TableS3_gene_expression.xlsx",header=3).drop(columns=["Ensembl_gene_ID"],errors="ignore")
ce=ce[~ce["common_gene_name"].astype(str).duplicated(keep="first")].set_index("common_gene_name")
ci=pd.read_csv(f"{FS2}/NCI/Table_S4_clic.csv"); ci.columns=[c.strip().lstrip("﻿") for c in ci.columns]
oc=[c for c in ci.columns if "overall survival" in c.lower()][0]; ec=[c for c in ci.columns if "live/dead" in c.lower()][0]
ci["time"]=pd.to_numeric(ci[oc],errors="coerce")/30.44; ci["event"]=pd.to_numeric(ci[ec],errors="coerce")
ci=ci.dropna(subset=["time","event"]); ci=ci[ci["time"]>0]; ci["Patient_ID"]=ci["Patient_ID"].astype(str)
ss=[s for s in ci["Patient_ID"] if s in ce.columns]; ci=ci.set_index("Patient_ID").loc[ss]
EXT["NCI2023"]=(ce,ss,ci["time"].values,ci["event"].astype(int).values)
be=pd.read_csv(f"{PROC}/expression_blum_external.tsv.gz",sep="\t",index_col=0); be=be[~be.index.duplicated(keep="first")]
bs=pd.read_csv(f"{PROC}/survival_blum_external.tsv",sep="\t").dropna(subset=["months","event"]); bs=bs[bs["months"]>0].set_index("sample")
ss=[s for s in bs.index if s in be.columns]
EXT["Blum"]=(be,ss,bs.loc[ss,"months"].values.astype(float),bs.loc[ss,"event"].astype(int).values)

def train_eval(genes):
    use=[g for g in genes if g in expr_tr.index and expr_tr.loc[g,TR].nunique()>1]
    if len(use)<2: return None
    m=CGB(n_estimators=300,learning_rate=0.1,random_state=SEED).fit(feats(expr_tr,TR,use),ytr)
    ext=[]
    for nm,(e,cs,t,ev) in EXT.items():
        ext.append(cidx(t,m.predict(feats(e,cs,use)),ev))
    return use,round(float(np.mean(ext)),3),{nm:round(c,3) for nm,c in zip(EXT,ext)}
def cv_c(genes,folds=5):
    use=[g for g in genes if g in expr_tr.index and expr_tr.loc[g,TR].nunique()>1]
    kf=KFold(folds,shuffle=True,random_state=SEED); cs=[]
    TRa=np.array(TR)
    for tri,tei in kf.split(TRa):
        tr,te=list(TRa[tri]),list(TRa[tei])
        yt=Surv.from_arrays(etr[tri].astype(bool),np.clip(ttr[tri],1e-3,None))
        m=CGB(n_estimators=300,learning_rate=0.1,random_state=SEED).fit(feats(expr_tr,tr,use),yt)
        cs.append(cidx(ttr[tei],m.predict(feats(expr_tr,te,use)),etr[tei]))
    return float(np.mean(cs))

# candidate 3rd genes: ours-13 + published-sig genes + top-30 univariate-survival on train
ours13=['AC006064.4','ALDH1A1','CDC20','COL14A1','COL7A1','CPXM2','DKK1','OXTR','PKP3','RPRM','SPON1','TSPAN7','UBE2C']
pubg=['LSM6','GZMB','HJURP','CDH2','CKS2','KIF11','KIF18B','LOX','IRF9','USP18','COL4A1','ITGA5','FN1','ITGB1',
      'COL5A1','ALDH2','KIF20A','ADH1B','SDC1','VCAN','CDK1','TOP2A','CCNB2','NUSAP1','AURKA','ASPM','INHBA','CAT','SORT1','TNFSF13B']
var=expr_tr[TR].var(axis=1).sort_values(ascending=False)
topvar=[g for g in var.head(500).index]
uni={}
for g in topvar:
    try: uni[g]=abs(cidx(ttr,feats(expr_tr,TR,[g])[:,0],etr)-0.5)
    except Exception: uni[g]=0
topuni=[g for g,_ in sorted(uni.items(),key=lambda x:-x[1])[:30]]
cand=sorted(set(ours13+pubg+topuni)-set(FIXED))
cand=[g for g in cand if g in expr_tr.index]
print(f"candidate 3rd genes: {len(cand)}")

# rank BIRC5+CEP55+X by TRAIN 5-fold CV (honest: no external snooping)
scored=[]
for g in cand:
    scored.append((g,round(cv_c(FIXED+[g]),3)))
scored.sort(key=lambda x:-x[1])
print("\n=== best 3rd gene by merged-train 5-fold CV (then reported on external) ===")
rows=[]
base2=train_eval(FIXED); print(f"BIRC5+CEP55 (2-gene reference): trainCV={cv_c(FIXED):.3f}  extC={base2[1]}  {base2[2]}")
for g,cv in scored[:10]:
    r=train_eval(FIXED+[g])
    rows.append(dict(panel=f"BIRC5+CEP55+{g}",kind="3-gene",trainCV=cv,extC=r[1],**r[2]))
# reference 3-gene comparators
for nm,gs in [("BIRC5+CEP55+OXTR",FIXED+["OXTR"]),("FrontOnc3(pub)",['LSM6','GZMB','HJURP'])]:
    r=train_eval(gs); rows.append(dict(panel=nm,kind="ref",trainCV=round(cv_c(gs),3),extC=r[1],**r[2]))
df=pd.DataFrame(rows).sort_values("extC",ascending=False)
df.to_csv("/UPSTREAM/MS/Rep/MESO/three_gene_search.tsv",sep="\t",index=False)
pd.set_option("display.width",200)
print(df.to_string(index=False))
print(f"\n(2-gene BIRC5+CEP55 reference extC={base2[1]})")
print("saved -> three_gene_search.tsv")
