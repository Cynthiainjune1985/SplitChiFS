"""STEP 9 -- Full validation of the frozen TCGA-BRCA 20-gene model under
DISEASE-SPECIFIC SURVIVAL, censored at 10 years (120 mo).

Endpoint rule (matches the folder's expanded_validation convention):
  * DSS<=10yr where cause-of-death exists: TCGA-unseen (TCGA-CDR), METABRIC (VITAL_STATUS)
  * OS<=10yr  otherwise:                   SCAN-B, GSE42568, GSE20685
  * <=10yr = administratively censor at 120 mo (event->0, time->120 if time>120)

Model = ComponentwiseGB(n=300, lr=0.1, seed=42) retrained on the saved 80% train
split + the saved 20-gene panel (deterministic -> identical to model.pkl), then
frozen. Within-cohort rank encoding; absent panel gene -> rank 0.5.
Outputs: dss10_validation.tsv
"""
import os, gzip, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB

D=os.path.dirname(os.path.abspath(__file__)); EXT=f"{D}/external_data"

def rank_vec(v):
    v=np.asarray(v,float); out=np.full(len(v),0.5); keep=~np.isnan(v)
    if keep.sum()<3: return out
    r=pd.Series(v[keep]).rank(method="average").values
    out[keep]=(r-1.0)/(len(r)-1.0) if len(r)>1 else 0.5; return out
def cap10(t,e,T=120.0):
    t=np.asarray(t,float); e=np.asarray(e,int)
    return np.minimum(t,T), np.where(t>T,0,e)

# ---------- retrain the frozen model (deterministic) ----------
panel=pd.read_csv(f"{D}/final_panel.tsv",sep="\t")["gene"].tolist()
lab=pd.read_csv(f"{D}/gene_label_map.tsv",sep="\t"); L2G=dict(zip(lab.label,lab.gene_id))
clin=pd.read_csv(f"{D}/blca_clinical.tsv",sep="\t",index_col=0)
split=pd.read_csv(f"{D}/split_ids.tsv",sep="\t")
train_ids=[s for s in split.loc[split.split=="train","case_submitter_id"] if s in clin.index]
unseen_ids=[s for s in split.loc[split.split=="unseen","case_submitter_id"] if s in clin.index]
ex=pd.read_csv(f"{D}/blca_log2tpm.tsv",sep="\t").set_index("gene_id")
def feats_gid(samples):
    cols={}
    for g in panel:
        gid=L2G.get(g)
        if gid is None or gid not in ex.index: cols[g]=np.full(len(samples),0.5)
        else: cols[g]=rank_vec(pd.to_numeric(ex.loc[gid,samples],errors="coerce").astype(float).values)
    return pd.DataFrame(cols,index=samples)[panel].values
ttr=clin.loc[train_ids,"time"].values.astype(float); etr=clin.loc[train_ids,"event"].astype(int).values
mdl=CGB(n_estimators=300,learning_rate=0.1,random_state=42).fit(feats_gid(train_ids),Surv.from_arrays(etr.astype(bool),ttr))
CUT=float(np.median(mdl.predict(feats_gid(train_ids))))
print(f"frozen model retrained: {len(panel)} genes, train n={len(train_ids)}, cutoff={CUT:.4f}")

def feats_sym(expr_by_sym,samples):
    cols={g:(rank_vec(pd.to_numeric(expr_by_sym.loc[g,samples],errors="coerce").astype(float).values)
             if g in expr_by_sym.index else np.full(len(samples),0.5)) for g in panel}
    miss=sum(1 for g in panel if g not in expr_by_sym.index)
    return pd.DataFrame(cols,index=samples)[panel].values, miss

def evaluate(name,endpoint,s,t,e):
    t=np.asarray(t,float); e=np.asarray(e,int)
    C=concordance_index(t,-s,e)
    sz=(s-s.mean())/(s.std() or 1.0)
    r=CoxPHFitter().fit(pd.DataFrame({"s":sz,"time":t,"event":e}),"time","event").summary.loc["s"]
    y=np.where((e==1)&(t<=60),1,np.where(t>60,0,np.nan)); k=~np.isnan(y)
    auc=roc_auc_score(y[k].astype(int),s[k]) if len(set(y[k]))>=2 else np.nan
    hi=(s>=CUT).astype(int)
    kmp=logrank_test(t[hi==1],t[hi==0],e[hi==1],e[hi==0]).p_value if hi.sum() and (1-hi).sum() else np.nan
    row=dict(cohort=name,endpoint=endpoint,n=len(s),events=int(e.sum()),C=round(C,3),
             HR_perSD=round(float(r["exp(coef)"]),2),HR_perSD_p=float(r["p"]),AUC60=round(auc,3),KM_p=kmp)
    print(f"  {name:<14}{endpoint:<12} n={row['n']:>4} ev={row['events']:>4}  C={row['C']:.3f}  "
          f"HR/SD={row['HR_perSD']:.2f} p={row['HR_perSD_p']:.2g}  AUC60={row['AUC60']:.3f}  KM_p={kmp:.2g}")
    return row

rows=[]
print("\nDISEASE-SPECIFIC SURVIVAL <=10yr validation (frozen TCGA-BRCA 20-gene CGB):")

# ---- TCGA-unseen: DSS<=10yr from TCGA-CDR ----
cdr=pd.read_excel(f"{EXT}/TCGA-CDR-Liu2018.xlsx",sheet_name="TCGA-CDR")
cdr=cdr[cdr["type"]=="BRCA"].copy(); cdr["case"]=cdr["bcr_patient_barcode"]
cdr["dss"]=pd.to_numeric(cdr["DSS"],errors="coerce"); cdr["dsst"]=pd.to_numeric(cdr["DSS.time"],errors="coerce")/30.4375
cdr=cdr.dropna(subset=["dss","dsst"]).set_index("case")
u=[c for c in unseen_ids if c in cdr.index]
s=mdl.predict(feats_gid(u)); t,e=cap10(cdr.loc[u,"dsst"].values,cdr.loc[u,"dss"].values)
rows.append(evaluate("TCGA-unseen","DSS<=10yr",s,t,e))

# ---- METABRIC: DSS<=10yr ----
mb=pd.read_csv(f"{EXT}/METABRIC/data_clinical_patient.txt",sep="\t",comment="#")
mb["vs"]=mb["VITAL_STATUS"].astype(str).str.strip(); mb["t"]=pd.to_numeric(mb["OS_MONTHS"],errors="coerce")
mb=mb.dropna(subset=["t"]); mb=mb[mb["t"]>0]
mb=mb[mb["vs"].isin(["Living","Died of Disease","Died of Other Causes"])].set_index("PATIENT_ID")
mbex=pd.read_csv(f"{EXT}/METABRIC/data_mrna_illumina_microarray.txt",sep="\t").drop(columns=["Entrez_Gene_Id"]).set_index("Hugo_Symbol")
mbex=mbex[~mbex.index.duplicated(keep="first")]
samp=[x for x in mb.index if x in mbex.columns]; mb=mb.loc[samp]
X,miss=feats_sym(mbex,samp); s=mdl.predict(X)
t,e=cap10(mb["t"].values,(mb["vs"]=="Died of Disease").astype(int).values)
rows.append(evaluate("METABRIC","DSS<=10yr",s,t,e))

# ---- SCAN-B: OS<=10yr ----
def parse(path,key):
    ti=vv=None
    for line in gzip.open(path,"rt"):
        if line.startswith("!Sample_title"): ti=[x.strip().strip('"') for x in line.rstrip().split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            v=[x.strip().strip('"') for x in line.rstrip().split("\t")[1:]]
            if v and v[0].lower().startswith(key): vv=[x.split(":",1)[1].strip() if ":" in x else "" for x in v]
    return ti,vv
meta=[]
for p in ["GSE96058-GPL11154_series_matrix.txt.gz","GSE96058-GPL18573_series_matrix.txt.gz"]:
    ti,dv=parse(f"{EXT}/SCAN_B_GSE96058/{p}","overall survival days"); _,ev=parse(f"{EXT}/SCAN_B_GSE96058/{p}","overall survival event")
    meta.append(pd.DataFrame({"title":ti,"days":dv,"event":ev}))
sm=pd.concat(meta,ignore_index=True); sm["t"]=pd.to_numeric(sm["days"],errors="coerce")/30.4375; sm["e"]=pd.to_numeric(sm["event"],errors="coerce")
sm=sm.dropna(subset=["t","e"]); sm=sm[sm["t"]>0].drop_duplicates("title").set_index("title")
sex=pd.read_csv(f"{EXT}/SCAN_B_GSE96058/GSE96058_gene_expression.csv.gz",index_col=0)
sex=sex.loc[:,~sex.columns.str.contains("repl")]; sex=sex[~sex.index.duplicated(keep="first")]
samp=[x for x in sm.index if x in sex.columns]; sm=sm.loc[samp]
X,_=feats_sym(sex,samp); s=mdl.predict(X); t,e=cap10(sm["t"].values,sm["e"].values.astype(int))
rows.append(evaluate("SCAN-B","OS<=10yr",s,t,e))

# ---- GSE42568, GSE20685: OS<=10yr ----
for g in ["GSE42568","GSE20685"]:
    cl=pd.read_csv(f"{EXT}/{g}/clinical_os.tsv",sep="\t",index_col=0)
    ge=pd.read_csv(f"{EXT}/{g}/expr_symbol.tsv",sep="\t",index_col=0); ge=ge[~ge.index.duplicated(keep="first")]
    samp=[x for x in cl.index if x in ge.columns]; cl=cl.loc[samp]
    X,_=feats_sym(ge,samp); s=mdl.predict(X); t,e=cap10(cl["time"].values,cl["event"].astype(int).values)
    rows.append(evaluate(g,"OS<=10yr",s,t,e))

out=pd.DataFrame(rows)
ext_rows=out[out.cohort.isin(["METABRIC","SCAN-B","GSE42568","GSE20685"])]
print(f"\nmean external C = {ext_rows.C.mean():.3f} (over {len(ext_rows)} external cohorts)")
out.to_csv(f"{D}/dss10_validation.tsv",sep="\t",index=False)
print("\n"+out.to_string(index=False))
print("\nsaved -> dss10_validation.tsv")
