"""STEP 11 -- extend the feature-selection / signature benchmark with AUC@60mo,
HR per SD, and Cox p, per cohort. Reuses the panels selected in featsel_panels.json
(no re-selection); identical CGB-on-rank pipeline; DSS<=10yr endpoints.
Output: featsel_benchmark_full.tsv  (long form: panel x cohort x metrics)
        featsel_benchmark_C.tsv / _AUC.tsv / _HR.tsv  (wide, one metric each)
"""
import os, gzip, json, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB

D=os.path.dirname(os.path.abspath(__file__)); EXT=f"{D}/external_data"; SEED=42
ALIAS={'NUF2':['CDCA1'],'NDC80':['KNTC2'],'ORC6':['ORC6L'],'AURKA':['STK15'],'CTSV':['CTSL2'],'CDK1':['CDC2'],
 'PCLAF':['KIAA0101'],'TK1':['TK'],'SLC39A6':['LIV1'],'QSOX2':['QSCN6L1'],'LPCAT1':['AYTL2'],'ECI2':['PECI'],
 'MSANTD3':['C9orf30'],'ZNF385D':['ZNF533'],'KDM7A':['JHDM1D'],'CMC2':['C16orf61'],'CCN4':['WISP1'],
 'PLA2G16':['HRASLS'],'ADGRG6':['GPR126'],'TBRG4':['HTF9C']}
def resolve(g,av):
    if g in av: return g
    for a in ALIAS.get(g,[]):
        if a in av: return a
    return None
def rank_vec(v):
    v=np.asarray(v,float); out=np.full(len(v),0.5); keep=~np.isnan(v)
    if keep.sum()<3: return out
    r=pd.Series(v[keep]).rank(method="average").values
    out[keep]=(r-1.0)/(len(r)-1.0) if len(r)>1 else 0.5; return out
def cap10(t,e,T=120.0):
    t=np.asarray(t,float); e=np.asarray(e,int); return np.minimum(t,T),np.where(t>T,0,e)
def feats(expr,samples,panel):
    av=set(expr.index); cols={}
    for g in panel:
        r=resolve(g,av)
        cols[g]=rank_vec(pd.to_numeric(expr.loc[r,samples],errors="coerce").astype(float).values) if r else np.full(len(samples),0.5)
    return pd.DataFrame(cols,index=samples)[panel].values

# ---- train ----
clin=pd.read_csv(f"{D}/blca_clinical.tsv",sep="\t",index_col=0)
sp=pd.read_csv(f"{D}/split_ids.tsv",sep="\t")
TR=[s for s in sp[sp.split=="train"].case_submitter_id if s in clin.index]
UN=[s for s in sp[sp.split=="unseen"].case_submitter_id if s in clin.index]
tx=pd.read_csv(f"{D}/blca_log2tpm.tsv",sep="\t"); tx=tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx=tx[[c for c in tx.columns if c in clin.index]]
ttr=clin.loc[TR,"time"].values.astype(float); etr=clin.loc[TR,"event"].astype(int).values
ytr=Surv.from_arrays(etr.astype(bool),np.clip(ttr,1e-3,None))

# ---- cohorts (DSS<=10yr) : reuse step-10 loaders ----
cdr=pd.read_excel(f"{EXT}/TCGA-CDR-Liu2018.xlsx",sheet_name="TCGA-CDR"); cdr=cdr[cdr["type"]=="BRCA"].set_index("bcr_patient_barcode")
u=[c for c in UN if c in cdr.index and pd.notna(cdr.loc[c,"DSS.time"]) and cdr.loc[c,"DSS.time"]>0]
ut,ue=cap10(cdr.loc[u,"DSS.time"].values/30.4375,cdr.loc[u,"DSS"].values)
mb=pd.read_csv(f"{EXT}/METABRIC/data_clinical_patient.txt",sep="\t",comment="#")
mb["vs"]=mb.VITAL_STATUS.astype(str).str.strip(); mb["t0"]=pd.to_numeric(mb.OS_MONTHS,errors="coerce")
mb=mb.dropna(subset=["t0"]); mb=mb[(mb.t0>0)&mb.vs.isin(["Living","Died of Disease","Died of Other Causes"])].set_index("PATIENT_ID")
mbex=pd.read_csv(f"{EXT}/METABRIC/data_mrna_illumina_microarray.txt",sep="\t").drop(columns=["Entrez_Gene_Id"]).set_index("Hugo_Symbol")
mbex=mbex[~mbex.index.duplicated(keep="first")]; mbs=[s for s in mb.index if s in mbex.columns]; mb=mb.loc[mbs]
mt,me=cap10(mb.t0.values,(mb.vs=="Died of Disease").astype(int).values)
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
sm=pd.concat(meta,ignore_index=True); sm["t"]=pd.to_numeric(sm.days,errors="coerce")/30.4375; sm["e"]=pd.to_numeric(sm.event,errors="coerce")
sm=sm.dropna(subset=["t","e"]); sm=sm[sm.t>0].drop_duplicates("title").set_index("title")
sex=pd.read_csv(f"{EXT}/SCAN_B_GSE96058/GSE96058_gene_expression.csv.gz",index_col=0)
sex=sex.loc[:,~sex.columns.str.contains("repl")]; sex=sex[~sex.index.duplicated(keep="first")]
sbs=[s for s in sm.index if s in sex.columns]; sm=sm.loc[sbs]; st,se=cap10(sm.t.values,sm.e.values.astype(int))
GSE={}
for g in ["GSE42568","GSE20685"]:
    cl=pd.read_csv(f"{EXT}/{g}/clinical_os.tsv",sep="\t",index_col=0)
    ge=pd.read_csv(f"{EXT}/{g}/expr_symbol.tsv",sep="\t",index_col=0); ge=ge[~ge.index.duplicated(keep="first")]
    ss=[x for x in cl.index if x in ge.columns]; cl=cl.loc[ss]; t,e=cap10(cl.time.values,cl.event.astype(int).values)
    GSE[g]=(ge,ss,t,e)
COHORTS=[("TCGA-unseen",tx,u,ut,ue,"DSS<=10y"),("METABRIC",mbex,mbs,mt,me,"DSS<=10y"),
         ("SCAN-B",sex,sbs,st,se,"OS<=10y"),
         ("GSE42568",GSE["GSE42568"][0],GSE["GSE42568"][1],GSE["GSE42568"][2],GSE["GSE42568"][3],"OS<=10y"),
         ("GSE20685",GSE["GSE20685"][0],GSE["GSE20685"][1],GSE["GSE20685"][2],GSE["GSE20685"][3],"OS<=10y")]

def metrics(s,t,e):
    C=concordance_index(t,-s,e)
    y=np.where((e==1)&(t<=60),1,np.where(t>60,0,np.nan)); k=~np.isnan(y)
    A=roc_auc_score(y[k].astype(int),s[k]) if len(set(y[k]))>=2 else np.nan
    sz=(s-s.mean())/(s.std() or 1)
    try:
        r=CoxPHFitter().fit(pd.DataFrame({"s":sz,"time":t,"event":e}),"time","event").summary.loc["s"]
        HR,p=float(r["exp(coef)"]),float(r["p"])
    except Exception: HR,p=np.nan,np.nan
    return C,A,HR,p

panels=json.load(open(f"{D}/featsel_panels.json"))
KIND={ "ours-20":"deployed","LASSO-Cox":"FS-method","Univariate-Cox":"FS-method","Random-Forest":"FS-method",
       "RFE":"FS-method","FBED":"FS-method","SES":"FS-method"}
long=[]
for name,panel in panels.items():
    use=[g for g in panel if g in tx.index and tx.loc[g,TR].nunique()>1]
    mdl=CGB(n_estimators=300,learning_rate=0.1,random_state=SEED).fit(feats(tx,TR,use),ytr)
    for cn,expr,samp,t,e,ep in COHORTS:
        C,A,HR,p=metrics(mdl.predict(feats(expr,samp,use)),t,e)
        long.append(dict(panel=name,kind=KIND.get(name,"published"),cohort=cn,endpoint=ep,
                         n=len(samp),events=int(np.sum(e)),C=round(C,3),AUC60=round(A,3),
                         HR_perSD=round(HR,2),p=p))
L=pd.DataFrame(long); L.to_csv(f"{D}/featsel_benchmark_full.tsv",sep="\t",index=False)

# summaries: mean over the 4 external cohorts, per metric
ext=L[L.cohort.isin(["METABRIC","SCAN-B","GSE42568","GSE20685"])]
summ=ext.groupby("panel").agg(kind=("kind","first"),
        meanC=("C","mean"),meanAUC=("AUC60","mean"),meanHR=("HR_perSD","mean"),
        nsig=("p",lambda s:int((s<0.05).sum())),maxp=("p","max")).reset_index()
summ=summ.sort_values("meanC",ascending=False)
for c in ["meanC","meanAUC","meanHR"]: summ[c]=summ[c].round(3)
summ.to_csv(f"{D}/featsel_benchmark_summary.tsv",sep="\t",index=False)

# wide per-metric tables
for metric,fn in [("C","featsel_benchmark_C.tsv"),("AUC60","featsel_benchmark_AUC.tsv"),
                  ("HR_perSD","featsel_benchmark_HR.tsv"),("p","featsel_benchmark_p.tsv")]:
    w=L.pivot(index="panel",columns="cohort",values=metric)
    w=w[["TCGA-unseen","METABRIC","SCAN-B","GSE42568","GSE20685"]]
    w.to_csv(f"{D}/{fn}",sep="\t")

pd.set_option("display.width",200)
print("=== mean over 4 EXTERNAL cohorts (nsig = #cohorts with p<0.05 of 4) ===")
print(summ.to_string(index=False))
print("\n=== AUC@60mo per cohort ===");   print(L.pivot(index="panel",columns="cohort",values="AUC60")[["TCGA-unseen","METABRIC","SCAN-B","GSE42568","GSE20685"]].round(3).to_string())
print("\n=== HR per SD per cohort ===");   print(L.pivot(index="panel",columns="cohort",values="HR_perSD")[["TCGA-unseen","METABRIC","SCAN-B","GSE42568","GSE20685"]].round(2).to_string())
print("\n=== Cox p per cohort ===");       print(L.pivot(index="panel",columns="cohort",values="p")[["TCGA-unseen","METABRIC","SCAN-B","GSE42568","GSE20685"]].applymap(lambda x:f"{x:.1e}").to_string())
print("\nsaved -> featsel_benchmark_full.tsv, _summary.tsv, _C/_AUC/_HR/_p.tsv")
