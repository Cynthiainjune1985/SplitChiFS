"""STEP 6 (LUAD) -- external validation on GEO lung-adeno cohorts.
  GSE68465 (Director's Challenge, Affy GPL96, OS: vital_status + months_to_last_contact_or_death)
  GSE30219 (Affy GPL570, ADC subset, OS: status + follow-up time months)
  GSE31210 (Affy GPL570, OS: death + days before death/censor; drop 'exclude for prognosis')
Frozen LUAD CGB panel trained on TCGA-LUAD 80% train (within-cohort rank), scored
on each cohort (gene-symbol match). Reports C/AUC36/HR. Processed matrices saved
under data/tcga_luad/external/.
"""
import os, gzip, warnings
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
warnings.filterwarnings("ignore")
DIR=os.path.dirname(os.path.abspath(__file__)); GEO="/tmp/geo"; OUTX=f"{os.path.dirname(os.path.abspath(__file__))}/external_data"; LMK=36.0
def parse_matrix(p):
    gsm=None; ch=[]; tab=[]; intab=False
    for ln in gzip.open(p,"rt"):
        if ln.startswith("!Sample_geo_accession"): gsm=[x.strip().strip('"') for x in ln.rstrip().split("\t")[1:]]
        elif ln.startswith("!Sample_characteristics_ch1"): ch.append([x.strip().strip('"') for x in ln.rstrip().split("\t")[1:]])
        elif ln.startswith("!series_matrix_table_begin"): intab=True; continue
        elif ln.startswith("!series_matrix_table_end"): intab=False; continue
        elif intab: tab.append(ln.rstrip("\n"))
    cols=[c.strip().strip('"') for c in tab[0].split("\t")]
    df=pd.DataFrame([r.split("\t") for r in tab[1:] if r and not r.startswith("!")],columns=cols).set_index(cols[0])
    df.index=[i.strip().strip('"') for i in df.index]; df=df.apply(pd.to_numeric,errors="coerce"); return df,ch,gsm
def cval(ch,gsm,key):
    for row in ch:
        if row and any(v.lower().startswith(key.lower()) for v in row if v):
            return dict(zip(gsm,[v.split(":",1)[1].strip() if ":" in v else "" for v in row]))
    return None
def collapse(df,p2s):
    df=df[df.index.isin(p2s)]; sym=pd.Series([p2s[p] for p in df.index],index=df.index)
    order=df.var(axis=1).sort_values(ascending=False).index; seen=set(); keep=[]
    for p in order:
        if sym[p] not in seen: seen.add(sym[p]); keep.append(p)
    out=df.loc[keep].copy(); out.index=[sym[p] for p in keep]; return out
def annot_map(gz):
    rows=[]; header=None
    for ln in gzip.open(gz,"rt"):
        if header is None:
            if ln.startswith("ID\t"): header=ln.rstrip("\n").split("\t"); idi=header.index("ID"); syi=header.index("Gene symbol")
            continue
        if ln[0] in "!^#": continue
        p=ln.rstrip("\n").split("\t")
        if len(p)>syi: rows.append((p[idi],p[syi]))
    return {p:s for p,s in rows if s and s!="---"}
def sf(x):
    try: return float(x)
    except Exception: return np.nan
GPL96=annot_map(f"{GEO}/GPL96.annot.gz"); GPL570=annot_map(f"{GEO}/GPL570.annot.gz")

def build_68465():
    df,ch,gsm=parse_matrix(f"{GEO}/luad_GSE68465.txt.gz"); ex=collapse(df,GPL96)
    vs=cval(ch,gsm,"vital_status"); tt=cval(ch,gsm,"months_to_last_contact_or_death")
    e=[1.0 if (vs[g] or "").lower()=="dead" else (0.0 if vs[g] else np.nan) for g in gsm]
    t=[sf(tt[g]) for g in gsm]
    return ex, pd.DataFrame({"time":t,"event":e},index=gsm).dropna()
def build_30219():
    df,ch,gsm=parse_matrix(f"{GEO}/luad_GSE30219.txt.gz"); ex=collapse(df,GPL570)
    st=cval(ch,gsm,"status"); fu=cval(ch,gsm,"follow-up time"); hist=cval(ch,gsm,"histology")
    keep=[g for g in gsm if hist and (hist[g] or "").upper().startswith("ADC")]
    e=[1.0 if "dead" in (st[g] or "").lower() else (0.0 if st[g] else np.nan) for g in gsm]
    t=[sf(fu[g]) for g in gsm]
    cl=pd.DataFrame({"time":t,"event":e},index=gsm).loc[keep].dropna(); return ex,cl
def build_31210():
    df,ch,gsm=parse_matrix(f"{GEO}/luad_GSE31210.txt.gz"); ex=collapse(df,GPL570)
    dth=cval(ch,gsm,"death"); dd=cval(ch,gsm,"days before death")
    exc=cval(ch,gsm,"exclude")
    e=[1.0 if (dth[g] or "").lower()=="dead" else (0.0 if dth[g] else np.nan) for g in gsm]
    t=[sf(dd[g])/30.4375 for g in gsm]
    cl=pd.DataFrame({"time":t,"event":e},index=gsm)
    if exc:  # drop samples flagged to exclude from prognosis analysis
        keep=[g for g in gsm if (exc.get(g,"") or "").strip().lower() in ("","no","false","0")]
        cl=cl.loc[keep]
    cl=cl.dropna(); return ex,cl
EXTS={}
for nm,b in [("GSE68465",build_68465),("GSE30219",build_30219)]:
    ex,cl=b(); cl=cl[cl.time>0]; common=[s for s in cl.index if s in ex.columns]; cl=cl.loc[common]; ex=ex[common]
    os.makedirs(f"{OUTX}/{nm}",exist_ok=True); ex.to_csv(f"{OUTX}/{nm}/expr_symbol.tsv",sep="\t"); cl.to_csv(f"{OUTX}/{nm}/clinical_os.tsv",sep="\t",index_label="sample")
    EXTS[nm]=(ex,cl); print(f"{nm}: genes={ex.shape[0]} n={len(common)} events={int(cl.event.sum())}")

clin=pd.read_csv(f"{DIR}/blca_clinical.tsv",sep="\t",index_col=0); sp=pd.read_csv(f"{DIR}/split_ids.tsv",sep="\t")
TR=[s for s in sp[sp.split=="train"].case_submitter_id if s in clin.index]
panel=pd.read_csv(f"{DIR}/final_panel.tsv",sep="\t").gene.tolist()
tx=pd.read_csv(f"{DIR}/blca_log2tpm.tsv",sep="\t"); tx=tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name"); tcga=tx[[c for c in tx.columns if c in clin.index]]
def rank_vec(v):
    v=np.asarray(v,float); o=np.full(len(v),0.5); k=~np.isnan(v)
    if k.sum()<3: return o
    o[k]=(pd.Series(v[k]).rank(method="average").values-1)/(k.sum()-1); return o
def feats(E,s,g):
    av=set(E.index); return np.column_stack([rank_vec(pd.to_numeric(E.loc[x,s],errors="coerce").astype(float).values) if x in av else np.full(len(s),0.5) for x in g])
def lm(t,e,T): y=np.full(len(t),np.nan); y=np.where((e==1)&(t<=T),1,y); y=np.where(t>T,0,y); return y
use=[g for g in panel if g in tcga.index and len(set(tcga.loc[g,TR]))>1]
mdl=CGB(n_estimators=300,learning_rate=0.1,random_state=42).fit(feats(tcga,TR,use),Surv.from_arrays(clin.loc[TR,"event"].astype(bool).values,clin.loc[TR,"time"].values.astype(float)))
rows=[]
for nm,(E,cl) in EXTS.items():
    samp=list(cl.index); s=mdl.predict(feats(E,samp,use)); t=cl.time.values.astype(float); e=cl.event.astype(int).values
    C=concordance_index(t,-s,e); sz=(s-s.mean())/(s.std() or 1); rc=CoxPHFitter().fit(pd.DataFrame({"s":sz,"time":t,"event":e}),"time","event").summary.loc["s"]
    y=lm(t,e,LMK); k=~np.isnan(y); A=roc_auc_score(y[k].astype(int),s[k]) if len(set(y[~np.isnan(y)]))>=2 else np.nan
    rows.append(dict(cohort=nm,n=len(samp),events=int(e.sum()),genes_missing=len([g for g in use if g not in set(E.index)]),C=round(C,3),AUC36=round(A,3),HR_perSD=round(float(rc["exp(coef)"]),2),HR_p=float(rc["p"])))
out=pd.DataFrame(rows); out.to_csv(f"{DIR}/external_metrics.tsv",sep="\t",index=False)
print("\n=== TCGA-LUAD panel -- EXTERNAL validation ==="); print(out.to_string(index=False))
print("\nsaved -> external_metrics.tsv")
