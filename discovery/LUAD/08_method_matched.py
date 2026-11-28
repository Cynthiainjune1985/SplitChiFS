"""LUAD method-matched: OUR genes vs published lung signatures under gene-set-
agnostic scoring methods (NOT our CGB). Mirrors the BRCA/MESO method-matched test.
Methods: mean_z, cox_weighted (Cox-coef linear, ~ how Chen/Lau risk scores are built),
pc1, centroid_corr. Training-dependent methods fit on TCGA-LUAD 80% train.
Cohorts: TCGA-unseen, GSE68465, GSE30219 (OS). mean ext = mean(GSE68465, GSE30219).
Output: luad_method_matched.tsv
"""
import os, warnings
import numpy as np, pandas as pd
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
warnings.filterwarnings("ignore")
DIR=os.path.dirname(os.path.abspath(__file__)); EXT=f"{os.path.dirname(os.path.abspath(__file__))}/external_data"; LMK=36.0
PANELS={
 "ours-23": pd.read_csv(f"{DIR}/final_panel.tsv",sep="\t").gene.tolist(),
 "Chen-5": ['DUSP6','MMD','STAT1','ERBB3','LCK'],
 "Lau-3": ['STX1A','HIF1A','CCR7'],
 "MKI67-only": ['MKI67'],
}
clin=pd.read_csv(f"{DIR}/blca_clinical.tsv",sep="\t",index_col=0); sp=pd.read_csv(f"{DIR}/split_ids.tsv",sep="\t")
TR=[s for s in sp[sp.split=="train"].case_submitter_id if s in clin.index]; TE=[s for s in sp[sp.split=="unseen"].case_submitter_id if s in clin.index]
tx=pd.read_csv(f"{DIR}/blca_log2tpm.tsv",sep="\t"); tx=tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name"); tcga=tx[[c for c in tx.columns if c in clin.index]]
ttr,etr=clin.loc[TR,"time"].values.astype(float),clin.loc[TR,"event"].astype(int).values
def load_geo(n):
    e=pd.read_csv(f"{EXT}/{n}/expr_symbol.tsv",sep="\t",index_col=0); c=pd.read_csv(f"{EXT}/{n}/clinical_os.tsv",sep="\t",index_col=0); ids=[s for s in c.index if s in e.columns]; return e,c.loc[ids],ids
g68,g68c,g68i=load_geo("GSE68465"); g30,g30c,g30i=load_geo("GSE30219")
COH=[("TCGA_unseen",tcga,TE,clin.loc[TE,"time"].values.astype(float),clin.loc[TE,"event"].astype(int).values),
     ("GSE68465",g68,g68i,g68c.time.values.astype(float),g68c.event.astype(int).values),
     ("GSE30219",g30,g30i,g30c.time.values.astype(float),g30c.event.astype(int).values)]
def zmat(E,samples,genes):
    av=set(E.index); cols=[]
    for g in genes:
        if g in av:
            v=pd.to_numeric(E.loc[g,samples],errors="coerce").astype(float).values; mu,sd=np.nanmean(v),np.nanstd(v); z=(v-mu)/(sd if sd>0 else 1.0); z[np.isnan(z)]=0.0
        else: z=np.zeros(len(samples))
        cols.append(z)
    return np.column_stack(cols), np.array([g in av for g in genes])
def lm(t,e,T): y=np.full(len(t),np.nan); y=np.where((e==1)&(t<=T),1,y); y=np.where(t>T,0,y); return y
def C_only(s,t,e): return concordance_index(t,-s,e) if np.std(s)>0 else np.nan
# methods
def mean_z(E,samples,genes,fit=None): Z,p=zmat(E,samples,genes); return Z[:,p].mean(1) if p.any() else np.zeros(len(samples))
def fit_cox(genes):
    Z,p=zmat(tcga,TR,genes); w=np.zeros(len(genes))
    for j in range(len(genes)):
        if not p[j]: continue
        try: w[j]=CoxPHFitter().fit(pd.DataFrame({"z":Z[:,j],"time":ttr,"event":etr}),"time","event").summary.loc["z","coef"]
        except Exception: w[j]=0.0
    return w
def cox_w(E,samples,genes,fit): Z,p=zmat(E,samples,genes); w=fit.copy(); w[~p]=0; return Z@w
def fit_pc1(genes):
    Z,p=zmat(tcga,TR,genes); idx=np.where(p)[0]
    if len(idx)<2: return None
    Zc=Z[:,idx]-Z[:,idx].mean(0); U,S,Vt=np.linalg.svd(Zc,full_matrices=False); v=Vt[0]; sc=Zc@v
    try:
        if CoxPHFitter().fit(pd.DataFrame({"s":(sc-sc.mean())/(sc.std() or 1),"time":ttr,"event":etr}),"time","event").summary.loc["s","coef"]<0: v=-v
    except Exception: pass
    return (idx,v)
def pc1(E,samples,genes,fit):
    if fit is None: return np.zeros(len(samples))
    idx,v=fit; Z,p=zmat(E,samples,genes); vv=v.copy(); vv[~p[idx]]=0; return Z[:,idx]@vv
def fit_cen(genes):
    Z,p=zmat(tcga,TR,genes); idx=np.where(p)[0]
    if len(idx)<2: return None
    y=lm(ttr,etr,LMK); poor=(y==1)
    if poor.sum()<3: poor=etr==1
    return (idx,Z[poor][:,idx].mean(0))
def cen(E,samples,genes,fit):
    if fit is None: return np.zeros(len(samples))
    idx,templ=fit; Z,p=zmat(E,samples,genes); M=Z[:,idx]; cols=p[idx]; out=np.zeros(M.shape[0])
    for i in range(M.shape[0]):
        a=M[i,cols]; b=templ[cols]
        out[i]=np.corrcoef(a,b)[0,1] if cols.sum()>=2 and a.std()>0 and b.std()>0 else 0.0
    return out
METHODS={"mean_z":(None,mean_z),"cox_weighted":(fit_cox,cox_w),"pc1":(fit_pc1,pc1),"centroid_corr":(fit_cen,cen)}
rows=[]
for m,(fitfn,scorefn) in METHODS.items():
    for pn,genes in PANELS.items():
        fit=fitfn(genes) if fitfn else None
        for cn,E,ids,t,e in COH:
            rows.append(dict(method=m,panel=pn,cohort=cn,C=round(C_only(scorefn(E,ids,genes,fit),t,e),3)))
out=pd.DataFrame(rows); out.to_csv(f"{DIR}/luad_method_matched.tsv",sep="\t",index=False)
ext=["GSE68465","GSE30219"]
print("LUAD method-matched -- mean ext C (GSE68465,GSE30219) by METHOD x PANEL:")
for m in METHODS:
    piv=out[(out.method==m)&out.cohort.isin(ext)].pivot_table(index="panel",values="C",aggfunc="mean").sort_values("C",ascending=False)
    print(f"\n--- {m} ---")
    for p,r in piv.iterrows(): print(f"   {p:<12} {r['C']:.3f}{'  <== OURS' if p=='ours-23' else ''}")
print("\nsaved -> luad_method_matched.tsv")
