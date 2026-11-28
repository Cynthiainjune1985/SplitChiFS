import os, warnings
import numpy as np, pandas as pd
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
warnings.filterwarnings("ignore")
DIR=os.path.dirname(os.path.abspath(__file__))
EXT=os.path.join(DIR, "external_data"); LMK=24; COHORTS=[('GSE71729', 'Agilent'), ('PACA_AU', 'RNAseq'), ('GSE62452', 'Affy')]; ALIAS={'CTSL2': 'CTSV', 'ANXA8L2': 'ANXA8L1', 'ATAD4': 'PRR15L', 'A2BP1': 'RBFOX1'}; SIGS={'Moffitt-Basal25': ['VGLL1', 'UCA1', 'S100A2', 'LY6D', 'SPRR3', 'SPRR1B', 'LEMD1', 'KRT15', 'CTSL2', 'DHRS9', 'AREG', 'CST6', 'SERPINB3', 'KRT6C', 'KRT6A', 'SERPINB4', 'FAM83A', 'SCEL', 'FGFBP1', 'KRT7', 'KRT17', 'GPR87', 'TNS4', 'SLC2A1', 'ANXA8L2'], 'Moffitt-Classical25': ['BTNL8', 'FAM3D', 'ATAD4', 'AGR3', 'CTSE', 'LYZ', 'TFF2', 'TFF1', 'ANXA10', 'LGALS4', 'PLA2G10', 'CEACAM6', 'VSIG2', 'TSPAN8', 'ST6GALNAC1', 'AGR2', 'TFF3', 'CYP3A7', 'MYO1A', 'CLRN3', 'KRT20', 'CDH17', 'SPINK4', 'REG4'], 'Yang-Ferr3': ['ALOX5', 'ALOX12', 'CISD1']}; COMPARE=['ours', 'Moffitt-Basal25', 'Moffitt-Classical25']; OUTPREFIX="paad"
SIGS={"ours":pd.read_csv(f"{DIR}/final_panel.tsv",sep="\t")["gene"].tolist(),**SIGS}
clin=pd.read_csv(f"{DIR}/blca_clinical.tsv",sep="\t",index_col=0)
sp=pd.read_csv(f"{DIR}/split_ids.tsv",sep="\t")
TR=[s for s in sp[sp.split=="train"].case_submitter_id if s in clin.index]
ttr=clin.loc[TR,"time"].values.astype(float); etr=clin.loc[TR,"event"].astype(int).values
tx=pd.read_csv(f"{DIR}/blca_log2tpm.tsv",sep="\t"); tx=tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tcga=tx[[c for c in tx.columns if c in clin.index]]
def resolve(M,g):
    if g in M.index: return g
    a=ALIAS.get(g); return a if (a and a in M.index) else None
topvar=tcga.loc[:,TR].var(axis=1).nlargest(1000).index
def ucox(g):
    v=pd.to_numeric(tcga.loc[g,TR],errors="coerce").astype(float).values
    if np.nanstd(v)==0: return 0.0
    z=(v-np.nanmean(v))/np.nanstd(v)
    try: return abs(CoxPHFitter().fit(pd.DataFrame({"z":z,"time":ttr,"event":etr}),"time","event").summary.loc["z","coef"])
    except Exception: return 0.0
NP=len(SIGS["ours"])
SIGS["naive"]=list(pd.Series({g:ucox(g) for g in topvar}).nlargest(NP).index)
rng=np.random.default_rng(42); SIGS["random"]=list(rng.choice(list(tcga.index),NP,replace=False))
EXTD={}
for n,_p in COHORTS:
    E=pd.read_csv(f"{EXT}/{n}/expr_symbol.tsv",sep="\t",index_col=0); E.columns=E.columns.astype(str)
    c=pd.read_csv(f"{EXT}/{n}/clinical_os.tsv",sep="\t",index_col=0); c.index=c.index.astype(str)
    c=c.dropna(subset=["time","event"]); ids=[s for s in c.index if s in E.columns]
    EXTD[n]=(E,ids,c.loc[ids,"time"].values.astype(float),c.loc[ids,"event"].astype(int).values)
def rank_vec(v):
    v=np.asarray(v,float); o=np.full(len(v),0.5); k=~np.isnan(v)
    if k.sum()<3: return o
    o[k]=(pd.Series(v[k]).rank(method="average").values-1)/(k.sum()-1); return o
def feats(M,cols,g):
    out=[]
    for x in g:
        r=resolve(M,x); out.append(rank_vec(pd.to_numeric(M.loc[r,cols],errors="coerce").astype(float).values) if r else np.full(len(cols),0.5))
    return np.column_stack(out)
def C_of(s,t,e): return concordance_index(t,-s,e) if np.std(s)>0 else np.nan
COH=[n for n,_ in COHORTS]
def cgb(g):
    u=[x for x in g if resolve(tcga,x) and len(set(tcga.loc[resolve(tcga,x),TR]))>1]
    if not u: return None,[]
    return CGB(n_estimators=300,learning_rate=0.1,random_state=42).fit(feats(tcga,TR,u),Surv.from_arrays(etr.astype(bool),ttr)),u
rows=[]
for pn,g in SIGS.items():
    m,u=cgb(g); r=dict(panel=pn,n_genes=len(g),n_in_tcga=len(u)); cs=[]
    for n in COH:
        E,ids,t,e=EXTD[n]; c=C_of(m.predict(feats(E,ids,u)),t,e) if m else np.nan; r[f"C_{n}"]=round(c,3); cs.append(c)
    r["mean_C"]=round(np.nanmean(cs),3); rows.append(r)
d1=pd.DataFrame(rows).sort_values("mean_C",ascending=False); d1.to_csv(f"{DIR}/{OUTPREFIX}_signature_benchmark.tsv",sep="\t",index=False)
pd.set_option("display.width",240,"display.max_columns",30)
print("=== Direction 1: their genes -> OUR CGB (external C) ==="); print(d1.to_string(index=False))
def zmat(M,cols,g):
    out=[];pres=[]
    for x in g:
        r=resolve(M,x)
        if r:
            v=pd.to_numeric(M.loc[r,cols],errors="coerce").astype(float).values; mu,sd=np.nanmean(v),np.nanstd(v); z=(v-mu)/(sd if sd>0 else 1); z[np.isnan(z)]=0; pres.append(True)
        else: z=np.zeros(len(cols)); pres.append(False)
        out.append(z)
    return np.column_stack(out),np.array(pres)
def mean_z(E,ids,g,fit): Z,p=zmat(E,ids,g); return Z[:,p].mean(1) if p.any() else np.zeros(len(ids))
def fit_cox(g):
    Z,p=zmat(tcga,TR,g); w=np.zeros(len(g))
    for j in range(len(g)):
        if p[j]:
            try: w[j]=CoxPHFitter().fit(pd.DataFrame({"z":Z[:,j],"time":ttr,"event":etr}),"time","event").summary.loc["z","coef"]
            except Exception: pass
    return w
def cox_w(E,ids,g,fit): Z,p=zmat(E,ids,g); w=fit.copy(); w[~p]=0; return Z@w
def fit_pc1(g):
    Z,p=zmat(tcga,TR,g); idx=np.where(p)[0]
    if len(idx)<2: return None
    Zc=Z[:,idx]-Z[:,idx].mean(0); _,_,Vt=np.linalg.svd(Zc,full_matrices=False); v=Vt[0]; sc=Zc@v
    try:
        if CoxPHFitter().fit(pd.DataFrame({"s":(sc-sc.mean())/(sc.std() or 1),"time":ttr,"event":etr}),"time","event").summary.loc["s","coef"]<0: v=-v
    except Exception: pass
    return (idx,v)
def pc1(E,ids,g,fit):
    if fit is None: return np.zeros(len(ids))
    idx,v=fit; Z,p=zmat(E,ids,g); vv=v.copy(); vv[~p[idx]]=0; return Z[:,idx]@vv
def fit_cen(g):
    Z,p=zmat(tcga,TR,g); idx=np.where(p)[0]
    if len(idx)<2: return None
    y=np.where((etr==1)&(ttr<=LMK),1,np.where(ttr>LMK,0,np.nan)); poor=(y==1)
    if poor.sum()<3: poor=etr==1
    return (idx,Z[poor][:,idx].mean(0))
def cen(E,ids,g,fit):
    if fit is None: return np.zeros(len(ids))
    idx,tp=fit; Z,p=zmat(E,ids,g); M=Z[:,idx]; cols=p[idx]; o=np.zeros(M.shape[0])
    for i in range(M.shape[0]):
        a=M[i,cols]; b=tp[cols]; o[i]=np.corrcoef(a,b)[0,1] if cols.sum()>=2 and a.std()>0 and b.std()>0 else 0.0
    return o
METHODS={"mean_z":(None,mean_z),"cox_weighted":(fit_cox,cox_w),"pc1":(fit_pc1,pc1),"centroid_corr":(fit_cen,cen)}
mrows=[]
for m,(ff,sf) in METHODS.items():
    for pn in COMPARE:
        g=SIGS[pn]; fit=ff(g) if ff else None; r=dict(method=m,panel=pn); cs=[]
        for n in COH:
            E,ids,t,e=EXTD[n]; c=C_of(sf(E,ids,g,fit),t,e); r[f"C_{n}"]=round(c,3); cs.append(c)
        r["mean_C"]=round(np.nanmean(cs),3); mrows.append(r)
d2=pd.DataFrame(mrows); d2.to_csv(f"{DIR}/{OUTPREFIX}_method_matched.tsv",sep="\t",index=False)
print("\n=== Direction 2: OUR genes vs published under their scoring methods (mean external C) ===")
for m in METHODS:
    sub=d2[d2.method==m].sort_values("mean_C",ascending=False)
    print(f"--- {m} ---")
    for _,r in sub.iterrows():
        detail="  ".join("%s=%s"%(n,r["C_"+n]) for n in COH)
        print("   %-18s mean=%s  (%s)%s"%(r.panel,r.mean_C,detail,"  <==OURS" if r.panel=="ours" else ""))
print(f"\nsaved -> {OUTPREFIX}_signature_benchmark.tsv, {OUTPREFIX}_method_matched.tsv")