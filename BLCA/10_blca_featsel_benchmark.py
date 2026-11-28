"""TCGA-BLCA (bladder urothelial carcinoma) — derive ours-BLCA with the full Rep/BRCA
feature-selection pipeline and benchmark it against the manuscript's 6 feature-selection
methods and published bladder prognostic signatures, through the IDENTICAL pipeline
(CGB on within-cohort ranks, trained on TCGA-BLCA 80% train), validated on TCGA-unseen +
3 external cohorts (GSE13507, GSE31684, GSE32894). Endpoint OS, 24-mo landmark.
Rank by mean external C. FS methods: LASSO-Cox, univariate Cox, Random-Forest, RFE, FBED, SES.
Output: blca_featsel_benchmark.tsv, blca_featsel_summary.tsv, blca_featsel_panels.json
"""
import os, warnings, json, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import Ridge
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB, RandomSurvivalForest
from sksurv.linear_model import CoxnetSurvivalAnalysis
from scipy.stats import f as fdist, t as tdist

DIR=os.path.dirname(os.path.abspath(__file__))
LMK=24.0; SEED=42; TOPK=25; POOL_N=400; np.random.seed(SEED)
ALL_EXT=["GSE13507","GSE31684","GSE32894"]        # Kim(OS,n165) / Riester(OS,n93 MIBC) / Sjodahl(DSS,n224)
CLEAN_EXT=["GSE13507","GSE31684","GSE32894"]       # all 3 orientation-consistent
EXT_DIR=f"{DIR}/external_recovered"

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
    try:
        r=CoxPHFitter().fit(pd.DataFrame({"s":sz,"time":t,"event":e}),"time","event").summary.loc["s"]; HR,p=float(r["exp(coef)"]),float(r["p"])
    except Exception: HR,p=np.nan,np.nan
    return round(C,3),round(A,3),round(HR,2),p

# ---- TCGA-BLCA train (Xena RNA-seq + TCGA-CDR OS, seed-42 stratified 80/20) ----
XENA=f"{DIR}/tcga_blca_xena/TCGA_BLCA_HiSeqV2_expression.txt.gz"
CDR=f"{DIR}/tcga_blca_xena/TCGA_CDR_BLCA_survival.tsv"
cdr=pd.read_csv(CDR,sep="\t",low_memory=False)
cdr["time"]=pd.to_numeric(cdr["OS.time"],errors="coerce")/30.4375; cdr["event"]=pd.to_numeric(cdr["OS"],errors="coerce")
cdr=cdr.dropna(subset=["time","event"]); cdr=cdr[cdr["time"]>0]
surv=cdr.set_index("sample")[["time","event"]]
tx=pd.read_csv(XENA,sep="\t",index_col=0); tx=tx[~tx.index.duplicated(keep="first")]
tx=tx[[c for c in tx.columns if c.endswith("-01")]]
common=[s for s in tx.columns if s in surv.index]; tx=tx[common]; clin=surv.loc[common]
rng=np.random.default_rng(SEED); idx=np.array(common); ev=clin["event"].values.astype(int)
ip=np.where(ev==1)[0]; ineg=np.where(ev==0)[0]; rng.shuffle(ip); rng.shuffle(ineg)
ntr_p=int(0.8*len(ip)); ntr_n=int(0.8*len(ineg))
tri=np.concatenate([ip[:ntr_p],ineg[:ntr_n]]); tei=np.concatenate([ip[ntr_p:],ineg[ntr_n:]])
TR=sorted(idx[tri]); UN=sorted(idx[tei])
ttr=clin.loc[TR,"time"].values.astype(float); etr=clin.loc[TR,"event"].astype(int).values
ytr=Surv.from_arrays(etr.astype(bool),np.clip(ttr,1e-3,None))
print(f"[Xena] TCGA-BLCA total={len(common)} | train n={len(TR)} (events {int(etr.sum())})  unseen n={len(UN)} (events {int(clin.loc[UN,'event'].sum())})")

# ---- pre-screen pool via martingale-residual surrogate ----
var=tx[TR].var(axis=1).sort_values(ascending=False); pool0=list(var.head(1000).index)
Xz=tx.loc[pool0,TR].T.apply(pd.to_numeric,errors="coerce"); Xz=((Xz-Xz.mean())/Xz.std().replace(0,1.0)).fillna(0.0)
H0=np.zeros(len(ttr)); cum=0.0
for tt in np.sort(np.unique(ttr)):
    d=np.sum((ttr==tt)&(etr==1)); n=np.sum(ttr>=tt)
    if n>0 and d>0: cum+=d/n
    H0[ttr==tt]=cum
yres=etr-H0
corr=Xz[pool0].apply(lambda c: np.corrcoef(c.values,yres)[0,1]).abs().sort_values(ascending=False)
pool=list(corr.head(POOL_N).index); Zp=Xz[pool].values
print(f"pool: {len(pool)} genes")

# ---- 6 FS methods ----
def m_univariate():
    z={}
    for j,g in enumerate(pool):
        try: z[g]=abs(float(CoxPHFitter().fit(pd.DataFrame({"x":Zp[:,j],"time":ttr,"event":etr}),"time","event").summary.loc["x","z"]))
        except Exception: z[g]=0.0
    return list(pd.Series(z).sort_values(ascending=False).head(TOPK).index)
def m_lasso():
    m=CoxnetSurvivalAnalysis(l1_ratio=0.9,n_alphas=60,alpha_min_ratio=0.02,max_iter=40000).fit(Zp,ytr)
    nz=(np.abs(m.coef_)>1e-8).sum(0); j=int(np.argmin(np.abs(nz-TOPK)))
    return list(pd.Series(np.abs(m.coef_[:,j]),index=pool).sort_values(ascending=False).head(TOPK).index)
def m_rf():
    rf=RandomSurvivalForest(n_estimators=250,min_samples_leaf=10,max_features="sqrt",n_jobs=4,random_state=SEED).fit(Zp,ytr)
    base=rf.score(Zp,ytr); rng=np.random.default_rng(SEED); imp={}
    for i,g in enumerate(pool):
        Xp=Zp.copy(); Xp[:,i]=rng.permutation(Xp[:,i]); imp[g]=base-rf.score(Xp,ytr)
    return list(pd.Series(imp).sort_values(ascending=False).head(TOPK).index)
def m_rfe():
    idx=list(range(len(pool)))
    while len(idx)>TOPK:
        r=Ridge(alpha=1.0).fit(Zp[:,idx],yres); imp=np.abs(r.coef_); k=max(TOPK,int(len(idx)*0.9))
        keep=np.argsort(imp)[-k:]; idx=[idx[i] for i in sorted(keep)]
        if k==len(idx): idx=idx[:TOPK]; break
    return [pool[i] for i in idx][:TOPK]
def _pp(gj,sel):
    import numpy.linalg as la
    def rss(cols):
        if not cols: return float(np.sum((yres-yres.mean())**2))
        A=np.column_stack([np.ones(len(yres))]+[Zp[:,c] for c in cols]); b,_,_,_=la.lstsq(A,yres,rcond=None); return float(np.sum((yres-A@b)**2))
    r0=rss(sel); r1=rss(sel+[gj]); n=len(yres); p1=len(sel)+2
    if r1<=0 or r0<=r1: return 0.0
    return float(1-fdist.cdf(((r0-r1))/(r1/(n-p1)),1,n-p1))
def m_fbed(alpha=0.05,rounds=2):
    remaining=list(range(len(pool))); sel=[]
    for _ in range(rounds):
        added=False; drop=[gj for gj in remaining if _pp(gj,sel)>=alpha]
        while len(sel)<TOPK:
            cand=[(gj,_pp(gj,sel)) for gj in remaining if gj not in sel]; cand=[(gj,p) for gj,p in cand if p<alpha]
            if not cand: break
            sel.append(min(cand,key=lambda x:x[1])[0]); added=True
        remaining=[g for g in remaining if g not in drop]
        if not added or len(sel)>=TOPK: break
    ch=True
    while ch and sel:
        ch=False
        for gj in list(sel):
            if _pp(gj,[g for g in sel if g!=gj])>alpha: sel.remove(gj); ch=True; break
    for i in range(len(pool)):
        if len(sel)>=TOPK: break
        if i not in sel: sel.append(i)
    return [pool[i] for i in sel[:TOPK]]
def m_ses(alpha=0.05):
    def pcp(a,b,given):
        import numpy.linalg as la
        if given.shape[1]==0: r=np.corrcoef(a,b)[0,1]
        else:
            A=np.column_stack([np.ones(len(a)),given]); ra=a-A@la.lstsq(A,a,rcond=None)[0]; rb=b-A@la.lstsq(A,b,rcond=None)[0]; r=np.corrcoef(ra,rb)[0,1]
        n=len(a); k=given.shape[1]; dof=n-k-2
        if dof<=0 or abs(r)>=1: return 0.0
        return float(2*(1-tdist.cdf(abs(r*np.sqrt(dof/(1-r*r))),dof)))
    order=list(np.argsort(corr[pool].values)[::-1]); sel=[]
    for gj in order:
        if len(sel)>=TOPK: break
        if not any(pcp(Zp[:,gj],yres,Zp[:,[s]])>alpha for s in sel): sel.append(gj)
    for gj in order:
        if len(sel)>=TOPK: break
        if gj not in sel: sel.append(gj)
    return [pool[i] for i in sel[:TOPK]]

print("selecting FS panels ...")
FS={}
for name,fn in [("LASSO-Cox",m_lasso),("Univariate-Cox",m_univariate),("Random-Forest",m_rf),("RFE",m_rfe),("FBED",m_fbed),("SES",m_ses)]:
    try: FS[name]=fn(); print(f"  {name}: {FS[name][:5]}...")
    except Exception as ex: print(f"  {name} FAILED: {ex}"); FS[name]=[]

# ---- published bladder-cancer prognostic signatures (expression axes, named gene sets) ----
GOLD={
 # basal-squamous markers (Damrauer/Choi/TCGA) -- worse prognosis
 "Basal-Squamous":['KRT5','KRT6A','KRT6B','KRT6C','KRT14','KRT1','DSG3','CD44','COL17A1','PI3','TGM1','GSDMC','TP63','SERPINB3','SERPINB4'],
 # luminal / urothelial-differentiation markers (TCGA) -- better prognosis
 "Luminal":['GATA3','FOXA1','PPARG','UPK1A','UPK1B','UPK2','UPK3A','KRT20','ERBB2','ERBB3','XBP1','CYP2J2','FGFR3'],
 # cell-cycle progression / proliferation (Cuzick CCP) -- worse prognosis
 "CCP-Proliferation":['FOXM1','CDK1','CCNB1','CCNB2','BUB1B','AURKA','BIRC5','TOP2A','MKI67','RRM2','TYMS','CDC20','UBE2C','PLK1','CENPF'],
 # EMT / stromal infiltration (Choi 2014) -- worse prognosis
 "EMT-Stroma":['ZEB1','ZEB2','VIM','SNAI2','TWIST1','FN1','CDH2','FBN1','PDGFRB','SPARC','COL1A1','COL3A1'],
 # cytotoxic / T-cell-inflamed -- context-favorable
 "Immune-Cytotoxic":['CD8A','GZMA','GZMB','PRF1','IFNG','CXCL9','CXCL10','TBX21','NKG7','CD3D'],
}
OURS={"ours-BLCA":pd.read_csv(f"{DIR}/discovery_ours/final_panel.tsv",sep="\t").gene.tolist()}
KIND={**{k:"deployed" for k in OURS},**{k:"FS-method" for k in FS},**{k:"published" for k in GOLD}}
ALL={**OURS,**FS,**GOLD}
json.dump(ALL,open(f"{DIR}/blca_featsel_panels.json","w"),indent=1)

# ---- cohorts ----
COH=[("TCGA-unseen",tx,UN,clin.loc[UN,"time"].values,clin.loc[UN,"event"].astype(int).values)]
for coh in ALL_EXT:
    ef=f"{EXT_DIR}/{coh}/expr_symbol.tsv"
    if not os.path.exists(ef): print(f"  [skip] {coh}: expression missing"); continue
    ge=pd.read_csv(ef,sep="\t",index_col=0); ge=ge[~ge.index.duplicated(keep="first")]
    cl=pd.read_csv(f"{EXT_DIR}/{coh}/clinical_os.tsv",sep="\t",index_col=0); ge.columns=ge.columns.astype(str); cl.index=cl.index.astype(str)
    ss=[x for x in cl.index if x in ge.columns]
    COH.append((coh,ge,ss,cl.loc[ss,"time"].values,cl.loc[ss,"event"].astype(int).values))
CLEAN_EXT=[c for c in CLEAN_EXT if any(x[0]==c for x in COH)]

print("\ntraining+validating each panel ...")
long=[]
for name,panel in ALL.items():
    if not panel: continue
    use=[g for g in panel if g in tx.index and tx.loc[g,TR].nunique()>1]
    mdl=CGB(n_estimators=300,learning_rate=0.1,random_state=SEED).fit(feats(tx,TR,use),ytr)
    for cn,expr,ss,t,e in COH:
        C,A,HR,p=metrics(mdl.predict(feats(expr,ss,use)),t,e)
        long.append(dict(panel=name,kind=KIND[name],cohort=cn,n=len(ss),events=int(np.sum(e)),n_genes=len(use),C=C,AUC24=A,HR_perSD=HR,p=p))
L=pd.DataFrame(long); L.to_csv(f"{DIR}/blca_featsel_benchmark.tsv",sep="\t",index=False)

rank_cohorts=CLEAN_EXT if CLEAN_EXT else ["TCGA-unseen"]
clean=L[L.cohort.isin(rank_cohorts)]
summ=clean.groupby("panel").agg(kind=("kind","first"),n_genes=("n_genes","first"),
        meanC=("C","mean"),meanAUC=("AUC24","mean"),meanHR=("HR_perSD","mean"),
        nsig=("p",lambda s:int((s<0.05).sum()))).reset_index().sort_values("meanC",ascending=False)
for c in ["meanC","meanAUC","meanHR"]: summ[c]=summ[c].round(3)
summ.to_csv(f"{DIR}/blca_featsel_summary.tsv",sep="\t",index=False)
pd.set_option("display.width",200)
print(f"\n=== RANK by mean external C over {rank_cohorts} ===")
print(summ.to_string(index=False))
print("\n=== C-index per cohort ===")
avail=[c[0] for c in COH]
print(L.pivot(index="panel",columns="cohort",values="C")[avail].to_string())
print("\nsaved -> blca_featsel_benchmark.tsv, blca_featsel_summary.tsv, blca_featsel_panels.json")
