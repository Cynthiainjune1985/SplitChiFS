"""DLBCL (non-Hodgkin lymphoma) — BRCA-style benchmark. Train on GSE181063 (n~1040 DLBCL,
80/20 seed 42), validate on 4 external cohorts (GSE10846, GSE87371, GSE32918, TCGA-DLBC).
Benchmark the manuscript's 6 feature-selection methods + published DLBCL prognostic signatures,
all through the identical CGB-on-within-cohort-rank pipeline. Endpoint OS, 60-mo landmark.
Rank by mean external C; report C / AUC24 / HR-per-SD / p.
Output: laml_herold_benchmark.tsv, laml_herold_summary.tsv, laml_herold_panels.json
"""
import os, json, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import Ridge
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB, RandomSurvivalForest
from sksurv.linear_model import CoxnetSurvivalAnalysis
from scipy.stats import f as fdist, t as tdist

C="/UPSTREAM/MS/Rep/LAML/cache"; DIR="/UPSTREAM/MS/Rep/LAML"
LMK=24.0; SEED=42; TOPK=15; POOL_N=400; np.random.seed(SEED)
TRAIN="GSE37642-GPL96"; EXTNAMES=["TCGA-LAML","GSE37642-GPL570","GSE12417-GPL570","GSE12417-GPL96","GSE71014"]

def rank_vec(v):
    v=np.asarray(v,float); o=np.full(len(v),0.5); k=~np.isnan(v)
    if k.sum()<3: return o
    o[k]=(pd.Series(v[k]).rank(method="average").values-1)/(k.sum()-1); return o
def feats(E,s,g):
    av=set(E.index)
    return np.column_stack([rank_vec(pd.to_numeric(E.loc[x,s],errors="coerce").astype(float).values) if x in av else np.full(len(s),0.5) for x in g])
def metrics(s,t,e):
    t=np.asarray(t,float); e=np.asarray(e,int)
    C_=concordance_index(t,-s,e)
    y=np.where((e==1)&(t<=LMK),1,np.where(t>LMK,0,np.nan)); k=~np.isnan(y)
    A=roc_auc_score(y[k].astype(int),s[k]) if len(set(y[k]))>=2 else np.nan
    sz=(s-s.mean())/(s.std() or 1)
    try:
        r=CoxPHFitter().fit(pd.DataFrame({"s":sz,"time":t,"event":e}),"time","event").summary.loc["s"]; HR,p=float(r["exp(coef)"]),float(r["p"])
    except Exception: HR,p=np.nan,np.nan
    return round(C_,3),round(A,3),round(HR,2),p
def load(name):
    e=pd.read_csv(f"{C}/{name}_expr.tsv.gz",sep="\t",index_col=0); e=e[~e.index.duplicated(keep="first")]
    s=pd.read_csv(f"{C}/{name}_surv.tsv",sep="\t",index_col=0)
    ss=[x for x in s.index if x in e.columns]; return e,ss,s.loc[ss,"time"].values.astype(float),s.loc[ss,"event"].astype(int).values

# ---- train GSE181063 80/20 ----
tx,tsamp,tt,te=load(TRAIN)
rng=np.random.default_rng(SEED); idx=np.array(tsamp); ip=np.where(te==1)[0]; ineg=np.where(te==0)[0]
rng.shuffle(ip); rng.shuffle(ineg); ntp=int(0.8*len(ip)); ntn=int(0.8*len(ineg))
TR=sorted(idx[np.concatenate([ip[:ntp],ineg[:ntn]])]); UN=sorted(idx[np.concatenate([ip[ntp:],ineg[ntn:]])])
sdf=pd.DataFrame({"time":tt,"event":te},index=tsamp)
ttr=sdf.loc[TR,"time"].values; etr=sdf.loc[TR,"event"].values.astype(int)
ytr=Surv.from_arrays(etr.astype(bool),np.clip(ttr,1e-3,None))
print(f"{TRAIN} train n={len(TR)} (ev {int(etr.sum())})  held-out n={len(UN)} (ev {int(sdf.loc[UN,'event'].sum())})")

# ---- FS pre-screen pool ----
var=tx[TR].var(axis=1).sort_values(ascending=False); pool0=[g for g in var.head(1500).index]
Xz=tx.loc[pool0,TR].T.apply(pd.to_numeric,errors="coerce"); Xz=((Xz-Xz.mean())/Xz.std().replace(0,1.0)).fillna(0.0)
H0=np.zeros(len(ttr)); cum=0.0
for t0 in np.sort(np.unique(ttr)):
    d=np.sum((ttr==t0)&(etr==1)); n=np.sum(ttr>=t0)
    if n>0 and d>0: cum+=d/n
    H0[ttr==t0]=cum
yres=etr-H0
corr=Xz[pool0].apply(lambda c: np.corrcoef(c.values,yres)[0,1]).abs().fillna(0).sort_values(ascending=False)
pool=list(corr.head(POOL_N).index); Zp=Xz[pool].values
print(f"pool: {len(pool)} genes")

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
    rf=RandomSurvivalForest(n_estimators=250,min_samples_leaf=15,max_features="sqrt",n_jobs=4,random_state=SEED).fit(Zp,ytr)
    base=rf.score(Zp,ytr); rng2=np.random.default_rng(SEED); imp={}
    for i,g in enumerate(pool):
        Xp=Zp.copy(); Xp[:,i]=rng2.permutation(Xp[:,i]); imp[g]=base-rf.score(Xp,ytr)
    return list(pd.Series(imp).sort_values(ascending=False).head(TOPK).index)
def m_rfe():
    ix=list(range(len(pool)))
    while len(ix)>TOPK:
        r=Ridge(alpha=1.0).fit(Zp[:,ix],yres); imp=np.abs(r.coef_); k=max(TOPK,int(len(ix)*0.9))
        keep=np.argsort(imp)[-k:]; ix=[ix[i] for i in sorted(keep)]
        if k==len(ix): ix=ix[:TOPK]; break
    return [pool[i] for i in ix][:TOPK]
def _pp(gj,sel):
    import numpy.linalg as la
    def rss(cols):
        if not cols: return float(np.sum((yres-yres.mean())**2))
        A=np.column_stack([np.ones(len(yres))]+[Zp[:,c] for c in cols]); b,_,_,_=la.lstsq(A,yres,rcond=None); return float(np.sum((yres-A@b)**2))
    r0=rss(sel); r1=rss(sel+[gj]); n=len(yres); p1=len(sel)+2
    if r1<=0 or r0<=r1 or n-p1<=0: return 0.0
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
    try: FS[name]=fn(); print(f"  {name}: {FS[name][:6]}...")
    except Exception as ex: print(f"  {name} FAILED: {ex}"); FS[name]=[]

# ---- OURS: the full Rep/BRCA feature-selection pipeline (discovery_ours/) ----
# 01 tertile matrix -> 02 four-split epistatic chi2 -> 03 100x bootstrap-stability -> 04 LASSO distill.
# Run once via discovery_ours/{01..04}; the final panel is loaded here.
OURS_FROM_PIPELINE=f"{DIR}/discovery_herold/final_panel.tsv"

def m_ours_legacy():
    from scipy.stats import chi2_contingency
    g1000=list(tx[TR].var(axis=1).sort_values(ascending=False).head(1000).index)
    Xg=tx.loc[g1000,TR].T.apply(pd.to_numeric,errors="coerce")           # samples x genes (train)
    ter=Xg.apply(lambda c: pd.qcut(c.rank(method="first"),3,labels=[0,1,2]).astype(int))  # train tertiles
    y=np.where((etr==1)&(ttr<=LMK),1,np.where(ttr>LMK,0,np.nan))          # landmark phenotype
    kk=~np.isnan(y); yv=y[kk].astype(int); T=ter.values[kk]
    rng2=np.random.default_rng(SEED); folds=[[] for _ in range(4)]
    order=rng2.permutation(np.where(kk)[0].shape[0])
    for i,pos in enumerate(order): folds[i%4].append(pos)
    topsets=[]
    for f in folds:
        f=np.array(f); yy=yv[f]; chi=[]
        for j in range(T.shape[1]):
            tab=pd.crosstab(T[f,j],yy)
            try: chi.append(chi2_contingency(tab)[0] if tab.shape[0]>1 and tab.shape[1]>1 else 0.0)
            except Exception: chi.append(0.0)
        topsets.append(set(np.array(g1000)[np.argsort(chi)[::-1][:200]]))
    from collections import Counter
    cnt=Counter(g for s in topsets for g in s); overlap=[g for g,c in cnt.items() if c>=3]  # >=3/4 folds
    if len(overlap)<3: overlap=[g for g,c in cnt.items() if c>=2]
    # LASSO-Cox distill on the overlap (rank features, full train)
    ov=[g for g in overlap if g in tx.index and tx.loc[g,TR].nunique()>1]
    Zov=np.column_stack([rank_vec(pd.to_numeric(tx.loc[g,TR],errors="coerce").astype(float).values) for g in ov])
    try:
        m=CoxnetSurvivalAnalysis(l1_ratio=0.9,n_alphas=60,alpha_min_ratio=0.02,max_iter=40000).fit(Zov,ytr)
        nz=(np.abs(m.coef_)>1e-8).sum(0); j=int(np.argmin(np.abs(nz-TOPK)))
        sel=list(pd.Series(np.abs(m.coef_[:,j]),index=ov).sort_values(ascending=False).head(TOPK).index)
        sel=[g for g in sel if True][:TOPK]
    except Exception:
        sel=ov[:TOPK]
    return sel if sel else ov[:TOPK]
if os.path.exists(OURS_FROM_PIPELINE):
    OURS_PANEL=pd.read_csv(OURS_FROM_PIPELINE,sep="\t")["gene"].tolist()
    print(f"ours-LAML (Rep/BRCA pipeline, discovery_ours/): {len(OURS_PANEL)} genes {OURS_PANEL}")
else:
    print("running fallback legacy discovery ..."); OURS_PANEL=m_ours_legacy()

# ---- published DLBCL prognostic signatures ----
GOLD={
 "LSC17":['DNMT3B','ZBTB46','NYNRIN','ARHGAP22','LAPTM4B','MMRN1','DPYSL3','FAM30A','CDK6','CPXM1','SOCS2','SMIM24','EMP1','BEX3','CD34','AKR1C3','ADGRG1'],
 "LSC6":['CD34','CDK6','SOCS2','AKR1C3','ADGRG1','DNMT3B'],
 "HighRisk-5":['BAALC','MN1','ERG','MECOM','WT1'],
 "MKI67-only":['MKI67'],
}
OURS={"ours-LAML-H":OURS_PANEL} if OURS_PANEL else {}
KIND={**{k:"deployed(ours)" for k in OURS},**{k:"FS-method" for k in FS},**{k:"published" for k in GOLD}}
ALL={**OURS,**FS,**GOLD}
json.dump(ALL,open(f"{DIR}/laml_herold_panels.json","w"),indent=1)

# ---- cohorts ----
COH=[("held-out",tx,UN,sdf.loc[UN,"time"].values,sdf.loc[UN,"event"].values.astype(int))]
for nm in EXTNAMES:
    e,ss,t,ev=load(nm); COH.append((nm,e,ss,t,ev))

print("\ntraining+validating each panel ...")
long=[]
for name,panel in ALL.items():
    if not panel: continue
    use=[g for g in panel if g in tx.index and tx.loc[g,TR].nunique()>1]
    if not use: continue
    mdl=CGB(n_estimators=300,learning_rate=0.1,random_state=SEED).fit(feats(tx,TR,use),ytr)
    for cn,expr,ss,t,e in COH:
        Cc,A,HR,p=metrics(mdl.predict(feats(expr,ss,use)),t,e)
        long.append(dict(panel=name,kind=KIND[name],cohort=cn,n=len(ss),events=int(np.sum(e)),n_genes=len(use),miss=len([g for g in use if g not in set(expr.index)]),C=Cc,AUC24=A,HR_perSD=HR,p=p))
L=pd.DataFrame(long); L.to_csv(f"{DIR}/laml_herold_benchmark.tsv",sep="\t",index=False)

ext=L[L.cohort.isin(EXTNAMES)]; held=L[L.cohort=="held-out"].set_index("panel")
summ=ext.groupby("panel").agg(kind=("kind","first"),n_genes=("n_genes","first"),
        mean_ext_C=("C","mean"),mean_ext_AUC=("AUC24","mean"),mean_ext_HR=("HR_perSD","mean"),ext_nsig=("p",lambda s:int((s<0.05).sum()))).reset_index()
summ["heldout_C"]=summ["panel"].map(held["C"])
summ=summ[["panel","kind","n_genes","heldout_C","mean_ext_C","mean_ext_AUC","mean_ext_HR","ext_nsig"]].sort_values("mean_ext_C",ascending=False)
for c in ["heldout_C","mean_ext_C","mean_ext_AUC","mean_ext_HR"]: summ[c]=summ[c].round(3)
summ.to_csv(f"{DIR}/laml_herold_summary.tsv",sep="\t",index=False)
pd.set_option("display.width",220)
print(f"\n=== RANK by mean external C over {EXTNAMES} (ext_nsig of {len(EXTNAMES)}) ===")
print(summ.to_string(index=False))
print("\n=== C per cohort ===")
print(L.pivot(index="panel",columns="cohort",values="C")[["held-out"]+EXTNAMES].to_string())
print("\nsaved -> laml_herold_benchmark.tsv, laml_herold_summary.tsv, laml_herold_panels.json")
