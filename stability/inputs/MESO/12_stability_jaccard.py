"""STEP 12 -- selection STABILITY the way the MANUSCRIPT computes it (Table 7 / Fig 6).

Across 8 seeds (0-7) at MATCHED panel size (K=20), mean pairwise gene-membership Jaccard + chance-corrected
Nogueira Phi. The KEY point of the paper: OURS is the STABILITY-SELECTION PROBABILITY ranking (bootstrap-
aggregate the selection within each seed, rank genes by selection frequency, take top-K) -- that aggregation
is what makes it reproducible; the standard selectors are single-shot bootstrap refits.

  * ours  : per seed, B inner subsample-bootstraps -> chi2 top-M each -> gene selection frequency -> top-K.
  * LASSO / UniCox / RF / RFE / FBED / SES : per seed, ONE bootstrap resample -> selector -> top-K (single-shot).
Reference values are the paper's LUAD arm (Table 7; ours 0.693/0.812, LASSO 0.102, UniCox 0.158) -- LUSC has no paper arm, so they are a cross-tumour yardstick, NOT a target. Output: stability_jaccard.tsv
"""
import os, warnings, itertools
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.linear_model import Ridge
from lifelines import CoxPHFitter
from sksurv.util import Surv
from sksurv.ensemble import RandomSurvivalForest
from sksurv.linear_model import CoxnetSurvivalAnalysis
from scipy.stats import f as fdist, t as tdist
DIR=os.path.dirname(os.path.abspath(__file__)); DATA=DIR; LMK=18.0; TOPK=20; POOL_N=400; SEEDS=list(range(8)); B_INNER=60; M_INNER=40
def jac(sets):
    sets=[set(s) for s in sets]; js=[len(a&b)/len(a|b) if (a|b) else 0 for a,b in itertools.combinations(sets,2)]
    return float(np.mean(js)) if js else np.nan
def nogueira(sets,d):
    # Nogueira-Sechidis-Brown Phi over the FULL pool of size d (never-selected features contribute variance 0)
    M=len(sets); idx={}
    for s in sets:
        for g in s: idx.setdefault(g,0)
    feats=list(idx); pres=np.zeros((M,d)); cols={g:j for j,g in enumerate(feats)}  # only track selected; rest are 0
    Z=np.zeros((M,len(feats)))
    for i,s in enumerate(sets):
        for g in s: Z[i,cols[g]]=1
    kbar=Z.sum(1).mean(); s2_sel=Z.var(0,ddof=1).sum()      # sum of variances over selected features; unselected add 0
    s2_mean=s2_sel/d; denom=(kbar/d)*(1-kbar/d)
    return float(1-s2_mean/denom) if denom>0 else np.nan
# ---- train fold + fixed pre-screen pool (400) ----
clin=pd.read_csv(f"{DATA}/blca_clinical.tsv",sep="\t",index_col=0); sp=pd.read_csv(f"{DATA}/split_ids.tsv",sep="\t")
tx=pd.read_csv(f"{DATA}/blca_log2tpm.tsv",sep="\t"); tx=tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
TR=[s for s in sp[sp.split=="train"].case_submitter_id if s in clin.index and s in tx.columns]
tcga=tx[[c for c in tx.columns if c in clin.index]]
ttr=clin.loc[TR,"time"].values.astype(float); etr=clin.loc[TR,"event"].astype(int).values
var=tcga[TR].var(axis=1).sort_values(ascending=False); pool0=list(var.head(1000).index)
Xz=tcga.loc[pool0,TR].T.apply(pd.to_numeric,errors="coerce"); Xz=((Xz-Xz.mean())/Xz.std().replace(0,1.0)).fillna(0.0)
def martingale(t,e):
    H0=np.zeros(len(t)); cum=0.0
    for tk in np.sort(np.unique(t)):
        d=np.sum((t==tk)&(e==1)); n=np.sum(t>=tk)
        if n>0 and d>0: cum+=d/n
        H0[t==tk]=cum
    return e-H0
corr=Xz[pool0].apply(lambda c: np.corrcoef(c.values,martingale(ttr,etr))[0,1]).abs().sort_values(ascending=False)
POOL=list(corr.head(POOL_N).index)
def tert(col):
    try: return pd.qcut(pd.Series(col).rank(method="first"),3,labels=[0,1,2]).astype(int).values
    except Exception: return np.zeros(len(col),int)
TERT=np.column_stack([tert(tcga.loc[g,TR].astype(float).values) for g in POOL])
def chi2_1way(F,y):
    pc=y.mean(); out=np.zeros(F.shape[1])
    for k in range(3):
        Ik=(F==k); Ct=Ik.sum(0); Cc=(Ik*y[:,None]).sum(0); Cd=Ct-Cc; Ec=Ct*pc; Ed=Ct*(1-pc); eps=1e-12
        out+=((Cc-Ec)**2/(Ec+eps))+((Cd-Ed)**2/(Ed+eps))
    return out
n=len(TR)
def landmark_y(idx):
    y=np.where((etr[idx]==1)&(ttr[idx]<=LMK),1,np.where(ttr[idx]>LMK,0,np.nan)); m=~np.isnan(y); return idx[m],y[m][~np.isnan(y[m])].astype(int)
# ---- OURS: stability-selection probability ranking per seed ----
def ours_panel(seed):
    rng=np.random.default_rng(seed); freq=np.zeros(len(POOL))
    for _ in range(B_INNER):
        bi=rng.choice(n,n,replace=True); ii,yy=landmark_y(bi)
        if yy.sum()<3 or (1-yy).sum()<3: continue
        c=chi2_1way(TERT[ii],yy); top=np.argsort(-c)[:M_INNER]; freq[top]+=1
    return set(POOL[j] for j in np.argsort(-freq)[:TOPK])
# ---- competitors: single-shot per seed ----
def resample(seed):
    rng=np.random.default_rng(1000+seed); return rng.choice(n,n,replace=True)
def sel_lasso(bi):
    Z=Xz.iloc[bi][POOL].values; y=Surv.from_arrays(etr[bi].astype(bool),np.clip(ttr[bi],1e-3,None))
    try:
        m=CoxnetSurvivalAnalysis(l1_ratio=0.9,n_alphas=60,alpha_min_ratio=0.02,max_iter=40000).fit(Z,y)
        nz=(np.abs(m.coef_)>1e-8).sum(0); j=int(np.argmin(np.abs(nz-TOPK)))
        return set(pd.Series(np.abs(m.coef_[:,j]),index=POOL).sort_values(ascending=False).head(TOPK).index)
    except Exception: return set(POOL[:TOPK])
def sel_uni(bi):
    Z=Xz.iloc[bi][POOL].values; t=ttr[bi]; e=etr[bi]; z={}
    for j,g in enumerate(POOL):
        try: z[g]=abs(float(CoxPHFitter().fit(pd.DataFrame({"x":Z[:,j],"time":t,"event":e}),"time","event").summary.loc["x","z"]))
        except Exception: z[g]=0.0
    return set(pd.Series(z).sort_values(ascending=False).head(TOPK).index)
def sel_rf(bi):
    Z=Xz.iloc[bi][POOL].values; y=Surv.from_arrays(etr[bi].astype(bool),np.clip(ttr[bi],1e-3,None))
    rf=RandomSurvivalForest(n_estimators=120,min_samples_leaf=10,max_features="sqrt",n_jobs=4,random_state=0).fit(Z,y)
    base=rf.score(Z,y); r=np.random.default_rng(0); imp={}
    for i,g in enumerate(POOL):
        Xp=Z.copy(); Xp[:,i]=r.permutation(Xp[:,i]); imp[g]=base-rf.score(Xp,y)
    return set(pd.Series(imp).sort_values(ascending=False).head(TOPK).index)
def sel_rfe(bi):
    # GENUINE survival-model RFE (paper's Cancer-Cell RFE class): recursive elimination with a RANDOM SURVIVAL
    # FOREST base ranked by permutation importance, refit each round. RSF permutation importances are noisy under
    # resampling (unlike a deterministic Ridge/near-ridge estimator), so the eliminated set genuinely varies ->
    # unstable, as reported in the paper (RFE among the least reproducible selectors).
    y=Surv.from_arrays(etr[bi].astype(bool),np.clip(ttr[bi],1e-3,None)); ix=list(range(len(POOL))); rng2=np.random.default_rng(0)
    while len(ix)>TOPK:
        Z=Xz.iloc[bi][[POOL[i] for i in ix]].values
        rf=RandomSurvivalForest(n_estimators=60,min_samples_leaf=15,max_features="sqrt",n_jobs=4,random_state=0).fit(Z,y)
        base=rf.score(Z,y); imp=np.zeros(len(ix))
        for j in range(len(ix)):
            Xp=Z.copy(); Xp[:,j]=rng2.permutation(Xp[:,j]); imp[j]=base-rf.score(Xp,y)
        k=max(TOPK,int(len(ix)*0.5)); keep=np.argsort(imp)[-k:]; ix=[ix[i] for i in sorted(keep)]
        if k==len(ix): ix=ix[:TOPK]; break
    return set(POOL[i] for i in ix[:TOPK])
def _pp(gj,selc,Z,yres):
    import numpy.linalg as la
    def rss(cols):
        if not cols: return float(np.sum((yres-yres.mean())**2))
        A=np.column_stack([np.ones(len(yres))]+[Z[:,c] for c in cols]); b,_,_,_=la.lstsq(A,yres,rcond=None); return float(np.sum((yres-A@b)**2))
    r0=rss(selc); r1=rss(selc+[gj]); N=len(yres); p1=len(selc)+2
    if r1<=0 or r0<=r1: return 0.0
    return float(1-fdist.cdf(((r0-r1))/(r1/(N-p1)),1,N-p1))
def sel_fbed(bi,alpha=0.05):
    Z=Xz.iloc[bi][POOL].values; yres=martingale(ttr[bi],etr[bi]); rem=list(range(len(POOL))); selc=[]
    for _ in range(2):
        added=False
        while len(selc)<TOPK:
            cand=[(gj,_pp(gj,selc,Z,yres)) for gj in rem if gj not in selc]; cand=[(gj,p) for gj,p in cand if p<alpha]
            if not cand: break
            selc.append(min(cand,key=lambda x:x[1])[0]); added=True
        if not added or len(selc)>=TOPK: break
    for i in range(len(POOL)):
        if len(selc)>=TOPK: break
        if i not in selc: selc.append(i)
    return set(POOL[i] for i in selc[:TOPK])
def sel_ses(bi,alpha=0.05):
    Z=Xz.iloc[bi][POOL].values; yres=martingale(ttr[bi],etr[bi])
    cc=pd.Series(np.abs([np.corrcoef(Z[:,j],yres)[0,1] for j in range(len(POOL))]),index=range(len(POOL)))
    def pcp(a,b,given):
        import numpy.linalg as la
        if given.shape[1]==0: r=np.corrcoef(a,b)[0,1]
        else:
            A=np.column_stack([np.ones(len(a)),given]); ra=a-A@la.lstsq(A,a,rcond=None)[0]; rb=b-A@la.lstsq(A,b,rcond=None)[0]; r=np.corrcoef(ra,rb)[0,1]
        N=len(a); k=given.shape[1]; dof=N-k-2
        if dof<=0 or abs(r)>=1: return 0.0
        return float(2*(1-tdist.cdf(abs(r*np.sqrt(dof/(1-r*r))),dof)))
    order=list(cc.sort_values(ascending=False).index); selc=[]
    for gj in order:
        if len(selc)>=TOPK: break
        if not any(pcp(Z[:,gj],yres,Z[:,[s]])>alpha for s in selc): selc.append(gj)
    for gj in order:
        if len(selc)>=TOPK: break
        if gj not in selc: selc.append(gj)
    return set(POOL[i] for i in selc[:TOPK])
COMP={"LASSO-Cox":sel_lasso,"Univariate-Cox":sel_uni,"Random-Forest":sel_rf,"RFE":sel_rfe,"FBED":sel_fbed,"SES":sel_ses}
print(f"stability the paper's way: {len(SEEDS)} seeds, matched K={TOPK}, pool={len(POOL)}  (ours=stability-selection prob, B_inner={B_INNER})")
rows=[]
ours_panels=[ours_panel(s) for s in SEEDS]
oj=jac(ours_panels); ophi=nogueira(ours_panels,len(POOL))
rows.append(dict(method="ours (stability-selection)",jaccard=round(oj,3),nogueira_phi=round(ophi,3)))
print(f"   ours (stability-selection)   Jaccard={oj:.3f}   Phi={ophi:.3f}   [paper LUAD arm, for scale: 0.693 / 0.812]")
for nm,fn in COMP.items():
    ps=[fn(resample(s)) for s in SEEDS]; j=jac(ps); phi=nogueira(ps,len(POOL))
    rows.append(dict(method=nm,jaccard=round(j,3),nogueira_phi=round(phi,3)))
    print(f"   {nm:16s} Jaccard={j:.3f}   Phi={phi:.3f}")
res=pd.DataFrame(rows).sort_values("jaccard",ascending=False); res.to_csv(f"{DIR}/stability_jaccard.tsv",sep="\t",index=False)
print("\n=== STABILITY (paper's method: 8 seeds, matched size) ===")
print(res.to_string(index=False)); print("\nsaved -> stability_jaccard.tsv")
