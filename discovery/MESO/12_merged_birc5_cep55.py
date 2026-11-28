"""merged pan-MPM (TCGA+MESOMICS+Bueno) — build the CGB model on the merged 150-sample
train and check BIRC5+CEP55 against the published meso signatures and the 6 feature-selection
methods, validated on the untouched 173 held-out. Endpoint OS, 18-mo landmark (as eval_panels.py).

Model: ComponentwiseGB(n=300, lr=0.1, seed 42) on within-cohort rank features (identical to
merged_panmpm/eval_panels.py). Survival: TCGA (clinical_survival_merged), MESOMICS (TableS2-3
xlsx), Bueno (processed store, since eval_panels' Bueno path was deleted).
Output: merged_birc5_benchmark.tsv, merged_birc5_summary.tsv, merged_birc5_panels.json
"""
import os, re, sys, json, warnings, numpy as np, pandas as pd, openpyxl
warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import Ridge
from lifelines import CoxPHFitter
from sksurv.util import Surv
from sksurv.metrics import concordance_index_censored
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB, RandomSurvivalForest
from sksurv.linear_model import CoxnetSurvivalAnalysis
from scipy.stats import f as fdist, t as tdist

MP="/UPSTREAM/ge/merged_panmpm/split"; XIAO="/UPSTREAM/fs"
PROC=f"{XIAO}/mpm_biomarker_pipeline/data/processed"; DIR=os.path.dirname(os.path.abspath(__file__))
LMK=18.0; SEED=42; TOPK=10; POOL_N=300; np.random.seed(SEED)

def rank_vec(v):
    v=np.asarray(v,float); o=np.full(len(v),0.5); k=~np.isnan(v)
    if k.sum()<3: return o
    o[k]=(pd.Series(v[k]).rank(method="average").values-1)/(k.sum()-1); return o
def feats(M,cols,genes):
    return np.column_stack([rank_vec(pd.to_numeric(M.loc[g,cols],errors="coerce").astype(float).values) if g in M.index else np.full(len(cols),0.5) for g in genes])
def cindex(t,r,e): return concordance_index_censored(e.astype(bool),t,r)[0]
def metrics(score,t,e):
    C=cindex(t,score,e)
    y=np.where((e==1)&(t<=LMK),1,np.where(t>LMK,0,np.nan)); k=~np.isnan(y)
    A=roc_auc_score(y[k].astype(int),score[k]) if len(set(y[k]))>=2 else np.nan
    sz=(score-score.mean())/(score.std() or 1)
    try:
        r=CoxPHFitter().fit(pd.DataFrame({"s":sz,"time":t,"event":e}),"time","event").summary.loc["s"]; HR,p=float(r["exp(coef)"]),float(r["p"])
    except Exception: HR,p=np.nan,np.nan
    return round(C,3),round(A,3),round(HR,2),p

# ---- survival for merged samples (TCGA + MESOMICS + Bueno) ----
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
    b=pd.read_csv(f"{PROC}/survival_bueno.tsv",sep="\t").dropna(subset=["months","event"])   # replaces deleted cynthia path
    for _,r in b.iterrows(): rec[str(r["sample"])]=(float(r["months"]),int(r["event"]))
    s=pd.DataFrame(rec,index=["time","event"]).T; s["time"]=s["time"].clip(lower=0.03); return s

expr_tr=pd.read_csv(f"{MP}/expression_train.tsv",sep="\t",index_col=0)
expr_va=pd.read_csv(f"{MP}/expression_validation.tsv",sep="\t",index_col=0)
surv=build_surv()
TR=[s for s in expr_tr.columns if s in surv.index]; VA=[s for s in expr_va.columns if s in surv.index]
ttr,etr=surv.loc[TR,"time"].values.astype(float),surv.loc[TR,"event"].values.astype(int)
tva,eva=surv.loc[VA,"time"].values.astype(float),surv.loc[VA,"event"].values.astype(int)
ytr=Surv.from_arrays(etr.astype(bool),np.clip(ttr,1e-3,None))
print(f"merged train {len(TR)} (ev {int(etr.sum())}) | held-out {len(VA)} (ev {int(eva.sum())})")

# ---- FS pre-screen pool (variance -> martingale corr) ----
var=expr_tr[TR].var(axis=1).sort_values(ascending=False); pool0=[g for g in var.head(1000).index]
Xz=expr_tr.loc[pool0,TR].T.apply(pd.to_numeric,errors="coerce"); Xz=((Xz-Xz.mean())/Xz.std().replace(0,1.0)).fillna(0.0)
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
    rf=RandomSurvivalForest(n_estimators=250,min_samples_leaf=8,max_features="sqrt",n_jobs=4,random_state=SEED).fit(Zp,ytr)
    base=rf.score(Zp,ytr); rng=np.random.default_rng(SEED); imp={}
    for i,g in enumerate(pool):
        Xp=Zp.copy(); Xp[:,i]=rng.permutation(Xp[:,i]); imp[g]=base-rf.score(Xp,ytr)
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
    try: FS[name]=fn(); print(f"  {name}: {FS[name][:5]}...")
    except Exception as ex: print(f"  {name} FAILED: {ex}"); FS[name]=[]

# ---- panels of interest + published meso signatures ----
FOCUS={"BIRC5+CEP55":['BIRC5','CEP55'], "BIRC5+CEP55+OXTR":['BIRC5','CEP55','OXTR']}
GOLD={
 "FrontOnc3":['LSM6','GZMB','HJURP'], "Chen5":['CDH2','CKS2','KIF11','KIF18B','LOX'],
 "iScience6":['IRF9','USP18','COL4A1','ITGA5','FN1','ITGB1'],
 "Frontiers6":['COL5A1','ALDH2','KIF20A','ADH1B','SDC1','VCAN'],
 "Karger10":['CDC20','CDK1','UBE2C','TOP2A','CCNB2','NUSAP1','KIF20A','AURKA','CEP55','ASPM'],
 "Immune5":['INHBA','CAT','SORT1','TNFSF13B','BIRC5'],
}
KIND={**{k:"focus" for k in FOCUS},**{k:"FS-method" for k in FS},**{k:"published" for k in GOLD}}
ALL={**FOCUS,**FS,**GOLD}
json.dump(ALL,open(f"{DIR}/merged_birc5_panels.json","w"),indent=1)

print("\ntraining+validating on held-out 173 ...")
rows=[]
for name,panel in ALL.items():
    if not panel: continue
    use=[g for g in panel if g in expr_tr.index and expr_tr.loc[g,TR].nunique()>1]
    if not use: continue
    mdl=CGB(n_estimators=300,learning_rate=0.1,random_state=SEED).fit(feats(expr_tr,TR,use),ytr)
    trC=round(cindex(ttr,mdl.predict(feats(expr_tr,TR,use)),etr),3)
    C,A,HR,p=metrics(mdl.predict(feats(expr_va,VA,use)),tva,eva)
    rows.append(dict(panel=name,kind=KIND[name],n_genes=len(use),trainC=trC,valC=C,AUC18=A,HR_perSD=HR,p=p))
df=pd.DataFrame(rows).sort_values("valC",ascending=False)
df.to_csv(f"{DIR}/merged_birc5_benchmark.tsv",sep="\t",index=False)
pd.set_option("display.width",200)
print("\n=== held-out 173 validation, ranked by C ===")
print(df.to_string(index=False))
print("\nsaved -> merged_birc5_benchmark.tsv, merged_birc5_panels.json")
