"""LUAD literature benchmark: ours vs published lung-adeno signatures, identical
CGB-on-rank pipeline (trained on TCGA-LUAD 80% train), validated on
TCGA-unseen (OS) + GSE68465 + GSE30219 (OS). Mean ext = mean(GSE68465, GSE30219).
Published (verified gene lists):
  Chen-5  (Chen et al., NEJM 2007): DUSP6, MMD, STAT1, ERBB3, LCK
  Lau-3   (Lau et al., JCO 2007):   STX1A, HIF1A, CCR7
  MKI67-only ; random-20 (null, 50 draws)
Output: luad_literature_benchmark.tsv
"""
import os, warnings
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
warnings.filterwarnings("ignore")
DIR=os.path.dirname(os.path.abspath(__file__)); EXT=f"{os.path.dirname(os.path.abspath(__file__))}/external_data"; LMK=36.0
PANELS={
 "ours-23": pd.read_csv(f"{DIR}/final_panel.tsv",sep="\t").gene.tolist(),
 "Chen-5": ['DUSP6','MMD','STAT1','ERBB3','LCK'],
 "Lau-3": ['STX1A','HIF1A','CCR7'],
 "MKI67-only": ['MKI67'],
}
def rank_vec(v):
    v=np.asarray(v,float); o=np.full(len(v),0.5); k=~np.isnan(v)
    if k.sum()<3: return o
    o[k]=(pd.Series(v[k]).rank(method="average").values-1)/(k.sum()-1); return o
def feats(E,s,g):
    av=set(E.index); return np.column_stack([rank_vec(pd.to_numeric(E.loc[x,s],errors="coerce").astype(float).values) if x in av else np.full(len(s),0.5) for x in g])
def lm(t,e,T): y=np.full(len(t),np.nan); y=np.where((e==1)&(t<=T),1,y); y=np.where(t>T,0,y); return y
def metr(s,t,e):
    if np.std(s)==0: return np.nan,np.nan,np.nan,np.nan
    C=concordance_index(t,-s,e); sz=(s-s.mean())/(s.std() or 1)
    try: rc=CoxPHFitter().fit(pd.DataFrame({"s":sz,"time":t,"event":e}),"time","event").summary.loc["s"]; HR=float(rc["exp(coef)"]); pv=float(rc["p"])
    except Exception: HR=np.nan; pv=np.nan
    y=lm(t,e,LMK); k=~np.isnan(y); A=roc_auc_score(y[k].astype(int),s[k]) if len(set(y[~np.isnan(y)]))>=2 else np.nan
    return round(C,3),round(A,3) if A==A else np.nan,round(HR,2) if HR==HR else np.nan,pv
clin=pd.read_csv(f"{DIR}/blca_clinical.tsv",sep="\t",index_col=0); sp=pd.read_csv(f"{DIR}/split_ids.tsv",sep="\t")
TR=[s for s in sp[sp.split=="train"].case_submitter_id if s in clin.index]; TE=[s for s in sp[sp.split=="unseen"].case_submitter_id if s in clin.index]
tx=pd.read_csv(f"{DIR}/blca_log2tpm.tsv",sep="\t"); tx=tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name"); tcga=tx[[c for c in tx.columns if c in clin.index]]
def load_geo(n):
    e=pd.read_csv(f"{EXT}/{n}/expr_symbol.tsv",sep="\t",index_col=0); c=pd.read_csv(f"{EXT}/{n}/clinical_os.tsv",sep="\t",index_col=0); ids=[s for s in c.index if s in e.columns]; return e,c.loc[ids]
g68,g68c=load_geo("GSE68465"); g30,g30c=load_geo("GSE30219")
COHORTS=[("TCGA_unseen",tcga,clin.loc[TE,"time"].values.astype(float),clin.loc[TE,"event"].astype(int).values,TE),
         ("GSE68465",g68,g68c.time.values.astype(float),g68c.event.astype(int).values,list(g68c.index)),
         ("GSE30219",g30,g30c.time.values.astype(float),g30c.event.astype(int).values,list(g30c.index))]
def runset(genes):
    use=[g for g in genes if g in tcga.index and len(set(tcga.loc[g,TR]))>1]
    if len(use)<1: return None
    mdl=CGB(n_estimators=300,learning_rate=0.1,random_state=42).fit(feats(tcga,TR,use),Surv.from_arrays(clin.loc[TR,"event"].astype(bool).values,clin.loc[TR,"time"].values.astype(float)))
    out={}
    for nm,E,t,e,ids in COHORTS:
        s=mdl.predict(feats(E,ids,use)); out[nm]=metr(s,t,e)
    return use,out
rows=[]
for name,genes in PANELS.items():
    r=runset(genes)
    if r is None: continue
    use,out=r
    rec={"panel":name,"n_genes":len(use)}
    for nm in ["TCGA_unseen","GSE68465","GSE30219"]:
        C,A,H,p=out[nm]; rec[f"C_{nm}"]=C; rec[f"p_{nm}"]=p
    rec["mean_ext_C"]=round(np.mean([out["GSE68465"][0],out["GSE30219"][0]]),3)
    rows.append(rec)
    print(f"  {name:<12} g={len(use):>2} | TCGA C={out['TCGA_unseen'][0]} | GSE68465 C={out['GSE68465'][0]} (p={out['GSE68465'][3]:.1g}) | GSE30219 C={out['GSE30219'][0]} | meanExt={rec['mean_ext_C']}")
# random-20 null
rng=np.random.default_rng(42); expressed=[g for g in tcga.index if isinstance(g,str)]; null=[]
for i in range(50):
    r=runset(list(rng.choice(expressed,20,replace=False)))
    if r: null.append(np.mean([r[1]["GSE68465"][0],r[1]["GSE30219"][0]]))
null=np.array(null); ours=[x for x in rows if x["panel"]=="ours-23"][0]["mean_ext_C"]
print(f"\nrandom-20 null mean_ext C = {null.mean():.3f}+/-{null.std():.3f} [{null.min():.3f},{null.max():.3f}]; ours={ours} -> {(null<ours).mean()*100:.0f}th pct")
out=pd.DataFrame(rows).sort_values("mean_ext_C",ascending=False); out.to_csv(f"{DIR}/luad_literature_benchmark.tsv",sep="\t",index=False)
print("\n"+out.to_string(index=False)); print("\nsaved -> luad_literature_benchmark.tsv")
