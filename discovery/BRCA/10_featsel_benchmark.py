"""STEP 10 -- Benchmark the manuscript's 6 feature-selection methods AND the public
gold-standard breast prognostic signatures, all through the IDENTICAL training
pipeline + model (CGB on within-cohort ranks, trained on TCGA-BRCA 80% train),
validated on the 5 unseen cohorts under disease-specific survival <=10yr.

Feature-selection methods (manuscript's six: elastic-net LASSO-Cox, univariate Cox,
Random-Forest, RFE, FBED, SES). Each selects a 20-gene panel from a shared
survival pre-screen pool on TRAIN only. FBED/SES/RFE/univariate operate on Cox
martingale residuals (standard fast Cox-surrogate); LASSO-Cox and RSF use the real
sksurv survival models. Gold-standard signatures use fixed published gene lists.

Downstream model + cohorts are held FIXED across all panels (the manuscript's design).
Output: featsel_benchmark.tsv
"""
import os, gzip, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import Ridge, LassoLarsIC
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB, RandomSurvivalForest
from sksurv.linear_model import CoxnetSurvivalAnalysis

D=os.path.dirname(os.path.abspath(__file__)); EXT=f"{D}/external_data"; SEED=42; TOPK=20; POOL_N=400
np.random.seed(SEED)

# ---------- alias map for gold-standard signatures (old symbols) ----------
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

# ================= TRAIN data =================
clin=pd.read_csv(f"{D}/blca_clinical.tsv",sep="\t",index_col=0)
sp=pd.read_csv(f"{D}/split_ids.tsv",sep="\t")
TR=[s for s in sp[sp.split=="train"].case_submitter_id if s in clin.index]
UN=[s for s in sp[sp.split=="unseen"].case_submitter_id if s in clin.index]
tx=pd.read_csv(f"{D}/blca_log2tpm.tsv",sep="\t"); tx=tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx=tx[[c for c in tx.columns if c in clin.index]]
ttr=clin.loc[TR,"time"].values.astype(float); etr=clin.loc[TR,"event"].astype(int).values

# ---- candidate pool: top variance genes on train ----
var=tx[TR].var(axis=1).sort_values(ascending=False)
pool0=list(var.head(1000).index)
Xtr=tx.loc[pool0,TR].T.apply(pd.to_numeric,errors="coerce")               # samples x genes (log2)
Xz=(Xtr-Xtr.mean())/Xtr.std().replace(0,1.0); Xz=Xz.fillna(0.0)

# ---- Cox martingale residuals (fast Cox-surrogate target) ----
order=np.argsort(ttr); uniq_t=np.unique(ttr[etr==1])
# Nelson-Aalen baseline cumhaz H0(t)
events_at=lambda tt:(np.sum((ttr==tt)&(etr==1)))
atrisk=lambda tt:(np.sum(ttr>=tt))
H0=np.zeros(len(ttr))
cum=0.0
for tt in np.sort(np.unique(ttr)):
    d=np.sum((ttr==tt)&(etr==1)); n=np.sum(ttr>=tt)
    if n>0 and d>0: cum+=d/n
    H0[ttr==tt]=cum
mart=etr-H0                                                                # martingale residuals
yres=mart                                                                  # continuous surrogate outcome

# ---- prescreen pool by |corr(gene, martingale)| ----
corr=Xz[pool0].apply(lambda c: np.corrcoef(c.values,yres)[0,1]).abs().sort_values(ascending=False)
pool=list(corr.head(POOL_N).index)
Zp=Xz[pool].values; ytr_surv=Surv.from_arrays(etr.astype(bool),np.clip(ttr,1e-3,None))
print(f"pool: {len(pool)} genes (top-{POOL_N} by |corr with martingale|)")

# ================= 6 feature-selection methods =================
def m_univariate():
    z={}
    for j,g in enumerate(pool):
        try:
            r=CoxPHFitter().fit(pd.DataFrame({"x":Zp[:,j],"time":ttr,"event":etr}),"time","event").summary.loc["x"]
            z[g]=abs(float(r["z"]))
        except Exception: z[g]=0.0
    return list(pd.Series(z).sort_values(ascending=False).head(TOPK).index)
def m_lasso():
    m=CoxnetSurvivalAnalysis(l1_ratio=0.9,n_alphas=60,alpha_min_ratio=0.02,max_iter=40000).fit(Zp,ytr_surv)
    nz=(np.abs(m.coef_)>1e-8).sum(0); j=int(np.argmin(np.abs(nz-TOPK)))
    imp=pd.Series(np.abs(m.coef_[:,j]),index=pool)
    return list(imp.sort_values(ascending=False).head(TOPK).index)
def m_rf():
    rf=RandomSurvivalForest(n_estimators=250,min_samples_leaf=10,max_features="sqrt",n_jobs=4,random_state=SEED).fit(Zp,ytr_surv)
    base=rf.score(Zp,ytr_surv); rng=np.random.default_rng(SEED); imp={}
    for i,g in enumerate(pool):
        Xp=Zp.copy(); Xp[:,i]=rng.permutation(Xp[:,i]); imp[g]=base-rf.score(Xp,ytr_surv)
    return list(pd.Series(imp).sort_values(ascending=False).head(TOPK).index)
def m_rfe():
    # recursive elimination on martingale-residual regression (Ridge coefs), drop 10%/round to TOPK
    idx=list(range(len(pool)))
    while len(idx)>TOPK:
        r=Ridge(alpha=1.0).fit(Zp[:,idx],yres)
        imp=np.abs(r.coef_); k=max(TOPK,int(len(idx)*0.9)); keep=np.argsort(imp)[-k:]
        idx=[idx[i] for i in sorted(keep)]
        if k==len(idx): idx=idx[:TOPK]; break
    return [pool[i] for i in idx][:TOPK]
def _partial_p(gj, sel):
    # OLS partial F: does gene gj add to regression of yres on selected?
    import numpy.linalg as la
    def rss(cols):
        if not cols: return float(np.sum((yres-yres.mean())**2))
        A=np.column_stack([np.ones(len(yres))]+[Zp[:,c] for c in cols])
        beta,_,_,_=la.lstsq(A,yres,rcond=None); return float(np.sum((yres-A@beta)**2))
    from scipy.stats import f as fdist
    r0=rss(sel); r1=rss(sel+[gj]); n=len(yres); p1=len(sel)+2
    if r1<=0 or r0<=r1: return 0.0
    F=((r0-r1)/1)/(r1/(n-p1)); return float(1-fdist.cdf(F,1,n-p1))
def m_fbed(alpha=0.05,rounds=2):
    remaining=list(range(len(pool))); sel=[]
    for _ in range(rounds):
        added=False; drop=[]
        for gj in list(remaining):
            p=_partial_p(gj,sel)
            if p<alpha:
                # add best-in-round greedily: recompute after adds handled by loop
                pass
            else:
                drop.append(gj)                                  # early dropping
        # greedy: repeatedly add best remaining until none < alpha or TOPK
        while len(sel)<TOPK:
            cand=[(gj,_partial_p(gj,sel)) for gj in remaining if gj not in sel]
            cand=[(gj,p) for gj,p in cand if p<alpha]
            if not cand: break
            gj=min(cand,key=lambda x:x[1])[0]; sel.append(gj); added=True
        remaining=[g for g in remaining if g not in drop]
        if not added or len(sel)>=TOPK: break
    # backward prune
    changed=True
    while changed and sel:
        changed=False
        for gj in list(sel):
            rest=[g for g in sel if g!=gj]
            if _partial_p(gj,rest)>alpha: sel.remove(gj); changed=True; break
    if len(sel)<TOPK:  # pad by univariate corr
        for g in pool:
            i=pool.index(g)
            if i not in sel: sel.append(i)
            if len(sel)>=TOPK: break
    return [pool[i] for i in sel[:TOPK]]
def m_ses(alpha=0.05):
    # MMPC-like: forward add by strongest marginal assoc; keep only if NOT conditionally
    # independent of yres given each already-selected gene (partial corr test)
    from scipy.stats import t as tdist
    def pcorr_p(a,b,given):
        # partial corr of a,b given matrix `given`
        import numpy.linalg as la
        if given.shape[1]==0:
            r=np.corrcoef(a,b)[0,1]
        else:
            A=np.column_stack([np.ones(len(a)),given])
            ra=a-A@la.lstsq(A,a,rcond=None)[0]; rb=b-A@la.lstsq(A,b,rcond=None)[0]
            r=np.corrcoef(ra,rb)[0,1]
        n=len(a); k=given.shape[1]; dof=n-k-2
        if dof<=0 or abs(r)>=1: return 0.0
        tstat=r*np.sqrt(dof/(1-r*r)); return float(2*(1-tdist.cdf(abs(tstat),dof)))
    marg=corr[pool].values                                          # |corr with yres|
    order_g=list(np.argsort(marg)[::-1])
    sel=[]
    for gj in order_g:
        if len(sel)>=TOPK: break
        # conditionally independent of outcome given any selected gene? -> redundant, skip
        redundant=False
        for s in sel:
            p=pcorr_p(Zp[:,gj],yres,Zp[:,[s]])
            if p>alpha: redundant=True; break
        if not redundant: sel.append(gj)
    if len(sel)<TOPK:
        for gj in order_g:
            if gj not in sel: sel.append(gj)
            if len(sel)>=TOPK: break
    return [pool[i] for i in sel[:TOPK]]

print("selecting panels ...")
FS={}
for name,fn in [("LASSO-Cox",m_lasso),("Univariate-Cox",m_univariate),("Random-Forest",m_rf),
                ("RFE",m_rfe),("FBED",m_fbed),("SES",m_ses)]:
    try: FS[name]=fn(); print(f"  {name}: {FS[name][:6]}...")
    except Exception as ex: print(f"  {name} FAILED: {type(ex).__name__}: {ex}"); FS[name]=[]

# ================= gold-standard published signatures =================
GOLD={
 "PAM50":['ACTR3B','ANLN','BAG1','BCL2','BIRC5','BLVRA','CCNB1','CCNE1','CDC20','CDC6','NUF2','CENPF','CEP55','CXXC5','EGFR','ERBB2','ESR1','EXO1','FGFR4','FOXA1','FOXC1','GPR160','GRB7','KIF2C','NDC80','KRT14','KRT17','KRT5','MAPT','MDM2','MELK','MIA','MKI67','MLPH','MMP11','MYBL2','MYC','NAT1','ORC6','PGR','PHGDH','PTTG1','RRM2','SFRP1','SLC39A6','TMEM45B','TYMS','UBE2C','UBE2T'],
 "Oncotype-16":['MKI67','AURKA','BIRC5','CCNB1','MYBL2','MMP11','CTSV','GRB7','ERBB2','ESR1','PGR','BCL2','SCUBE2','GSTM1','CD68','BAG1'],
 "CCP/Prolaris-31":['FOXM1','ASPM','TK1','PRC1','CDC20','BUB1B','PBK','DTL','CDKN3','RRM2','ASF1B','CEP55','CDK1','DLGAP5','SKA1','RAD51','KIF11','BIRC5','RAD54L','CENPM','CDCA8','ORC6','MCM10','PTTG1','NUSAP1','CENPF','KIF20A','CDCA3','PCLAF','TOP2A','TYMS'],
 "EndoPredict-8":['BIRC5','UBE2C','DHCR7','RBBP8','IL6ST','AZGP1','MGP','STC2'],
 "Mammostrat-5":['SLC7A5','TBRG4','CEACAM5','NDRG1','TP53'],
 "MammaPrint-70":['BBC3','EGLN1','TGFB3','ESM1','IGFBP5','FGF18','SCUBE2','WISP1','FLT1','HRASLS','STK32B','RASSF7','DCK','MELK','EXT1','GNAZ','EBF4','MTDH','PITRM1','QSCN6L1','CCNE2','ECT2','CENPA','LIN9','KNTC2','MCM6','NUSAP1','ORC6L','TSPYL5','RUNDC1','PRC1','RFC4','RECQL5','CDCA7','DTL','COL4A2','GPR180','MMP9','GPR126','RTN4RL1','DIAPH3','CDC42BPA','PALM2','ALDH4A1','AYTL2','OXCT1','PECI','GMPS','GSTM3','SLC2A3','C9orf30','ZNF533','C16orf61','SERF1A','C20orf46','NMU','UCHL5','JHDM1D','AP2B1','MS4A7','RAB6B'],
 "MKI67-only":['MKI67'],
}
OURS={"ours-20":pd.read_csv(f"{D}/final_panel.tsv",sep="\t").gene.tolist()}

# ================= validation cohorts (DSS<=10yr) =================
def feats(expr,samples,panel):
    av=set(expr.index); cols={}
    for g in panel:
        r=resolve(g,av)
        cols[g]=rank_vec(pd.to_numeric(expr.loc[r,samples],errors="coerce").astype(float).values) if r else np.full(len(samples),0.5)
    return pd.DataFrame(cols,index=samples)[panel].values

# TCGA-unseen DSS<=10yr
cdr=pd.read_excel(f"{EXT}/TCGA-CDR-Liu2018.xlsx",sheet_name="TCGA-CDR")
cdr=cdr[cdr["type"]=="BRCA"].copy().set_index("bcr_patient_barcode")
u=[c for c in UN if c in cdr.index and pd.notna(cdr.loc[c,"DSS.time"]) and cdr.loc[c,"DSS.time"]>0]
tcga_un=dict(expr=tx, samp=u, t=cap10(cdr.loc[u,"DSS.time"].values/30.4375,cdr.loc[u,"DSS"].values)[0],
             e=cap10(cdr.loc[u,"DSS.time"].values/30.4375,cdr.loc[u,"DSS"].values)[1])
# METABRIC DSS<=10yr
mb=pd.read_csv(f"{EXT}/METABRIC/data_clinical_patient.txt",sep="\t",comment="#")
mb["vs"]=mb.VITAL_STATUS.astype(str).str.strip(); mb["t0"]=pd.to_numeric(mb.OS_MONTHS,errors="coerce")
mb=mb.dropna(subset=["t0"]); mb=mb[(mb.t0>0)&mb.vs.isin(["Living","Died of Disease","Died of Other Causes"])].set_index("PATIENT_ID")
mbex=pd.read_csv(f"{EXT}/METABRIC/data_mrna_illumina_microarray.txt",sep="\t").drop(columns=["Entrez_Gene_Id"]).set_index("Hugo_Symbol")
mbex=mbex[~mbex.index.duplicated(keep="first")]; mbs=[s for s in mb.index if s in mbex.columns]; mb=mb.loc[mbs]
mt,me=cap10(mb.t0.values,(mb.vs=="Died of Disease").astype(int).values)
# SCAN-B / GSE OS<=10yr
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

COHORTS=[("TCGA-unseen",tx,u,tcga_un["t"],tcga_un["e"]),
         ("METABRIC",mbex,mbs,mt,me),("SCAN-B",sex,sbs,st,se),
         ("GSE42568",GSE["GSE42568"][0],GSE["GSE42568"][1],GSE["GSE42568"][2],GSE["GSE42568"][3]),
         ("GSE20685",GSE["GSE20685"][0],GSE["GSE20685"][1],GSE["GSE20685"][2],GSE["GSE20685"][3])]

def run_panel(panel):
    use=[g for g in panel if g in tx.index and tx.loc[g,TR].nunique()>1]
    mdl=CGB(n_estimators=300,learning_rate=0.1,random_state=SEED).fit(feats(tx,TR,use),ytr_surv)
    out={}
    for name,expr,samp,t,e in COHORTS:
        s=mdl.predict(feats(expr,samp,use)); out[name]=round(concordance_index(t,-s,e),3)
    return out,len(use)

ALL={**OURS,**FS,**GOLD}
print("\ntraining+validating each panel through identical CGB-on-rank pipeline ...")
rows=[]
for name,panel in ALL.items():
    if not panel: continue
    res,nu=run_panel(panel)
    ext=[res[c] for c in ["METABRIC","SCAN-B","GSE42568","GSE20685"]]
    rows.append(dict(panel=name,n_genes=nu,**res,mean_ext=round(float(np.mean(ext)),3)))
    print(f"  {name:<16} genes={nu:<3} extC={np.mean(ext):.3f}")
out=pd.DataFrame(rows).sort_values("mean_ext",ascending=False)
cols=["panel","n_genes","TCGA-unseen","METABRIC","SCAN-B","GSE42568","GSE20685","mean_ext"]
out=out[cols]; out.to_csv(f"{D}/featsel_benchmark.tsv",sep="\t",index=False)
# also dump selected panels
import json; json.dump({k:v for k,v in ALL.items()},open(f"{D}/featsel_panels.json","w"),indent=1)
print("\n"+out.to_string(index=False))
print("\nsaved -> featsel_benchmark.tsv, featsel_panels.json")
