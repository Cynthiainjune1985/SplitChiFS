"""STEP 15 -- one consolidated table: ours-6 vs the 6 FS methods vs the published PDAC
signatures vs pathway4split-5 vs a random-6 null, all through the identical CGB-on-rank model
(trained on the pinned 127 TRAIN cases), validated on the 3 external cohorts, with survival
metrics AND KEGG biology (n_enriched, frac_dep, support) side by side.

Panels: featsel selectors from paad_featsel_panels.json; ours + published from
07_benchmark_signatures.py's SIGS; pathway4split-5 from its panel TSV.
Output: paad_consolidated.tsv
"""
import json, os, re, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from scipy.stats import hypergeom
from sklearn.metrics import roc_auc_score
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
from sksurv.util import Surv

D = os.path.dirname(os.path.abspath(__file__))
SEED, N_EST, LR, LMK = 42, 300, 0.1, 24.0
KEGG = "/UPSTREAM/MS/biomarkerRep/DrugAnchored/pathway/kegg_hsa.gmt"
DM = "/UPSTREAM/fs/depmap"
CANCER_KEGG = ("hsa05200","hsa05202","hsa04010","hsa04151","hsa04115","hsa04110","hsa04310",
               "hsa04350","hsa04512","hsa04520","hsa04068","hsa04210","hsa04972","hsa04910")
DRIVERS = {"KRAS","TP53","CDKN2A","SMAD4","ARID1A","RNF43","TGFBR2","GNAS","BRCA1","BRCA2","PALB2",
           "ATM","KMT2C","KDM6A","ACVR1B","MYC","AKT2","ERBB2","MET","SOX9","GATA6","HNF1A","PTEN",
           "STK11","NOTCH1","FBXW7","RBM10","MAP2K4"}

# ---- panels ----
fs = json.load(open(f"{D}/paad_featsel_panels.json"))
PANELS = {"ours-6": fs["ours"]}
for k in ("LASSO-Cox","Univariate-Cox","Random-Forest","RFE","FBED","SES"):
    key = next((x for x in fs if x.startswith(k)), None)
    if key: PANELS[f"{k}-6"] = fs[key]
PANELS["pathway4split-5"] = pd.read_csv(f"{D}/paad_pathway4split_panel20.tsv")["gene"].tolist()
# 07_benchmark_signatures.py defines the published sigs as a MID-LINE `SIGS={...}` on the
# EXT=...;LMK=...;SIGS={...} line, then a separate line merges "ours" in. Match the literal
# anywhere on a line, skipping the one that carries "ours".
for ln in open(f"{D}/07_benchmark_signatures.py"):
    m = re.search(r"SIGS=(\{.*\})", ln)
    if m and '"ours"' not in m.group(1) and "'ours'" not in m.group(1):
        for kk, vv in eval(m.group(1)).items(): PANELS[kk] = vv
        break
KIND = {"ours-6": "ours", "pathway4split-5": "pathway4split"}
for k in PANELS:
    if k not in KIND:
        KIND[k] = "FS-method" if any(k.startswith(x) for x in
                  ("LASSO","Univariate","Random-Forest","RFE","FBED","SES")) else "published"

# ---- data ----
clin = pd.read_csv(f"{D}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{D}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split=="train"].case_submitter_id if s in clin.index]
UN = [s for s in sp[sp.split=="unseen"].case_submitter_id if s in clin.index]
tx = pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t")
tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx = tx[[c for c in tx.columns if c in clin.index]]
ttr = clin.loc[TR,"time"].values.astype(float); etr = clin.loc[TR,"event"].astype(int).values
ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr,1e-3,None))
COH = {}
for nm in ("GSE71729","PACA_AU","GSE62452"):
    E = pd.read_csv(f"{D}/external_data/{nm}/expr_symbol.tsv", sep="\t", index_col=0)
    E.columns = E.columns.astype(str); E = E[~E.index.duplicated(keep="first")]
    c = pd.read_csv(f"{D}/external_data/{nm}/clinical_os.tsv", sep="\t", index_col=0); c.index = c.index.astype(str)
    ids = [s for s in c.index if s in E.columns]
    COH[nm] = (E, ids, c.loc[ids,"time"].values.astype(float), c.loc[ids,"event"].astype(int).values)

# ---- KEGG biology ----
def load_gmt(f):
    s={}
    for ln in open(f):
        c=ln.rstrip("\n").split("\t"); s[c[0]]=set(g for g in c[2:] if g and g!="NA")
    return s
kegg = load_gmt(KEGG); universe = set(tx.index)
cancer_genes = set().union(*[gs for nm,gs in kegg.items() if nm.split("_")[0] in CANCER_KEGG]) & universe
hdr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0); idxc = hdr.columns[0]
col_of = {c.split(" (")[0]: c for c in hdr.columns[1:]}
def enrich(genes):
    G=set(genes)&universe; M,N=len(universe),len(G); rows=[]
    for name,gs in kegg.items():
        s=gs&universe; k=len(G&s)
        if k<2: continue
        rows.append((name,hypergeom.sf(k-1,M,len(s),N)))
    n_enr=0
    if rows:
        rows.sort(key=lambda x:x[1]); mm=len(rows)
        q=np.minimum.accumulate([r[1]*mm/(i+1) for i,r in enumerate(rows)][::-1])[::-1].clip(0,1)
        n_enr=int((q<0.10).sum())
    supp=round(len(set(genes)&(cancer_genes|DRIVERS|set(g for g in genes if g in universe)))/max(1,len(genes)),3)
    # support = fraction in an enriched/cancer/driver set (recompute enriched-overlap)
    enr_genes=set()
    if rows:
        for (name,p),qq in zip(rows,q):
            if qq<0.10: enr_genes|=(kegg[name]&G)
    supp=round(len(set(genes)&(enr_genes|cancer_genes|DRIVERS))/max(1,len(genes)),3)
    return n_enr, supp
def depmap(genes):
    mp=[g for g in genes if g in col_of]
    if not mp: return np.nan
    cr=pd.read_csv(f"{DM}/CRISPRGeneEffect.csv",usecols=[idxc]+[col_of[g] for g in mp],index_col=idxc)
    return round(float((cr.mean(0)<-0.5).mean()),3)

def rv(v):
    v=np.asarray(v,float); o=np.full(len(v),.5); k=~np.isnan(v)
    if k.sum()<3: return o
    o[k]=(pd.Series(v[k]).rank(method="average").values-1)/(k.sum()-1); return o
def F(E,s,g):
    av=set(E.index)
    return np.column_stack([rv(pd.to_numeric(E.loc[x,s],errors="coerce").astype(float).values) if x in av else np.full(len(s),.5) for x in g])
def auc(t,e,s,T=LMK):
    y=np.where((e==1)&(t<=T),1,np.where(t>T,0,np.nan)); k=~np.isnan(y); yy=y[k].astype(int)
    return roc_auc_score(yy,s[k]) if len(set(yy))>=2 else np.nan

def run(name,genes):
    use=[g for g in genes if g in tx.index and tx.loc[g,TR].nunique()>1]
    if not use: return None
    mdl=CGB(n_estimators=N_EST,learning_rate=LR,random_state=SEED).fit(F(tx,TR,use),ytr)
    ne,supp=enrich(use); fd=depmap(use)
    row=dict(panel=name,kind=KIND.get(name,"?"),n_genes=len(use),frac_dep=fd,kegg_support=supp,n_enriched=ne)
    cs=[]
    for nm,(E,ids,t,e) in COH.items():
        s=mdl.predict(F(E,ids,use)); C=concordance_index(t,-s,e); cs.append(C)
        sz=(s-s.mean())/(s.std() or 1)
        r=CoxPHFitter().fit(pd.DataFrame({"s":sz,"time":t,"event":e}),"time","event").summary.loc["s"]
        a=auc(t,e,s)
        row[f"C_{nm}"]=round(C,3); row[f"AUC_{nm}"]=round(a,3) if a==a else np.nan
        row[f"HR_{nm}"]=round(float(r["exp(coef)"]),2); row[f"p_{nm}"]=round(float(r["p"]),4)
        row[f"miss_{nm}"]=len([g for g in use if g not in set(E.index)])
    row["mean_external_C"]=round(float(np.mean(cs)),3)
    return row

rows=[run(k,v) for k,v in PANELS.items()]
rng=np.random.default_rng(SEED)
var=tx[TR].var(axis=1).sort_values(ascending=False)
pool0=[g for g in var.head(1000).index if all(g in COH[n][0].index for n in COH)]
nul=[run(f"__r{i}",list(rng.choice(pool0,6,replace=False))) for i in range(30)]
nul=[r for r in nul if r]
rows.append(dict(panel="random-6 (null, mean of 30)",kind="null",n_genes=6,
    frac_dep=np.nan,kegg_support=np.nan,n_enriched=np.nan,
    **{f"C_{n}":round(np.mean([r[f'C_{n}'] for r in nul]),3) for n in COH},
    mean_external_C=round(np.mean([r["mean_external_C"] for r in nul]),3)))

out=pd.DataFrame([r for r in rows if r]).sort_values("mean_external_C",ascending=False)
out.to_csv(f"{D}/paad_consolidated.tsv",sep="\t",index=False)
pd.set_option("display.width",320)
show=["panel","kind","n_genes","C_GSE71729","C_PACA_AU","C_GSE62452","mean_external_C","frac_dep","kegg_support","n_enriched"]
print(out[show].to_string(index=False))
print("\nsaved -> paad_consolidated.tsv")
