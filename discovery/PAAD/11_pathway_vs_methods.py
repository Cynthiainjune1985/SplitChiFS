"""STEP 11 -- Rank the pathway4split panels against the 6 feature-selection methods and the
published HCC signatures, with survival metrics AND biological/functional support side by side.

Panels are reused verbatim from paad_featsel_panels.json (step 10) plus the two
lihc_pathway4split panels, so nothing is re-selected and the tables stay comparable.
Every panel is trained on the same 127 TCGA-PAAD TRAIN cases through the identical
CGB-on-within-cohort-rank model and validated on the held-out 20% and both external cohorts.

Coverage is reported, not hidden: feats() imputes a missing gene to rank 0.5, so `miss_*`
records how many panel genes were absent from each cohort matrix.

Output: paad_pathway_vs_methods.tsv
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
DRIVERS = {"KRAS","TP53","CDKN2A","SMAD4","ARID1A","RNF43","TGFBR2","GNAS","BRCA1","BRCA2",
           "PALB2","ATM","KMT2C","KDM6A","ACVR1B","MYC","AKT2","ERBB2","MET","SOX9","GATA6",
           "HNF1A","PTEN","STK11","NOTCH1","FBXW7","RBM10","MAP2K4"}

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
    c = pd.read_csv(f"{D}/external_data/{nm}/clinical_os.tsv", sep="\t", index_col=0)
    c.index = c.index.astype(str)
    ids = [s for s in c.index if s in E.columns]
    COH[nm] = (E, ids, c.loc[ids,"time"].values.astype(float), c.loc[ids,"event"].astype(int).values)
    print(f"  {nm}: n={len(ids)} events={int(COH[nm][3].sum())}")

PANELS = json.load(open(f"{D}/paad_featsel_panels.json"))
# published PDAC signatures: the SIGS literal with signatures is on the line that has
# 'SIGS={' followed by a signature name (the later 'SIGS={"ours"...}' line just merges ours in).
import re as _re
_pub={}
for _ln in open(f"{D}/07_benchmark_signatures.py"):
    if _ln.lstrip().startswith("SIGS={") and '"ours"' not in _ln and "'ours'" not in _ln:
        _m=_re.search(r"SIGS=(\{.*\})", _ln)
        if _m: _pub=eval(_m.group(1)); break
print(f"published signatures: {list(_pub)}")
for _k,_v in _pub.items():
    PANELS.setdefault(_k,_v)
for tag, f in (("pathway4split-5", "paad_pathway4split_panel20.tsv"),):
    if os.path.exists(f"{D}/{f}"):
        PANELS[tag] = pd.read_csv(f"{D}/{f}")["gene"].tolist()
FSM = {"LASSO-Cox-6","Univariate-Cox-6","Random-Forest-6","RFE-6","FBED-6","SES-6"}
kind = lambda k: ("pathway4split" if k.startswith("pathway4split")
                  else "ours" if k.startswith("ours") else "FS-method" if k in FSM else "published")

def load_gmt(f):
    s = {}
    for ln in open(f):
        c = ln.rstrip("\n").split("\t"); s[c[0]] = set(g for g in c[2:] if g and g != "NA")
    return s
kegg = load_gmt(KEGG); universe = set(tx.index)
cancer_genes = set().union(*[gs for nm,gs in kegg.items() if nm.split("_")[0] in CANCER_KEGG]) & universe
hdr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0); idxc = hdr.columns[0]
col_of = {c.split(" (")[0]: c for c in hdr.columns[1:]}

def ora_support(genes):
    G = set(genes) & universe; M, N = len(universe), len(G); rows = []
    for name, gs in kegg.items():
        s = gs & universe; k = len(G & s)
        if k < 2: continue
        rows.append((name, hypergeom.sf(k-1, M, len(s), N), G & s))
    enr = set()
    if rows:
        rows.sort(key=lambda x: x[1]); mm = len(rows)
        q = np.minimum.accumulate([r[1]*mm/(i+1) for i,r in enumerate(rows)][::-1])[::-1].clip(0,1)
        for (nm,p,ov),qq in zip(rows,q):
            if qq < 0.10: enr |= ov
    return round(len(set(genes) & (enr | cancer_genes | DRIVERS)) / max(1,len(genes)), 3)

def depmap(genes):
    mp = [g for g in genes if g in col_of]
    if not mp: return 0, np.nan, np.nan
    cr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", usecols=[idxc]+[col_of[g] for g in mp], index_col=idxc)
    cr.columns = mp; eff = cr.mean(0)
    return len(mp), round(float(eff.mean()),3), round(float((eff < -0.5).mean()),3)

def rv(v):
    v = np.asarray(v,float); o = np.full(len(v),0.5); k = ~np.isnan(v)
    if k.sum() < 3: return o
    o[k] = (pd.Series(v[k]).rank(method="average").values-1)/(k.sum()-1); return o
def F(E,s,g):
    av = set(E.index)
    return np.column_stack([rv(pd.to_numeric(E.loc[x,s],errors="coerce").astype(float).values)
                            if x in av else np.full(len(s),0.5) for x in g])
def auc_at(t,e,s,T=LMK):
    y = np.where((e==1)&(t<=T),1,np.where(t>T,0,np.nan)); k = ~np.isnan(y)
    yy = y[k].astype(int)
    return roc_auc_score(yy,s[k]) if len(set(yy))>=2 else np.nan

rows = []
for name, raw in PANELS.items():
    use = [g for g in raw if g in tx.index and tx.loc[g,TR].nunique() > 1]
    if not use: continue
    mdl = CGB(n_estimators=N_EST, learning_rate=LR, random_state=SEED).fit(F(tx,TR,use), ytr)
    nmap, meff, fdep = depmap(use)
    row = dict(panel=name, kind=kind(name), n_genes=len(use),
               frac_dep=fdep, mean_effect=meff, kegg_support=ora_support(use),
               n_drivers=len(set(use) & DRIVERS))
    def ev(E,ids,t,e,tag):
        s = mdl.predict(F(E,ids,use)); C = concordance_index(t,-s,e)
        sz = (s-s.mean())/(s.std() or 1)
        r = CoxPHFitter().fit(pd.DataFrame({"s":sz,"time":t,"event":e}),"time","event").summary.loc["s"]
        a = auc_at(t,e,s)
        row[f"C_{tag}"] = round(C,3); row[f"AUC24_{tag}"] = round(a,3) if a==a else np.nan
        row[f"HR_{tag}"] = round(float(r["exp(coef)"]),2); row[f"p_{tag}"] = float(r["p"])
        row[f"miss_{tag}"] = len([g for g in use if g not in set(E.index)])
        return C
    ev(tx,UN,clin.loc[UN,"time"].values.astype(float),clin.loc[UN,"event"].astype(int).values,"unseen")
    cs = [ev(COH[n][0],COH[n][1],COH[n][2],COH[n][3],n) for n in COH]
    row["mean_external_C"] = round(float(np.mean(cs)),3)
    rows.append(row)

out = pd.DataFrame(rows).sort_values("mean_external_C", ascending=False)
out.to_csv(f"{D}/paad_pathway_vs_methods.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
show = ["panel","kind","n_genes","C_unseen","C_GSE71729","C_PACA_AU","mean_external_C",
        "AUC24_GSE71729","AUC24_PACA_AU","frac_dep","mean_effect","kegg_support","n_drivers"]
print(); print(out[show].to_string(index=False))
bad = out[[c for c in out.columns if c.startswith("miss_")]].sum(axis=1)
if (bad>0).any():
    print("\npanels with genes absent from a cohort matrix (imputed to rank 0.5):")
    print(out.loc[bad>0, ["panel"]+[c for c in out.columns if c.startswith("miss_")]].to_string(index=False))
print("\nsaved -> paad_pathway_vs_methods.tsv")
