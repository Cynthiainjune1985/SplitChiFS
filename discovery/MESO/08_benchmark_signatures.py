"""MESO standardized two-direction benchmark (same format as KIRC/LIHC/SKCM/...).
Direction 1: their genes -> OUR CGB (ComponentwiseGB on within-cohort RANK features,
             trained on MESOMICS train; eval Harrell C on each cohort).
Direction 2: OUR genes vs published MPM signatures under their gene-agnostic scoring
             methods (mean_z, cox_weighted, pc1, centroid_corr).
Panels: ours-13, FrontOnc3, Chen5, iScience6, Frontiers6, Karger10, Immune5, naive-13, random-13.
External cohorts (fully external to MESOMICS training): Bueno, NCI, TCGA.
mean_ext = mean C over those three.

PUBLIC-RELEASE REDACTION: this upstream script originally also loaded the access-restricted
NCARD cohort (n=56, internal reporting only). That loader and its cohort entry were removed
for public release. No result in RESULTS_SUMMARY.md derives from this script's output. MESOMICS_unseen (held-out 20%) also reported.
Output: meso_signature_benchmark.tsv, meso_method_matched.tsv
"""
import os, warnings
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
warnings.filterwarnings("ignore")

DIR = os.path.dirname(os.path.abspath(__file__))
GEOUR = "/mnt/data/cynthia/MESOMICS_data/ge-our_expression"
LMK = 12.0

bueno_ann = pd.read_csv(f"{GEOUR}/BUENO/salmon.merged.gene_tpm.tsv", sep="\t", usecols=["gene_id","gene_name"])
bueno_ann["ensg_base"] = bueno_ann["gene_id"].str.split(".").str[0]
sym2ensg = {}
for _, r in bueno_ann.iterrows():
    s = str(r["gene_name"]) if pd.notna(r["gene_name"]) else ""
    if s and s not in sym2ensg: sym2ensg[s] = r["ensg_base"]
OV = {"CPXM2":"ENSG00000121898","CDC20":"ENSG00000117399","UBE2C":"ENSG00000175063","COL14A1":"ENSG00000187955",
 "ALDH1A1":"ENSG00000165092","TSPAN7":"ENSG00000156298","SPON1":"ENSG00000262655","DKK1":"ENSG00000107984","AC006064.4":"ENSG00000269968",
 "LSM6":"ENSG00000164167","GZMB":"ENSG00000100453","HJURP":"ENSG00000123485","CDH2":"ENSG00000170558","CKS2":"ENSG00000123975",
 "KIF11":"ENSG00000138160","KIF18B":"ENSG00000186185","LOX":"ENSG00000113083","IRF9":"ENSG00000213928","USP18":"ENSG00000184979",
 "COL4A1":"ENSG00000187498","ITGA5":"ENSG00000161638","FN1":"ENSG00000115414","ITGB1":"ENSG00000150093","COL5A1":"ENSG00000130635",
 "ALDH2":"ENSG00000111275","KIF20A":"ENSG00000112984","ADH1B":"ENSG00000196616","SDC1":"ENSG00000115884","VCAN":"ENSG00000038427",
 "CDK1":"ENSG00000170312","TOP2A":"ENSG00000131747","CCNB2":"ENSG00000157456","NUSAP1":"ENSG00000137804","AURKA":"ENSG00000087586",
 "CEP55":"ENSG00000138180","ASPM":"ENSG00000066279","INHBA":"ENSG00000122641","CAT":"ENSG00000121691","SORT1":"ENSG00000134243",
 "TNFSF13B":"ENSG00000102524","BIRC5":"ENSG00000089685","COL7A1":sym2ensg.get("COL7A1"),"OXTR":sym2ensg.get("OXTR"),
 "PKP3":sym2ensg.get("PKP3"),"RPRM":sym2ensg.get("RPRM")}
def rs(g): return OV.get(g) or sym2ensg.get(g, g)
PANELS = {
 "ours-13": ['AC006064.4','ALDH1A1','CDC20','COL14A1','COL7A1','CPXM2','DKK1','OXTR','PKP3','RPRM','SPON1','TSPAN7','UBE2C'],
 "FrontOnc3": ['LSM6','GZMB','HJURP'],
 "Chen5": ['CDH2','CKS2','KIF11','KIF18B','LOX'],
 "iScience6": ['IRF9','USP18','COL4A1','ITGA5','FN1','ITGB1'],
 "Frontiers6": ['COL5A1','ALDH2','KIF20A','ADH1B','SDC1','VCAN'],
 "Karger10": ['CDC20','CDK1','UBE2C','TOP2A','CCNB2','NUSAP1','KIF20A','AURKA','CEP55','ASPM'],
 "Immune5": ['INHBA','CAT','SORT1','TNFSF13B','BIRC5'],
}

def load(path):
    ex = pd.read_csv(path, sep="\t"); ex.rename(columns={ex.columns[0]:"gene_id"}, inplace=True)
    ex["ensg_base"] = ex["gene_id"].str.split(".").str[0]; return ex
def gene_row(ex, gene):
    e = rs(gene); r = None
    if "ensg_base" in ex.columns:
        m = ex[ex.ensg_base == e]
        if len(m): r = m.iloc[0]
    if r is None and "gene_name" in ex.columns:
        m = ex[ex.gene_name == gene]
        if len(m): r = m.iloc[0]
    return r
def rank_vec(v):
    v = np.asarray(v, float); o = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1); return o
def feats(ex, samples, genes, dolog):
    cols = []
    for g in genes:
        r = gene_row(ex, g)
        if r is None: cols.append(np.full(len(samples), 0.5)); continue
        v = pd.to_numeric(r[samples], errors="coerce").astype(float).values
        if dolog: v = np.log2(v + 1.0)
        cols.append(rank_vec(v))
    return np.column_stack(cols)
def zfeat(ex, samples, genes, dolog):
    cols=[]; pres=[]
    for g in genes:
        r = gene_row(ex, g)
        if r is None: cols.append(np.zeros(len(samples))); pres.append(False); continue
        v = pd.to_numeric(r[samples], errors="coerce").astype(float).values
        if dolog: v = np.log2(v+1.0)
        mu, sd = np.nanmean(v), np.nanstd(v); z=(v-mu)/(sd if sd>0 else 1.0); z[np.isnan(z)]=0.0
        cols.append(z); pres.append(True)
    return np.column_stack(cols), np.array(pres)
def C_of(s,t,e): return concordance_index(t,-s,e) if np.std(s)>0 else np.nan

# ---- cohorts (same loaders as method_matched_meso.py) ----
M_ex = load(f"{GEOUR}/MESOMICS/salmon.merged.gene_tpm.tsv")
_msrc = pd.read_csv("/mnt/data/cynthia/MESOMICS_data/test/mesomics_matrix.tsv", sep="\t", index_col=0)[["time","event"]]
_msrc.index = _msrc.index.astype(str); _msrc = _msrc[_msrc["time"]>0]
_msamp = [c for c in M_ex.columns if c not in ("gene_id","gene_name","ensg_base")]
_common = sorted(set(_msamp)&set(_msrc.index)); M_clin=_msrc.loc[_common]
_rng=np.random.default_rng(42); _ev=M_clin["event"].values
_ip=np.where(_ev==1)[0]; _ineg=np.where(_ev==0)[0]; _rng.shuffle(_ip); _rng.shuffle(_ineg)
_ntp=int(0.8*len(_ip)); _ntn=int(0.8*len(_ineg)); _idx=M_clin.index.to_numpy()
M_tr=[_idx[i] for i in np.concatenate([_ip[:_ntp],_ineg[:_ntn]])]
M_te=[_idx[i] for i in np.concatenate([_ip[_ntp:],_ineg[_ntn:]])]
B_clin = pd.read_excel(f"{GEOUR}/BUENO/Boston-Genentech_clinical_source.xlsx", sheet_name="S1b-Sample Info", engine="openpyxl", header=1)
B_clin = B_clin.rename(columns={"Tumor ID":"sample","Status":"st","Survival from surgery (years)":"yr"})
B_clin = B_clin[["sample","st","yr"]].dropna(); B_clin["sample"]=B_clin["sample"].astype(str).str.strip()
B_clin["event"]=B_clin["st"].map({"d":1,"a":0}).astype(int); B_clin["time"]=B_clin["yr"].astype(float)*12
B_clin=B_clin[B_clin["time"]>0].set_index("sample")
B_ex = load(f"{GEOUR}/BUENO/salmon.merged.gene_tpm.tsv")
nci_ex = load(f"{GEOUR}/NCI/salmon.merged.gene_tpm.tsv")
nci_clin = pd.read_csv(f"{GEOUR}/NCI/Table_S4_clic.csv", encoding="utf-8-sig"); nci_clin.columns=[c.strip() for c in nci_clin.columns]
ev="live/dead (1 = dead, 0 = alive at last contact)"; oc="Overall survival"
nci_clin = nci_clin.dropna(subset=[ev,oc]); nci_clin=nci_clin[nci_clin[oc]>0]
nci_clin["event"]=nci_clin[ev].astype(int); nci_clin["time"]=nci_clin[oc].astype(float)/30.4375; nci_clin=nci_clin.set_index("Patient_ID")
tc_ex = load(f"{GEOUR}/TCGA/TCGA-MESO.star_tpm.tsv")
tc_clin = pd.read_csv(f"{GEOUR}/TCGA/TCGA-MESO.survival.tsv", sep="\t").dropna(subset=["OS.time","OS"])
tc_clin = tc_clin[tc_clin["OS.time"]>0]; tc_clin["time"]=tc_clin["OS.time"]/30.4375; tc_clin["event"]=tc_clin["OS"].astype(int); tc_clin=tc_clin.set_index("sample")
def cs(ex,clin): return [c for c in ex.columns if c in clin.index]
COHORTS=[("MESOMICS_unseen",M_ex,M_te,M_clin,True),("Bueno",B_ex,cs(B_ex,B_clin),B_clin,True),
 ("NCI",nci_ex,cs(nci_ex,nci_clin),nci_clin,True),
 ("TCGA",tc_ex,cs(tc_ex,tc_clin),tc_clin,False)]
EXT=["Bueno","NCI","TCGA"]
ttr=M_clin.loc[M_tr,"time"].values.astype(float); etr=M_clin.loc[M_tr,"event"].astype(int).values

# ---- naive-13 + random-13 (ENSG ids; MESOMICS train) ----
samp_meta=("gene_id","gene_name","ensg_base")
Mlog=np.log2(M_ex[M_tr].apply(pd.to_numeric,errors="coerce").astype(float).values+1.0)
var=np.nanvar(Mlog,axis=1); topidx=np.argsort(var)[::-1][:1000]
ensg_all=M_ex["ensg_base"].values
def ucox_ens(i):
    v=Mlog[i]; sd=np.nanstd(v)
    if sd==0: return 0.0
    z=(v-np.nanmean(v))/sd
    try: return abs(CoxPHFitter().fit(pd.DataFrame({"z":z,"time":ttr,"event":etr}),"time","event").summary.loc["z","coef"])
    except Exception: return 0.0
sc={i:ucox_ens(i) for i in topidx}
naive=[ensg_all[i] for i in sorted(sc,key=sc.get,reverse=True)[:13]]
rng2=np.random.default_rng(42); random13=list(rng2.choice(ensg_all,13,replace=False))
PANELS["naive-13"]=list(naive); PANELS["random-13"]=list(random13)

# ---- Direction 1: their genes -> our CGB ----
rows=[]
for pn,genes in PANELS.items():
    Xtr=feats(M_ex,M_tr,genes,True)
    m=CGB(n_estimators=300,learning_rate=0.1,random_state=42).fit(Xtr,Surv.from_arrays(etr.astype(bool),ttr))
    r=dict(panel=pn,n_genes=len(genes)); cs_=[]
    for nm,ex,samp,clin,dolog in COHORTS:
        s=m.predict(feats(ex,samp,genes,dolog)); t=clin.loc[samp,"time"].values.astype(float); e=clin.loc[samp,"event"].astype(int).values
        c=C_of(s,t,e); r[f"C_{nm}"]=round(c,3)
        if nm in EXT: cs_.append(c)
    r["mean_ext"]=round(np.nanmean(cs_),3); rows.append(r)
d1=pd.DataFrame(rows).sort_values("mean_ext",ascending=False); d1.to_csv(f"{DIR}/meso_signature_benchmark.tsv",sep="\t",index=False)
pd.set_option("display.width",240,"display.max_columns",30)
print("=== Direction 1: their genes -> OUR CGB (external C; mean_ext = Bueno/NCI/TCGA) ===")
print(d1.to_string(index=False))

# ---- Direction 2: our genes vs published under their scoring methods ----
def mean_z(ex,samp,g,fit,dolog): Z,p=zfeat(ex,samp,g,dolog); return Z[:,p].mean(1) if p.any() else np.zeros(len(samp))
def fit_cox(g):
    Z,p=zfeat(M_ex,M_tr,g,True); w=np.zeros(len(g))
    for j in range(len(g)):
        if p[j]:
            try: w[j]=CoxPHFitter().fit(pd.DataFrame({"z":Z[:,j],"time":ttr,"event":etr}),"time","event").summary.loc["z","coef"]
            except Exception: pass
    return w
def cox_w(ex,samp,g,fit,dolog): Z,p=zfeat(ex,samp,g,dolog); w=fit.copy(); w[~p]=0; return Z@w
def fit_pc1(g):
    Z,p=zfeat(M_ex,M_tr,g,True); idx=np.where(p)[0]
    if len(idx)<2: return None
    Zc=Z[:,idx]-Z[:,idx].mean(0); _,_,Vt=np.linalg.svd(Zc,full_matrices=False); v=Vt[0]; sc2=Zc@v
    try:
        if CoxPHFitter().fit(pd.DataFrame({"s":(sc2-sc2.mean())/(sc2.std() or 1),"time":ttr,"event":etr}),"time","event").summary.loc["s","coef"]<0: v=-v
    except Exception: pass
    return (idx,v)
def pc1(ex,samp,g,fit,dolog):
    if fit is None: return np.zeros(len(samp))
    idx,v=fit; Z,p=zfeat(ex,samp,g,dolog); vv=v.copy(); vv[~p[idx]]=0; return Z[:,idx]@vv
def fit_cen(g):
    Z,p=zfeat(M_ex,M_tr,g,True); idx=np.where(p)[0]
    if len(idx)<2: return None
    y=np.where((etr==1)&(ttr<=LMK),1,np.where(ttr>LMK,0,np.nan)); poor=(y==1)
    if poor.sum()<3: poor=etr==1
    return (idx,Z[poor][:,idx].mean(0))
def cen(ex,samp,g,fit,dolog):
    if fit is None: return np.zeros(len(samp))
    idx,tp=fit; Z,p=zfeat(ex,samp,g,dolog); M=Z[:,idx]; cols=p[idx]; o=np.zeros(M.shape[0])
    for i in range(M.shape[0]):
        a=M[i,cols]; b=tp[cols]; o[i]=np.corrcoef(a,b)[0,1] if cols.sum()>=2 and a.std()>0 and b.std()>0 else 0.0
    return o
METHODS={"mean_z":(None,mean_z),"cox_weighted":(fit_cox,cox_w),"pc1":(fit_pc1,pc1),"centroid_corr":(fit_cen,cen)}
COMPARE=["ours-13","FrontOnc3","Chen5","iScience6","Karger10"]
mrows=[]
for mname,(ff,sf) in METHODS.items():
    for pn in COMPARE:
        g=PANELS[pn]; fit=ff(g) if ff else None; r=dict(method=mname,panel=pn); cs_=[]
        for nm,ex,samp,clin,dolog in COHORTS:
            t=clin.loc[samp,"time"].values.astype(float); e=clin.loc[samp,"event"].astype(int).values
            c=C_of(sf(ex,samp,g,fit,dolog),t,e); r[f"C_{nm}"]=round(c,3)
            if nm in EXT: cs_.append(c)
        r["mean_ext"]=round(np.nanmean(cs_),3); mrows.append(r)
d2=pd.DataFrame(mrows); d2.to_csv(f"{DIR}/meso_method_matched.tsv",sep="\t",index=False)
print("\n=== Direction 2: OUR genes vs published under their scoring methods (mean_ext C) ===")
for mname in METHODS:
    sub=d2[d2.method==mname].sort_values("mean_ext",ascending=False)
    print(f"--- {mname} ---")
    for _,r in sub.iterrows():
        print("   %-12s mean_ext=%s  (Bueno=%s NCI=%s TCGA=%s)%s"%(r.panel,r.mean_ext,r.C_Bueno,r.C_NCI,r.C_TCGA,"  <==OURS" if r.panel=="ours-13" else ""))
print("\nsaved -> meso_signature_benchmark.tsv, meso_method_matched.tsv")
