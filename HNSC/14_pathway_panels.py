"""STEP 14 -- KEGG pathway over-representation (the biomarkerRep method) for each panel.

Port of biomarkerRep/DrugAnchored/pathway/pathway_analysis.py, applied to the Rep/HNSC panels (ours-15, the 6
FS methods, best published). Per panel: KEGG hypergeometric ORA vs the measured gene universe (BH-FDR q),
overlap with a curated HNSC-driver set + KEGG cancer pathways, and a biological-support score = fraction of
panel genes in an enriched / cancer-pathway / driver set. Output: pathway_panels.tsv, pathway_enrichment.tsv
"""
import os, json, warnings
import numpy as np, pandas as pd
from scipy.stats import hypergeom
warnings.filterwarnings("ignore")
DIR=os.path.dirname(os.path.abspath(__file__)); GMT="/UPSTREAM/MS/biomarkerRep/DrugAnchored/pathway/kegg_hsa.gmt"
CANCER_KEGG=("hsa05200","hsa05202","hsa04010","hsa04151","hsa04115","hsa04110","hsa04310","hsa04350","hsa04520","hsa04068","hsa04210","hsa04330","hsa04340","hsa04512")
DRIVERS={"TP53","CDKN2A","PIK3CA","NOTCH1","NOTCH2","FAT1","KMT2D","NSD1","CASP8","AJUBA","HRAS","TGFBR2","RB1","CUL3","NFE2L2","KEAP1","EGFR","CCND1","FADD","MYC","SOX2","TP63","PTEN","HLA-A","B2M","FBXW7","TRAF3","E2F1","MYCN","CDKN2B"}
PANELS=json.load(open(f"{DIR}/hnsc_featsel_panels.json"))
import pandas as _pd, os as _os
_p=f"{DIR}/hnsc_pathway4split_panel20.tsv"
if _os.path.exists(_p): PANELS["pathway4split-6"]=_pd.read_csv(_p,sep="\t")["gene"].tolist()
USE=["ours-15","pathway4split-6","LASSO-Cox-12","Univariate-Cox-12","Random-Forest-12","RFE-12","FBED-12","SES-12",
     "Glycolysis3","HNSCCSig7","Immune6","EMT9","DAHANCA-Hypoxia15","Ayers-IFNg10"]
PANELS={k:PANELS[k] for k in USE if k in PANELS}
def load_kegg():
    s={}
    for ln in open(GMT):
        c=ln.rstrip("\n").split("\t"); s[c[0]]=set(g for g in c[2:] if g and g!="NA")
    return s
sets=load_kegg()
# universe = measured BRCA genes
tx=pd.read_csv(f"{DIR}/blca_log2tpm.tsv",sep="\t",usecols=["gene_name"]); universe=set(x for x in tx.gene_name.astype(str) if x and x!="nan")
cancer_sets=[gs for nm,gs in sets.items() if nm.split("_")[0] in CANCER_KEGG]
cancer_genes=(set().union(*cancer_sets) if cancer_sets else set())&universe
print(f"universe={len(universe)} genes | cancer-pathway genes={len(cancer_genes)} | drivers={len(DRIVERS)}")
def ora(genes):
    G=set(genes)&universe; M=len(universe); N=len(G); rows=[]
    if N==0: return pd.DataFrame(columns=["pathway","overlap","set_size","genes","p","q"])
    for name,gs in sets.items():
        s=gs&universe; k=len(G&s)
        if k<2: continue
        rows.append({"pathway":name,"overlap":k,"set_size":len(s),"genes":",".join(sorted(G&s)),"p":hypergeom.sf(k-1,M,len(s),N)})
    df=pd.DataFrame(rows).sort_values("p") if rows else pd.DataFrame(columns=["pathway","overlap","set_size","genes","p"])
    if len(df):
        m=len(df); df["q"]=(df["p"].values*m/(np.arange(len(df))+1)).clip(0,1); df["q"]=np.minimum.accumulate(df["q"].values[::-1])[::-1]
    return df
rows=[]; enr_rows=[]
for name,genes in PANELS.items():
    genes=list(dict.fromkeys(genes)); df=ora(genes); sig=df[df["q"]<0.10] if len(df) else df
    enr=set()
    for g in sig["genes"]: enr|=set(g.split(","))
    drv=sorted(set(genes)&DRIVERS); supported=set(genes)&(enr|cancer_genes|DRIVERS)
    support=len(supported)/max(1,len(genes))
    rows.append(dict(panel=name,n_genes=len(genes),n_enriched=int((df["q"]<0.10).sum()) if len(df) else 0,
                     min_q=round(float(df["q"].min()),4) if len(df) else np.nan,
                     n_cancer_pathway_genes=len(set(genes)&cancer_genes),drivers=",".join(drv),
                     biological_support=round(support,3),top_pathways=";".join(sig.head(4)["pathway"].tolist())))
    for _,r in sig.head(8).iterrows(): enr_rows.append({"panel":name,**r[["pathway","overlap","set_size","q","genes"]].to_dict()})
T=pd.DataFrame(rows).sort_values("biological_support",ascending=False); T.to_csv(f"{DIR}/pathway_panels.tsv",sep="\t",index=False)
pd.DataFrame(enr_rows).to_csv(f"{DIR}/pathway_enrichment.tsv",sep="\t",index=False)
pd.set_option("display.width",260)
print("\n=== KEGG pathway biological support per panel ===")
print(T[["panel","n_genes","biological_support","n_enriched","min_q","drivers"]].to_string(index=False))
print("\nsaved -> pathway_panels.tsv, pathway_enrichment.tsv")
