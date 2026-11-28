"""STEP 13 -- DepMap CRISPR-dependency characterisation of each panel's genes.

For ours-20, the 6 FS methods, and the best published signatures, ask: are the selected genes actual cancer
dependencies? Per panel we report (pan-cancer + Breast lineage): n genes mapped in DepMap CRISPR, mean Chronos
gene-effect, and the fraction that are dependencies (mean gene effect < -0.5) / common-essential (< -1.0).
Reads local DepMap. Output: depmap_panels.tsv, depmap_panel_genes.tsv
"""
import os, json, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
DIR=os.path.dirname(os.path.abspath(__file__)); DM="/UPSTREAM/fs/depmap"
PANELS=json.load(open(f"{DIR}/kirc_featsel_panels.json"))
USE=["ours-KIRC","ours-deployed25","LASSO-Cox","Univariate-Cox","Random-Forest","RFE","FBED","SES","Oncotype-RCC","ClearCode34","Ferroptosis-11","m6A-3"]
PANELS={k:PANELS[k] for k in USE if k in PANELS}
allg=sorted(set(g for v in PANELS.values() for g in v))
# ---- read only the needed gene columns from CRISPRGeneEffect ----
hdr=pd.read_csv(f"{DM}/CRISPRGeneEffect.csv",nrows=0); idx=hdr.columns[0]
col_of={c.split(" (")[0]:c for c in hdr.columns[1:]}
cols=[idx]+[col_of[g] for g in allg if g in col_of]
crispr=pd.read_csv(f"{DM}/CRISPRGeneEffect.csv",usecols=cols,index_col=idx); crispr.columns=[c.split(" (")[0] for c in crispr.columns]
m=pd.read_csv(f"{DM}/Model.csv"); mid=[c for c in m.columns if c in ("ModelID","depmap_id")][0]; m=m.set_index(mid)
breast=m.index[m["OncotreeLineage"]=="Kidney"]  # ccRCC lineage
print(f"DepMap CRISPR: {crispr.shape[1]} of {len(allg)} panel genes mapped | lines pan={crispr.shape[0]} kidney={crispr.reindex(breast).dropna(how='all').shape[0]}")
def summ(genes,ids):
    ce=crispr.reindex(ids)[[g for g in genes if g in crispr.columns]]
    per=ce.mean(0)  # mean gene effect per gene across cell lines
    found=per.dropna()
    return dict(n=len(genes),mapped=len(found),mean_effect=round(float(found.mean()),3) if len(found) else np.nan,
                frac_dep=round(float((found<-0.5).mean()),3) if len(found) else np.nan,
                frac_common_ess=round(float((found<-1.0).mean()),3) if len(found) else np.nan)
rows=[]; grows=[]
for name,genes in PANELS.items():
    a=summ(genes,crispr.index); b=summ(genes,breast)
    rows.append(dict(panel=name,n_genes=len(genes),mapped=a["mapped"],
                     mean_effect_pan=a["mean_effect"],frac_dep_pan=a["frac_dep"],frac_commonEss_pan=a["frac_common_ess"],
                     mean_effect_kidney=b["mean_effect"],frac_dep_kidney=b["frac_dep"]))
    ce=crispr[[g for g in genes if g in crispr.columns]]
    for g in ce.columns:
        grows.append(dict(panel=name,gene=g,mean_effect_pan=round(float(ce[g].mean()),3),
                          mean_effect_kidney=round(float(crispr.reindex(breast)[g].mean()),3),
                          dependency=("common-essential" if ce[g].mean()<-1.0 else "dependency" if ce[g].mean()<-0.5 else "non-essential")))
T=pd.DataFrame(rows).sort_values("frac_dep_pan",ascending=False); T.to_csv(f"{DIR}/depmap_panels.tsv",sep="\t",index=False)
pd.DataFrame(grows).to_csv(f"{DIR}/depmap_panel_genes.tsv",sep="\t",index=False)
pd.set_option("display.width",240)
print("\n=== DepMap dependency per panel (higher frac_dep = more of its genes are real cancer dependencies) ===")
print(T.to_string(index=False))
print("\nsaved -> depmap_panels.tsv, depmap_panel_genes.tsv")
