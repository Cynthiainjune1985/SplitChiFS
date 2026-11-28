"""STEP 25 -- DepMap + KEGG functional characterisation of the hybrid-6+top14 panel,
compared to ours-20, the published gold-standard signatures, and the 6 FS methods.
Reuses 13 (DepMap CRISPR dependency) + 14 (KEGG ORA biological support) logic.
Output: hybrid_depmap.tsv, hybrid_pathway.tsv
"""
import os, json, warnings
import numpy as np, pandas as pd
from scipy.stats import hypergeom
warnings.filterwarnings("ignore")
DIR = os.path.dirname(os.path.abspath(__file__))
DM = "/UPSTREAM/fs/depmap"
GMT = "/UPSTREAM/MS/biomarkerRep/DrugAnchored/pathway/kegg_hsa.gmt"
CANCER_KEGG = ("hsa05200","hsa05202","hsa04010","hsa04151","hsa04115","hsa04110","hsa04310","hsa04350","hsa04520","hsa04068","hsa04210","hsa05224")
DRIVERS = {"TP53","PIK3CA","GATA3","MAP3K1","CDH1","PTEN","ERBB2","ESR1","MYC","CCND1","RB1","BRCA1","BRCA2","AKT1","FOXA1","MAP2K4","NCOR1","KMT2C","ARID1A","NF1","RUNX1","CBFB","TBX3","PIK3R1","CDKN1B","MKI67","AURKA","PGR","BCL2"}

PANELS = json.load(open(f"{DIR}/featsel_panels.json"))
HALLMARK6 = ["CYP27A1","ERRFI1","NEFH","PDP1","SERPINA1","TFPI2"]
o = pd.read_csv(f"{DIR}/final_panel.tsv", sep="\t")
ours_ranked = o.reindex(o.coef.abs().sort_values(ascending=False).index).gene.tolist()
PANELS["hybrid-6+top14"] = list(dict.fromkeys(HALLMARK6 + ours_ranked[:14]))

KIND = {"hybrid-6+top14":"hybrid","ours-20":"deployed",
        "LASSO-Cox":"FS-method","Univariate-Cox":"FS-method","Random-Forest":"FS-method","RFE":"FS-method","FBED":"FS-method","SES":"FS-method",
        "EndoPredict-8":"published","Oncotype-16":"published","PAM50":"published","MKI67-only":"published",
        "CCP/Prolaris-31":"published","Mammostrat-5":"published","MammaPrint-70":"published"}
USE = [k for k in KIND if k in PANELS]
PANELS = {k: PANELS[k] for k in USE}
allg = sorted(set(g for v in PANELS.values() for g in v))

# ============ DepMap ============
hdr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0); idx = hdr.columns[0]
col_of = {c.split(" (")[0]: c for c in hdr.columns[1:]}
cols = [idx] + [col_of[g] for g in allg if g in col_of]
crispr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", usecols=cols, index_col=idx); crispr.columns = [c.split(" (")[0] for c in crispr.columns]
m = pd.read_csv(f"{DM}/Model.csv"); mid = [c for c in m.columns if c in ("ModelID","depmap_id")][0]; m = m.set_index(mid)
breast = m.index[m["OncotreeLineage"] == "Breast"]
def summ(genes, ids):
    ce = crispr.reindex(ids)[[g for g in genes if g in crispr.columns]]; per = ce.mean(0).dropna()
    return dict(mapped=len(per), mean_effect=round(float(per.mean()), 3) if len(per) else np.nan,
                frac_dep=round(float((per < -0.5).mean()), 3) if len(per) else np.nan)
dep = []
for name, genes in PANELS.items():
    a = summ(genes, crispr.index); b = summ(genes, breast)
    dep.append(dict(panel=name, kind=KIND[name], n=len(genes), mapped=a["mapped"],
                    mean_effect_pan=a["mean_effect"], frac_dep_pan=a["frac_dep"],
                    mean_effect_breast=b["mean_effect"], frac_dep_breast=b["frac_dep"]))
DEP = pd.DataFrame(dep).sort_values("frac_dep_pan", ascending=False)
DEP.to_csv(f"{DIR}/hybrid_depmap.tsv", sep="\t", index=False)

# ============ KEGG ORA (biomarkerRep method) ============
def load_kegg():
    s = {}
    for ln in open(GMT):
        c = ln.rstrip("\n").split("\t"); s[c[0]] = set(g for g in c[2:] if g and g != "NA")
    return s
sets = load_kegg()
universe = set(x for x in pd.read_csv(f"{DIR}/blca_log2tpm.tsv", sep="\t", usecols=["gene_name"]).gene_name.astype(str) if x and x != "nan")
cancer_sets = [gs for nm, gs in sets.items() if nm.split("_")[0] in CANCER_KEGG]
cancer_genes = (set().union(*cancer_sets) if cancer_sets else set()) & universe
def ora(genes):
    G = set(genes) & universe; M = len(universe); N = len(G)
    if N == 0: return pd.DataFrame(columns=["pathway","q","genes"])
    rows = []
    for name, gs in sets.items():
        s = gs & universe; k = len(G & s)
        if k < 2: continue
        rows.append({"pathway": name, "p": hypergeom.sf(k - 1, M, len(s), N), "genes": G & s})
    df = pd.DataFrame(rows).sort_values("p") if rows else pd.DataFrame(columns=["pathway","p","genes"])
    if len(df):
        mm = len(df); df["q"] = (df["p"].values * mm / (np.arange(len(df)) + 1)).clip(0, 1)
        df["q"] = np.minimum.accumulate(df["q"].values[::-1])[::-1]
    return df
pw = []
for name, genes in PANELS.items():
    genes = list(dict.fromkeys(genes)); df = ora(genes)
    sig = df[df["q"] < 0.10] if len(df) else df
    enr = set()
    for gg in sig["genes"]: enr |= set(gg)
    drv = sorted(set(genes) & DRIVERS)
    supported = set(genes) & (enr | cancer_genes | DRIVERS)
    pw.append(dict(panel=name, kind=KIND[name], n=len(genes),
                   n_enriched=int((df["q"] < 0.10).sum()) if len(df) else 0,
                   min_q=round(float(df["q"].min()), 4) if len(df) else np.nan,
                   n_cancer_pathway_genes=len(set(genes) & cancer_genes),
                   n_drivers=len(drv), drivers=",".join(drv),
                   biological_support=round(len(supported) / max(1, len(genes)), 3)))
PW = pd.DataFrame(pw).sort_values("biological_support", ascending=False)
PW.to_csv(f"{DIR}/hybrid_pathway.tsv", sep="\t", index=False)

pd.set_option("display.width", 240)
print("=== DepMap CRISPR dependency (frac_dep = fraction of panel genes with mean effect < -0.5) ===")
print(DEP.to_string(index=False))
print("\n=== KEGG pathway biological support (fraction of genes in enriched/cancer-pathway/driver set) ===")
print(PW[["panel","kind","n","biological_support","n_enriched","min_q","n_drivers","drivers"]].to_string(index=False))
print("\nsaved -> hybrid_depmap.tsv, hybrid_pathway.tsv")
