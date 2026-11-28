"""DepMap + KEGG(melanoma) + prognostic characterisation of ALL panels: ours, pathway-4split,
ALL published melanoma signatures (incl. the commercial DecisionDx-31GEP) and naive/random.

SKCM analogue of Rep/KIRC/kirc_pathway4split_function.py. Panels are taken as-given (no
re-selection) and pushed through the IDENTICAL CGB-on-rank pipeline: train on the TCGA-SKCM
80% fold, validate on the held-out 20% + GSE65904 (DSS) + GSE54467 (MSS) + GSE19234 (OS).

NOTE: these are the REBUILT (Xena) numbers -- see README.md. SKCM is a VALIDATED cancer in
the manuscript and validates in the rebuild too.

Outputs: skcm_pathway4split_depmap.tsv, skcm_pathway4split_pathway.tsv,
         skcm_pathway4split_ranking.tsv
Env: python
"""
import os, warnings
import numpy as np, pandas as pd
from scipy.stats import hypergeom
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
warnings.filterwarnings("ignore")
D = os.path.dirname(os.path.abspath(__file__)); EXTD = f"{D}/external_data"
DM = "/UPSTREAM/fs/depmap"
GMT = "/UPSTREAM/MS/biomarkerRep/DrugAnchored/pathway/kegg_hsa.gmt"
CANCER_KEGG = ("hsa05200","hsa05202","hsa04010","hsa04151","hsa04115","hsa04110","hsa04310",
               "hsa04350","hsa04520","hsa04068","hsa04210","hsa05218","hsa04612")   # +melanoma, antigen presentation
DRIVERS = {"BRAF","NRAS","NF1","TP53","CDKN2A","PTEN","KIT","RAC1","ARID2","PPP6C","IDH1","MAP2K1",
           "RB1","TERT","KRAS","HRAS","CTNNB1","MITF","B2M","JAK1","JAK2","HLA-A","HLA-B","STK19","GNAQ","GNA11"}
EXTNAMES = ["GSE65904", "GSE54467", "GSE19234"]; SEED = 42
np.random.seed(SEED)

PANELS = {
 "ours-25 (MS panel)": pd.read_csv(f"{D}/_manuscript_reference/final_panel.tsv", sep="\t")["gene"].tolist(),
 "ours-24 (re-derived)": pd.read_csv(f"{D}/final_panel.tsv", sep="\t")["gene"].tolist(),
 "DecisionDx-31GEP": ["BAP1","MGP","SPP1","CXCL14","CLCA2","S100A8","BTG1","SAP130","ARG1","KRT6B","GJA1","ID2","EIF1B","S100A9","CRABP2","KRT14","ROBO1","RBM23","TACSTD2","DSC1","SPRR1B","TRIM29","AQP3","TYRP1","PPL","LTA4H","CST6"],
 "TIS-18": ["PSMB10","HLA-DQA1","HLA-DRB1","CMKLR1","HLA-E","NKG7","CD8A","CCL5","CXCL9","CD27","CXCR6","IDO1","STAT1","TIGIT","LAG3","CD274","PDCD1LG2","CD276"],
 "Ayers-IFNg-10": ["IFNG","STAT1","CCR5","CXCL9","CXCL10","CXCL11","IDO1","PRF1","GZMA","HLA-DRA"],
 "Ferr-Ping-10": ["CYBB","IFNG","FBXW7","ARNTL","PROM2","GPX2","JDP2","SLC7A5","TUBE1","HAMP"],
 "Ferr-Xu-8": ["CHAC1","CS","PML","GCH1","TFAP2C","NOX4","ALOX12B","GPX2"],
 "Immune-Wang-5": ["IFITM1","TNFSF13B","APOBEC3G","CCL8","KLRK1"],
}
for tag in ("20", "10"):
    f = f"{D}/skcm_pathway4split_panel{tag}.tsv"
    if os.path.exists(f): PANELS[f"pathway-4split-{tag}"] = pd.read_csv(f).gene.tolist()
KIND = {k: ("pathway-4split" if k.startswith("pathway-4split") else
            "deployed(MS)" if "MS panel" in k else
            "deployed(rebuilt)" if k.startswith("ours") else "published") for k in PANELS}
PANELS = {k: list(dict.fromkeys(v)) for k, v in PANELS.items()}
allg = sorted(set(g for v in PANELS.values() for g in v))

# ---- DepMap (pan + Cervix) ----
hdr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0); idx = hdr.columns[0]
col_of = {c.split(" (")[0]: c for c in hdr.columns[1:]}
cols = [idx] + [col_of[g] for g in allg if g in col_of]
crispr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", usecols=cols, index_col=idx); crispr.columns = [c.split(" (")[0] for c in crispr.columns]
m = pd.read_csv(f"{DM}/Model.csv"); mid = [c for c in m.columns if c in ("ModelID","depmap_id")][0]; m = m.set_index(mid)
cvx = m.index[m["OncotreeLineage"] == "Skin"]
def summ(genes, ids):
    ce = crispr.reindex(ids)[[g for g in genes if g in crispr.columns]]; per = ce.mean(0).dropna()
    return dict(mapped=len(per), mean_effect=round(float(per.mean()), 3) if len(per) else np.nan,
                frac_dep=round(float((per < -0.5).mean()), 3) if len(per) else np.nan)
dep = []
for name, genes in PANELS.items():
    a = summ(genes, crispr.index); b = summ(genes, cvx)
    dep.append(dict(panel=name, kind=KIND[name], n=len(genes), mapped=a["mapped"],
                    mean_effect_pan=a["mean_effect"], frac_dep_pan=a["frac_dep"],
                    mean_effect_skin=b["mean_effect"], frac_dep_skin=b["frac_dep"]))
DEP = pd.DataFrame(dep).sort_values("frac_dep_pan", ascending=False)
DEP.to_csv(f"{D}/skcm_pathway4split_depmap.tsv", sep="\t", index=False)

# ---- KEGG(cervical) ORA ----
sets = {}
for ln in open(GMT):
    c = ln.rstrip("\n").split("\t"); sets[c[0]] = set(g for g in c[2:] if g and g != "NA")
universe = set(str(x) for x in pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t", usecols=["gene_name"]).gene_name if str(x) != "nan")
cancer_genes = set().union(*[gs for nm, gs in sets.items() if nm.split("_")[0] in CANCER_KEGG]) & universe
def ora(genes):
    G = set(genes) & universe; M_ = len(universe); N = len(G); rows = []
    for name, gs in sets.items():
        s = gs & universe; k = len(G & s)
        if k < 2: continue
        rows.append({"pathway": name, "p": hypergeom.sf(k - 1, M_, len(s), N), "genes": G & s})
    df = pd.DataFrame(rows).sort_values("p") if rows else pd.DataFrame(columns=["pathway","p","genes"])
    if len(df):
        mm = len(df); df["q"] = (df["p"].values * mm / (np.arange(len(df)) + 1)).clip(0, 1)
        df["q"] = np.minimum.accumulate(df["q"].values[::-1])[::-1]
    return df
pw = []
for name, genes in PANELS.items():
    df = ora(genes); sig = df[df["q"] < 0.10] if len(df) else df
    enr = set()
    for gg in sig["genes"]: enr |= set(gg)
    drv = sorted(set(genes) & DRIVERS); supported = set(genes) & (enr | cancer_genes | DRIVERS)
    pw.append(dict(panel=name, kind=KIND[name], n=len(genes),
                   n_enriched=int((df["q"] < 0.10).sum()) if len(df) else 0,
                   min_q=round(float(df["q"].min()), 4) if len(df) else np.nan,
                   n_cancer_pathway_genes=len(set(genes) & cancer_genes),
                   n_drivers=len(drv), drivers=",".join(drv),
                   biological_support=round(len(supported) / max(1, len(genes)), 3)))
PW = pd.DataFrame(pw).sort_values("biological_support", ascending=False)
PW.to_csv(f"{D}/skcm_pathway4split_pathway.tsv", sep="\t", index=False)

# ---- prognostic ----
def rank_vec(v):
    v = np.asarray(v, float); o = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1); return o
def feats(E, s, g):
    av = set(E.index)
    return np.column_stack([rank_vec(pd.to_numeric(E.loc[x, s], errors="coerce").astype(float).values) if x in av else np.full(len(s), 0.5) for x in g])
clin = pd.read_csv(f"{D}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{D}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"].case_submitter_id if s in clin.index]
tx = pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t"); tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx = tx[[c for c in tx.columns if c in clin.index]]
ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
COH = [("UNSEEN", tx, UN, clin.loc[UN, "time"].values, clin.loc[UN, "event"].astype(int).values)]
for nm in EXTNAMES:
    ef = f"{EXTD}/{nm}/expr_symbol.tsv"
    if not os.path.exists(ef): continue
    e = pd.read_csv(ef, sep="\t", index_col=0); e = e[~e.index.duplicated(keep="first")]
    cl = pd.read_csv(f"{EXTD}/{nm}/clinical_os.tsv", sep="\t", index_col=0)
    e.columns = e.columns.astype(str); cl.index = cl.index.astype(str)
    ss = [x for x in cl.index if x in e.columns]
    COH.append((nm, e, ss, cl.loc[ss, "time"].values.astype(float), cl.loc[ss, "event"].astype(int).values))
crows = []
for name, genes in PANELS.items():
    use = [g for g in genes if g in tx.index and tx.loc[g, TR].nunique() > 1]
    if not use: continue
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, use), ytr)
    per = {cn: round(concordance_index(np.asarray(t, float), -mdl.predict(feats(ex, ss, use)), np.asarray(e, int)), 3)
           for cn, ex, ss, t, e in COH}
    ext = [per[c] for c in EXTNAMES if c in per]
    crows.append(dict(panel=name, n_used=len(use), **per, meanC_ext=round(float(np.mean(ext)), 3)))
C = pd.DataFrame(crows)
R = (C.merge(DEP[["panel","kind","n","mapped","frac_dep_pan","frac_dep_skin"]], on="panel")
       .merge(PW[["panel","biological_support","n_drivers"]], on="panel"))
R = R.merge(PW[["panel","n_enriched","min_q"]], on="panel")
R = R[["panel","kind","n","mapped","frac_dep_pan","frac_dep_skin","n_enriched","min_q","biological_support",
       "meanC_ext","UNSEEN"] + [c for c in EXTNAMES if c in R.columns]].sort_values("meanC_ext", ascending=False)
R.to_csv(f"{D}/skcm_pathway4split_ranking.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print("=== SKCM panels ranked by mean external C (GSE44001 + GSE52903) ===")
print(R.to_string(index=False))
print("\n=== by KEGG(melanoma) support ===")
print(R.sort_values("biological_support", ascending=False)[["panel","kind","biological_support","frac_dep_pan","meanC_ext"]].to_string(index=False))
print("\nsaved -> skcm_pathway4split_depmap.tsv, skcm_pathway4split_pathway.tsv, skcm_pathway4split_ranking.tsv")
