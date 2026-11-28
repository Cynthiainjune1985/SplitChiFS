"""DepMap + KEGG(ccRCC) + prognostic characterisation of the pathway-4split panel vs
ours-deployed25, ours-KIRC, the 6 FS methods and the published ccRCC signatures.

KIRC analogue of Rep/LGG/lgg_pathway4split_function.py, extended to also recompute the
mean external C for every panel so the full 3-metric ranking is a reproducible artifact.

Panels are taken as-given from kirc_featsel_panels.json (no re-selection) plus
kirc_pathway4split_panel20.tsv, then each is pushed through the IDENTICAL CGB-on-rank
pipeline used by 10_kirc_featsel_benchmark.py.

Cohorts: headline mean over the two orientation-consistent externals (E-MTAB-1980, CPTAC).
GSE29609 is a two-colour log-ratio cohort with reversed orientation (C<0.5 for every risk
panel here) -> reported, never averaged.

Outputs: kirc_pathway4split_depmap.tsv, kirc_pathway4split_pathway.tsv,
         kirc_pathway4split_ranking.tsv
Env: python
"""
import os, json, warnings
import numpy as np, pandas as pd
from scipy.stats import hypergeom
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
warnings.filterwarnings("ignore")
D = os.path.dirname(os.path.abspath(__file__)); DD = f"{D}/discovery_ours"; EXT_DIR = f"{D}/external_recovered"
DM = "/UPSTREAM/fs/depmap"
GMT = "/UPSTREAM/MS/biomarkerRep/DrugAnchored/pathway/kegg_hsa.gmt"
CANCER_KEGG = ("hsa05200","hsa05202","hsa04010","hsa04151","hsa04115","hsa04110","hsa04310",
               "hsa04350","hsa04520","hsa04068","hsa04210","hsa05211","hsa04066")   # +renal cell ca, HIF-1
DRIVERS = {"VHL","PBRM1","SETD2","BAP1","KDM5C","MTOR","TP53","PTEN","TSC1","TSC2","TCEB1","ELOC","NFE2L2",
           "KEAP1","TERT","CCND1","MET","FLCN","SMARCA4","ARID1A","PIK3CA","PIK3R1","MYC","HIF1A","EPAS1","CDKN2A"}
ALL_EXT = ["EMTAB1980", "CPTAC", "GSE29609"]; CLEAN_EXT = ["EMTAB1980", "CPTAC"]; SEED = 42
np.random.seed(SEED)

# ---- panels ----
PANELS = json.load(open(f"{D}/kirc_featsel_panels.json"))
pw20 = f"{D}/kirc_pathway4split_panel20.tsv"
if os.path.exists(pw20):
    PANELS["pathway-4split-20"] = pd.read_csv(pw20).gene.tolist()
pw10 = f"{D}/kirc_pathway4split_panel10.tsv"
if os.path.exists(pw10):
    PANELS["pathway-4split-10"] = pd.read_csv(pw10).gene.tolist()
KIND = {"pathway-4split-20":"pathway-4split","pathway-4split-10":"pathway-4split",
        "ours-deployed25":"deployed","ours-KIRC":"deployed",
        "LASSO-Cox":"FS-method","Univariate-Cox":"FS-method","Random-Forest":"FS-method",
        "RFE":"FS-method","FBED":"FS-method","SES":"FS-method",
        "ClearCode34":"published","Oncotype-RCC":"published","Ferroptosis-11":"published",
        "Ferroptosis-5":"published","m6A-3":"published"}
USE = [k for k in KIND if k in PANELS]; PANELS = {k: list(dict.fromkeys(PANELS[k])) for k in USE}
allg = sorted(set(g for v in PANELS.values() for g in v))

# ---- DepMap (pan + Kidney lineage) ----
hdr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0); idx = hdr.columns[0]
col_of = {c.split(" (")[0]: c for c in hdr.columns[1:]}
cols = [idx] + [col_of[g] for g in allg if g in col_of]
crispr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", usecols=cols, index_col=idx); crispr.columns = [c.split(" (")[0] for c in crispr.columns]
m = pd.read_csv(f"{DM}/Model.csv"); mid = [c for c in m.columns if c in ("ModelID","depmap_id")][0]; m = m.set_index(mid)
kidney = m.index[m["OncotreeLineage"] == "Kidney"]
def summ(genes, ids):
    ce = crispr.reindex(ids)[[g for g in genes if g in crispr.columns]]; per = ce.mean(0).dropna()
    return dict(mapped=len(per), mean_effect=round(float(per.mean()), 3) if len(per) else np.nan,
                frac_dep=round(float((per < -0.5).mean()), 3) if len(per) else np.nan)
dep = []
for name, genes in PANELS.items():
    a = summ(genes, crispr.index); b = summ(genes, kidney)
    dep.append(dict(panel=name, kind=KIND[name], n=len(genes), mapped=a["mapped"],
                    mean_effect_pan=a["mean_effect"], frac_dep_pan=a["frac_dep"],
                    mean_effect_kidney=b["mean_effect"], frac_dep_kidney=b["frac_dep"]))
DEP = pd.DataFrame(dep).sort_values("frac_dep_pan", ascending=False)
DEP.to_csv(f"{D}/kirc_pathway4split_depmap.tsv", sep="\t", index=False)

# ---- KEGG(ccRCC) ORA ----
sets = {}
for ln in open(GMT):
    c = ln.rstrip("\n").split("\t"); sets[c[0]] = set(g for g in c[2:] if g and g != "NA")
universe = set(str(x) for x in pd.read_csv(f"{DD}/blca_log2tpm.tsv", sep="\t", usecols=["gene_name"]).gene_name if str(x) != "nan")
cancer_genes = set().union(*[gs for nm, gs in sets.items() if nm.split("_")[0] in CANCER_KEGG]) & universe
def ora(genes):
    G = set(genes) & universe; M = len(universe); N = len(G); rows = []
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
PW.to_csv(f"{D}/kirc_pathway4split_pathway.tsv", sep="\t", index=False)

# ---- prognostic: same CGB-on-rank pipeline, panels taken as given ----
def rank_vec(v):
    v = np.asarray(v, float); o = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1); return o
def feats(E, s, g):
    av = set(E.index)
    return np.column_stack([rank_vec(pd.to_numeric(E.loc[x, s], errors="coerce").astype(float).values) if x in av else np.full(len(s), 0.5) for x in g])
clin = pd.read_csv(f"{DD}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{DD}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"].case_submitter_id if s in clin.index]
tx = pd.read_csv(f"{DD}/blca_log2tpm.tsv", sep="\t"); tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx = tx[[c for c in tx.columns if c in clin.index]]
ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
COH = [("TCGA-unseen", tx, UN, clin.loc[UN, "time"].values, clin.loc[UN, "event"].astype(int).values)]
for coh in ALL_EXT:
    ef = f"{EXT_DIR}/{coh}/expr_symbol.tsv"
    if not os.path.exists(ef): continue
    ge = pd.read_csv(ef, sep="\t", index_col=0); ge = ge[~ge.index.duplicated(keep="first")]
    cl = pd.read_csv(f"{EXT_DIR}/{coh}/clinical_os.tsv", sep="\t", index_col=0)
    ge.columns = ge.columns.astype(str); cl.index = cl.index.astype(str)
    ss = [x for x in cl.index if x in ge.columns]
    COH.append((coh, ge, ss, cl.loc[ss, "time"].values, cl.loc[ss, "event"].astype(int).values))
crows = []
for name, genes in PANELS.items():
    use = [g for g in genes if g in tx.index and tx.loc[g, TR].nunique() > 1]
    if not use: continue
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, use), ytr)
    per = {cn: round(concordance_index(np.asarray(t, float), -mdl.predict(feats(ex, ss, use)), np.asarray(e, int)), 3)
           for cn, ex, ss, t, e in COH}
    clean = [per[c] for c in CLEAN_EXT if c in per]
    crows.append(dict(panel=name, n_used=len(use), **per, meanC_clean=round(float(np.mean(clean)), 3)))
C = pd.DataFrame(crows)

# ---- combined 3-metric ranking ----
R = (C.merge(DEP[["panel","kind","n","mapped","frac_dep_pan","frac_dep_kidney"]], on="panel")
       .merge(PW[["panel","biological_support","n_drivers"]], on="panel"))
R = R[["panel","kind","n","mapped","frac_dep_pan","frac_dep_kidney","biological_support",
       "meanC_clean","TCGA-unseen","EMTAB1980","CPTAC","GSE29609"]].sort_values("meanC_clean", ascending=False)
R.to_csv(f"{D}/kirc_pathway4split_ranking.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print("=== KIRC panels ranked by mean external C (E-MTAB-1980 + CPTAC) ===")
print(R.to_string(index=False))
print("\n=== by KEGG(ccRCC) support ===")
print(R.sort_values("biological_support", ascending=False)[["panel","kind","biological_support","frac_dep_pan","meanC_clean"]].to_string(index=False))
print("\n=== by CRISPR dependency (pan) ===")
print(R.sort_values("frac_dep_pan", ascending=False)[["panel","kind","frac_dep_pan","frac_dep_kidney","biological_support","meanC_clean"]].head(8).to_string(index=False))
print("\nsaved -> kirc_pathway4split_depmap.tsv, kirc_pathway4split_pathway.tsv, kirc_pathway4split_ranking.tsv")
