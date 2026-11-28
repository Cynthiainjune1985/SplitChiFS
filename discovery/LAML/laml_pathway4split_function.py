"""DepMap + KEGG(AML) + prognostic characterisation of the pathway-4split panel vs
ours-LAML, the 6 FS methods and the published AML signatures (LSC17, LSC6, HighRisk-5, MKI67).

AML analogue of Rep/KIRC/kirc_pathway4split_function.py. Panels are taken as-given from
laml_panels.json (no re-selection) plus laml_pathway4split_panel{20,10}.tsv, then each is
pushed through the IDENTICAL CGB-on-rank pipeline (train = TCGA-LAML 80% fold; validate on
the held-out 20% + GSE37642 (GPL570/GPL96) + GSE12417 (GPL570/GPL96) + GSE71014).

Outputs: laml_pathway4split_depmap.tsv, laml_pathway4split_pathway.tsv,
         laml_pathway4split_ranking.tsv
Env: python
"""
import os, json, warnings
import numpy as np, pandas as pd
from scipy.stats import hypergeom
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
warnings.filterwarnings("ignore")
D = os.path.dirname(os.path.abspath(__file__)); ARM = os.environ.get("LAML_ARM", "herold")
DD = f"{D}/discovery_{ARM}"; CACHE = f"{D}/cache"
DM = "/UPSTREAM/fs/depmap"
GMT = "/UPSTREAM/MS/biomarkerRep/DrugAnchored/pathway/kegg_hsa.gmt"
CANCER_KEGG = ("hsa05200","hsa05202","hsa04010","hsa04151","hsa04115","hsa04110","hsa04310",
               "hsa04350","hsa04520","hsa04068","hsa04210","hsa05221","hsa04640","hsa04630")
DRIVERS = {"FLT3","NPM1","DNMT3A","IDH1","IDH2","RUNX1","TET2","NRAS","KRAS","KIT","CEBPA","TP53",
           "ASXL1","WT1","PHF6","U2AF1","SRSF2","SF3B1","STAG2","BCOR","EZH2","RAD21","SMC1A","SMC3",
           "PTPN11","JAK2","CBL","MYC","BCL2","GATA2","ETV6","NF1","KMT2A","MLLT3","CBFB","MYH11"}
EXTNAMES = (["TCGA-LAML","GSE37642-GPL570","GSE12417-GPL570","GSE12417-GPL96","GSE71014"]
            if os.environ.get("LAML_ARM","herold")=="herold" else
            ["GSE37642-GPL570","GSE37642-GPL96","GSE12417-GPL570","GSE12417-GPL96","GSE71014"]); SEED = 42
np.random.seed(SEED)

# ---- panels ----
PANELS = json.load(open(f"{D}/laml_herold_panels.json" if ARM=="herold" else f"{D}/laml_panels.json"))
for tag in ("20", "10"):
    f = f"{D}/laml_pathway4split_{ARM}_panel{tag}.tsv"
    if os.path.exists(f): PANELS[f"pathway-4split-{tag}"] = pd.read_csv(f).gene.tolist()
KIND = {}
for k in PANELS:
    KIND[k] = ("pathway-4split" if k.startswith("pathway-4split") else
               "deployed" if k.startswith("ours") else
               "FS-method" if k in ("LASSO-Cox","Univariate-Cox","Random-Forest","RFE","FBED","SES") else "published")
PANELS = {k: list(dict.fromkeys(v)) for k, v in PANELS.items() if v}
allg = sorted(set(g for v in PANELS.values() for g in v))

# ---- DepMap (pan + Lymphoid) ----
hdr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0); idx = hdr.columns[0]
col_of = {c.split(" (")[0]: c for c in hdr.columns[1:]}
cols = [idx] + [col_of[g] for g in allg if g in col_of]
crispr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", usecols=cols, index_col=idx); crispr.columns = [c.split(" (")[0] for c in crispr.columns]
m = pd.read_csv(f"{DM}/Model.csv"); mid = [c for c in m.columns if c in ("ModelID","depmap_id")][0]; m = m.set_index(mid)
myelo = m.index[m["OncotreeLineage"] == "Myeloid"]
def summ(genes, ids):
    ce = crispr.reindex(ids)[[g for g in genes if g in crispr.columns]]; per = ce.mean(0).dropna()
    return dict(mapped=len(per), mean_effect=round(float(per.mean()), 3) if len(per) else np.nan,
                frac_dep=round(float((per < -0.5).mean()), 3) if len(per) else np.nan)
dep = []
for name, genes in PANELS.items():
    a = summ(genes, crispr.index); b = summ(genes, myelo)
    dep.append(dict(panel=name, kind=KIND[name], n=len(genes), mapped=a["mapped"],
                    mean_effect_pan=a["mean_effect"], frac_dep_pan=a["frac_dep"],
                    mean_effect_myeloid=b["mean_effect"], frac_dep_myeloid=b["frac_dep"]))
DEP = pd.DataFrame(dep).sort_values("frac_dep_pan", ascending=False)
DEP.to_csv(f"{D}/laml_pathway4split_{ARM}_depmap.tsv", sep="\t", index=False)

# ---- KEGG(DLBCL) ORA ----
sets = {}
for ln in open(GMT):
    c = ln.rstrip("\n").split("\t"); sets[c[0]] = set(g for g in c[2:] if g and g != "NA")
universe = set(str(x) for x in pd.read_csv(f"{DD}/blca_log2tpm.tsv", sep="\t", usecols=["gene_name"]).gene_name if str(x) != "nan")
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
PW.to_csv(f"{D}/laml_pathway4split_{ARM}_pathway.tsv", sep="\t", index=False)

# ---- prognostic: identical CGB-on-rank ----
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
COH = [("held-out", tx, UN, clin.loc[UN, "time"].values, clin.loc[UN, "event"].astype(int).values)]
for nm in EXTNAMES:
    ef = f"{CACHE}/{nm}_expr.tsv.gz"
    if not os.path.exists(ef): continue
    e = pd.read_csv(ef, sep="\t", index_col=0); e = e[~e.index.duplicated(keep="first")]
    s = pd.read_csv(f"{CACHE}/{nm}_surv.tsv", sep="\t", index_col=0)
    ss = [x for x in s.index if x in e.columns]
    COH.append((nm, e, ss, s.loc[ss, "time"].values.astype(float), s.loc[ss, "event"].astype(int).values))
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

R = (C.merge(DEP[["panel","kind","n","mapped","frac_dep_pan","frac_dep_myeloid"]], on="panel")
       .merge(PW[["panel","biological_support","n_drivers"]], on="panel"))
R = R[["panel","kind","n","mapped","frac_dep_pan","frac_dep_myeloid","biological_support",
       "meanC_ext","held-out"] + [c for c in EXTNAMES if c in R.columns]].sort_values("meanC_ext", ascending=False)
R.to_csv(f"{D}/laml_pathway4split_{ARM}_ranking.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print("=== AML panels ranked by mean external C (4 cohorts) ===")
print(R.to_string(index=False))
print("\n=== by KEGG(AML) support ===")
print(R.sort_values("biological_support", ascending=False)[["panel","kind","biological_support","frac_dep_pan","meanC_ext"]].to_string(index=False))
print("\n=== by CRISPR dependency (pan) ===")
print(R.sort_values("frac_dep_pan", ascending=False)[["panel","kind","frac_dep_pan","frac_dep_myeloid","biological_support","meanC_ext"]].head(8).to_string(index=False))
print("\nsaved -> laml_pathway4split_depmap.tsv, laml_pathway4split_pathway.tsv, laml_pathway4split_ranking.tsv")
