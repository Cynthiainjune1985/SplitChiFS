"""DepMap + KEGG(colorectal) + prognostic characterisation of every COADREAD panel.

Panels are taken as-given (no re-selection) and pushed through the IDENTICAL CGB-on-rank
pipeline: train on the TCGA-COADREAD 80% fold, validate on the held-out 20% + the two colorectal
external cohorts (GSE39582, GSE17536).

The panel set is loaded from `crc_featsel_panels.json` (written by 10_featsel_benchmark.py), so
the tables ALWAYS carry the full competitor set -- the deployed panel, ALL SIX feature-selection
methods (LASSO-Cox, Univariate-Cox, Random-Forest, RFE, FBED, SES) and ALL published signatures --
plus the pathway-4split panels. Reporting a subset would make the comparison meaningless.

Every emitted table carries `n_enriched` (count of KEGG pathways at q<0.10) next to
`biological_support` and `frac_dep`, since those are read together.

Outputs: crc_pathway4split_depmap.tsv, crc_pathway4split_pathway.tsv,
         crc_pathway4split_ranking.tsv
Env: python
"""
import os, json, warnings
import numpy as np, pandas as pd
from scipy.stats import hypergeom
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
warnings.filterwarnings("ignore")
D = os.path.dirname(os.path.abspath(__file__)); EXTD = f"{D}/external_data"
DM = "/UPSTREAM/fs/depmap"
GMT = "/UPSTREAM/MS/biomarkerRep/DrugAnchored/pathway/kegg_hsa.gmt"
CANCER_KEGG = ("hsa05200","hsa05202","hsa04010","hsa04151","hsa04115","hsa04110","hsa04310",
               "hsa04350","hsa04520","hsa04068","hsa04210","hsa05210","hsa03430")   # +colorectal, MMR
DRIVERS = {"APC","TP53","KRAS","PIK3CA","SMAD4","FBXW7","NRAS","BRAF","TCF7L2","SMAD2","ARID1A",
           "SOX9","CTNNB1","ERBB2","ERBB3","ACVR2A","MSH6","MLH1","POLE","AMER1","ATM","PTEN","B2M"}
EXTNAMES = ["GSE39582", "GSE17536"]; SEED = 42; LMK = 36.0
np.random.seed(SEED)

# ---------------- panels: the full competitor set, from the benchmark json ----------------
PJ = f"{D}/crc_featsel_panels.json"
if not os.path.exists(PJ):
    raise SystemExit(f"missing {PJ} -- run 10_featsel_benchmark.py first (it defines the "
                     f"published signatures and the six FS-method panels)")
PANELS = json.load(open(PJ))
FS_NAMES = {"LASSO-Cox", "Univariate-Cox", "Random-Forest", "RFE", "FBED", "SES"}
for tag in ("20", "10"):
    f = f"{D}/crc_pathway4split_panel{tag}.tsv"
    if os.path.exists(f):
        g = pd.read_csv(f).gene.tolist()
        if g: PANELS[f"pathway-4split-{tag}"] = g
KIND = {k: ("pathway-4split" if k.startswith("pathway-4split") else
            "deployed" if k.startswith("ours") else
            "FS-method" if k in FS_NAMES else "published") for k in PANELS}
PANELS = {k: list(dict.fromkeys(v)) for k, v in PANELS.items() if v}
allg = sorted(set(g for v in PANELS.values() for g in v))
print(f"panels: {len(PANELS)}  ({sum(v == 'published' for v in KIND.values())} published, "
      f"{sum(v == 'FS-method' for v in KIND.values())} FS-method, "
      f"{sum(v == 'pathway-4split' for v in KIND.values())} pathway-4split)")

# ---------------- DepMap CRISPR (pan + Lung lineage) ----------------
hdr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0); idx = hdr.columns[0]
col_of = {c.split(" (")[0]: c for c in hdr.columns[1:]}
cols = [idx] + [col_of[g] for g in allg if g in col_of]
crispr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", usecols=cols, index_col=idx)
crispr.columns = [c.split(" (")[0] for c in crispr.columns]
m = pd.read_csv(f"{DM}/Model.csv"); mid = [c for c in m.columns if c in ("ModelID", "depmap_id")][0]
m = m.set_index(mid)
bowel = m.index[m["OncotreeLineage"] == "Bowel"]
def summ(genes, ids):
    ce = crispr.reindex(ids)[[g for g in genes if g in crispr.columns]]; per = ce.mean(0).dropna()
    return dict(mapped=len(per), mean_effect=round(float(per.mean()), 3) if len(per) else np.nan,
                frac_dep=round(float((per < -0.5).mean()), 3) if len(per) else np.nan)
dep = []
for name, genes in PANELS.items():
    a = summ(genes, crispr.index); b = summ(genes, bowel)
    dep.append(dict(panel=name, kind=KIND[name], n=len(genes), mapped=a["mapped"],
                    mean_effect_pan=a["mean_effect"], frac_dep_pan=a["frac_dep"],
                    mean_effect_bowel=b["mean_effect"], frac_dep_bowel=b["frac_dep"]))
DEP = pd.DataFrame(dep).sort_values("frac_dep_pan", ascending=False)
DEP.to_csv(f"{D}/crc_pathway4split_depmap.tsv", sep="\t", index=False)

# ---------------- KEGG over-representation ----------------
sets = {}
for ln in open(GMT):
    c = ln.rstrip("\n").split("\t"); sets[c[0]] = set(g for g in c[2:] if g and g != "NA")
universe = set(str(x) for x in pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t", usecols=["gene_name"]).gene_name
               if str(x) != "nan")
cancer_genes = set().union(*[gs for nm, gs in sets.items() if nm.split("_")[0] in CANCER_KEGG]) & universe
def ora(genes):
    G = set(genes) & universe; M_ = len(universe); N = len(G); rows = []
    for name, gs in sets.items():
        s = gs & universe; k = len(G & s)
        if k < 2: continue
        rows.append({"pathway": name, "p": hypergeom.sf(k - 1, M_, len(s), N), "genes": G & s})
    df = pd.DataFrame(rows).sort_values("p") if rows else pd.DataFrame(columns=["pathway", "p", "genes"])
    if len(df):
        mm = len(df); df["q"] = (df["p"].values * mm / (np.arange(len(df)) + 1)).clip(0, 1)
        df["q"] = np.minimum.accumulate(df["q"].values[::-1])[::-1]
    return df
pw = []; detail = []
for name, genes in PANELS.items():
    df = ora(genes); sig = df[df["q"] < 0.10] if len(df) else df
    enr = set()
    for gg in sig["genes"]: enr |= set(gg)
    for _, r in sig.iterrows():
        detail.append(dict(panel=name, pathway=r["pathway"], p=r["p"], q=r["q"],
                           genes=",".join(sorted(r["genes"]))))
    drv = sorted(set(genes) & DRIVERS); supported = set(genes) & (enr | cancer_genes | DRIVERS)
    pw.append(dict(panel=name, kind=KIND[name], n=len(genes),
                   n_enriched=int(len(sig)),
                   min_q=round(float(df["q"].min()), 4) if len(df) else np.nan,
                   n_cancer_pathway_genes=len(set(genes) & cancer_genes),
                   n_drivers=len(drv), drivers=",".join(drv),
                   biological_support=round(len(supported) / max(1, len(genes)), 3)))
PW = pd.DataFrame(pw).sort_values("biological_support", ascending=False)
PW.to_csv(f"{D}/crc_pathway4split_pathway.tsv", sep="\t", index=False)
pd.DataFrame(detail).to_csv(f"{D}/crc_pathway_enrichment.tsv", sep="\t", index=False)

# ---------------- prognostic ----------------
def rank_vec(v):
    v = np.asarray(v, float); o = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1); return o
def feats(E, s, g):
    av = set(E.index)
    return np.column_stack([rank_vec(pd.to_numeric(E.loc[x, s], errors="coerce").astype(float).values)
                            if x in av else np.full(len(s), 0.5) for x in g])
clin = pd.read_csv(f"{D}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{D}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"].case_submitter_id if s in clin.index]
tx = pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t")
tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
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
def panel_metrics(score, t, e):
    """(C, AUC@LMK, HR per SD, Cox p) for a panel score. nan where undefined."""
    s = np.asarray(score, float); t = np.asarray(t, float); e = np.asarray(e, int)
    C = round(concordance_index(t, -s, e), 3)
    if np.std(s) == 0: return C, np.nan, np.nan, np.nan
    sz = (s - s.mean()) / (s.std() or 1)
    try:
        r = CoxPHFitter().fit(pd.DataFrame({"s": sz, "time": t, "event": e}),
                              "time", "event").summary.loc["s"]
        HR, p = float(r["exp(coef)"]), float(r["p"])
    except Exception:
        HR = p = np.nan
    y = np.full(len(t), np.nan)
    y = np.where((e == 1) & (t <= LMK), 1, y); y = np.where(t > LMK, 0, y)
    k = ~np.isnan(y)
    A = roc_auc_score(y[k].astype(int), s[k]) if k.sum() and len(set(y[k])) >= 2 else np.nan
    return C, (round(A, 3) if A == A else np.nan), (round(HR, 2) if HR == HR else np.nan), p

crows = []
for name, genes in PANELS.items():
    use = [g for g in genes if g in tx.index and tx.loc[g, TR].nunique() > 1]
    if not use: continue
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, use), ytr)
    per, pv, au, hr = {}, {}, {}, {}
    for cn, ex, ss, t, e in COH:
        sc = mdl.predict(feats(ex, ss, use))
        per[cn], au[cn], hr[cn], pv[cn] = panel_metrics(sc, t, e)
    ext = [per[c] for c in EXTNAMES if c in per]
    nsig = sum(1 for c in EXTNAMES if c in pv and pv[c] == pv[c] and pv[c] < 0.05)
    crows.append(dict(panel=name, n_used=len(use), **per,
                      meanC_ext=round(float(np.mean(ext)), 3),
                      meanAUC_ext=round(float(np.nanmean([au[c] for c in EXTNAMES if c in au])), 3),
                      meanHR_ext=round(float(np.nanmean([hr[c] for c in EXTNAMES if c in hr])), 2),
                      sig_ext=f"{nsig}/{len(EXTNAMES)}",
                      **{f"p_{c}": pv[c] for c in EXTNAMES if c in pv}))
C = pd.DataFrame(crows)
R = (C.merge(DEP[["panel", "kind", "n", "mapped", "frac_dep_pan", "frac_dep_bowel"]], on="panel")
       .merge(PW[["panel", "biological_support", "n_enriched", "n_drivers"]], on="panel"))
R = R[["panel", "kind", "n", "mapped", "frac_dep_pan", "frac_dep_bowel", "biological_support",
       "n_enriched", "n_drivers", "meanC_ext", "meanAUC_ext", "meanHR_ext", "sig_ext", "UNSEEN"]
      + [c for c in EXTNAMES if c in R.columns]].sort_values("meanC_ext", ascending=False)
R.to_csv(f"{D}/crc_pathway4split_ranking.tsv", sep="\t", index=False)
pd.set_option("display.width", 260)
print(f"\n=== COADREAD panels ranked by mean external C ({' + '.join(EXTNAMES)}) ===")
print(R.to_string(index=False))
print("\n=== by KEGG(colorectal) biological support ===")
print(R.sort_values("biological_support", ascending=False)
       [["panel", "kind", "biological_support", "n_enriched", "n_drivers", "frac_dep_pan", "meanC_ext"]]
       .to_string(index=False))
print("\nsaved -> crc_pathway4split_depmap.tsv, crc_pathway4split_pathway.tsv, "
      "crc_pathway4split_ranking.tsv, crc_pathway_enrichment.tsv")
