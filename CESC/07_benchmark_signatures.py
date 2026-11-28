"""STEP 7 -- benchmark our CESC panel vs PUBLISHED cervical signatures, both
directions, across 2 external cohorts (GSE44001/DFS n=300, GSE52903/OS n=55).

Signatures: ours-24, 6 cervical LASSO panels (Cai glycolysis, Qin ferroptosis,
Lei cuproptosis, Dai immune-7, Wu inflammatory-5, Zuo immune-3), Ayers IFN-g-10
(generic immune); + naive-24, random-24. Most cervical panels were themselves
validated on GSE44001.
Direction 1: their genes -> OUR CGB. Direction 2: OUR genes -> their scoring methods.
Output: cesc_signature_benchmark.tsv, cesc_method_matched.tsv
"""
import os, warnings
import numpy as np, pandas as pd
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
warnings.filterwarnings("ignore")

DIR = os.path.dirname(os.path.abspath(__file__))
EXT = f"{os.path.dirname(os.path.abspath(__file__))}/external_data"   # REPOINTED: original cynthia path deleted
LMK = 36.0
COHORTS = ["GSE44001", "GSE52903"]
ALIAS = {}
SIGS = {
 "ours-24": pd.read_csv(f"{DIR}/final_panel.tsv", sep="\t")["gene"].tolist(),
 "Glycolysis-Cai6": ["GOT1","HSPA5","ANGPTL4","PFKM","PFKFB4","IER3"],
 "Ferroptosis-Qin4": ["VEGFA","CA9","DERL3","RNF130"],
 "Cuproptosis-Lei7": ["ATP7A","DBT","DLAT","FDX1","GCSH","LIPT1","PDHA1"],
 "Immune7-Dai": ["NRP1","ICOS","DES","HCK","IGF2R","SERPINA3","TNF"],
 "Inflammatory5-Wu": ["ITGA5","SLC7A1","GCH1","LCK","TNFRSF9"],
 "Immune3-Zuo": ["CD3E","CD3D","LCK"],
 "Ayers-IFNg-10": ["IFNG","STAT1","CCR5","CXCL9","CXCL10","CXCL11","IDO1","PRF1","GZMA","HLA-DRA"],
}

clin = pd.read_csv(f"{DIR}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{DIR}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
tx = pd.read_csv(f"{DIR}/blca_log2tpm.tsv", sep="\t")
tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tcga = tx[[c for c in tx.columns if c in clin.index]]
def resolve(M, g):
    if g in M.index: return g
    a = ALIAS.get(g); return a if (a and a in M.index) else None
topvar = tcga.loc[:, TR].var(axis=1).nlargest(1000).index
def ucox(g):
    v = pd.to_numeric(tcga.loc[g, TR], errors="coerce").astype(float).values
    if np.nanstd(v) == 0: return 0.0
    z = (v - np.nanmean(v)) / np.nanstd(v)
    try: return abs(CoxPHFitter().fit(pd.DataFrame({"z": z, "time": ttr, "event": etr}), "time", "event").summary.loc["z", "coef"])
    except Exception: return 0.0
NP = len(SIGS["ours-24"])
SIGS["naive-24"] = list(pd.Series({g: ucox(g) for g in topvar}).nlargest(NP).index)
rng = np.random.default_rng(42); SIGS["random-24"] = list(rng.choice(list(tcga.index), NP, replace=False))

EXTD = {}
for n in COHORTS:
    E = pd.read_csv(f"{EXT}/{n}/expr_symbol.tsv", sep="\t", index_col=0); E.columns = E.columns.astype(str)
    c = pd.read_csv(f"{EXT}/{n}/clinical_os.tsv", sep="\t", index_col=0); c.index = c.index.astype(str)
    c = c.dropna(subset=["time", "event"]); ids = [s for s in c.index if s in E.columns]
    EXTD[n] = (E, ids, c.loc[ids, "time"].values.astype(float), c.loc[ids, "event"].astype(int).values)

def rank_vec(v):
    v = np.asarray(v, float); o = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1); return o
def feats(M, cols, g):
    out = []
    for x in g:
        r = resolve(M, x)
        out.append(rank_vec(pd.to_numeric(M.loc[r, cols], errors="coerce").astype(float).values) if r else np.full(len(cols), 0.5))
    return np.column_stack(out)
def C_of(s, t, e): return concordance_index(t, -s, e) if np.std(s) > 0 else np.nan

def cgb_train(g):
    use_g = [x for x in g if resolve(tcga, x) and len(set(tcga.loc[resolve(tcga, x), TR])) > 1]
    if not use_g: return None, []
    m = CGB(n_estimators=300, learning_rate=0.1, random_state=42).fit(feats(tcga, TR, use_g), Surv.from_arrays(etr.astype(bool), ttr))
    return m, use_g
rows = []
for pn, g in SIGS.items():
    m, use_g = cgb_train(g); r = dict(panel=pn, n_genes=len(g), n_in_tcga=len(use_g)); cs = []
    for n in COHORTS:
        E, ids, t, e = EXTD[n]; c = C_of(m.predict(feats(E, ids, use_g)), t, e) if m else np.nan
        r[f"C_{n}"] = round(c, 3); cs.append(c)
    r["mean_C"] = round(np.nanmean(cs), 3); rows.append(r)
d1 = pd.DataFrame(rows).sort_values("mean_C", ascending=False)
d1.to_csv(f"{DIR}/cesc_signature_benchmark.tsv", sep="\t", index=False)
pd.set_option("display.width", 220, "display.max_columns", 30)
print("=== Direction 1: their genes -> OUR CGB  (external C; GSE44001=DFS, GSE52903=OS) ===")
print(d1.to_string(index=False))

def zmat(M, cols, g):
    out = []; pres = []
    for x in g:
        r = resolve(M, x)
        if r:
            v = pd.to_numeric(M.loc[r, cols], errors="coerce").astype(float).values
            mu, sd = np.nanmean(v), np.nanstd(v); z = (v - mu) / (sd if sd > 0 else 1); z[np.isnan(z)] = 0; pres.append(True)
        else: z = np.zeros(len(cols)); pres.append(False)
        out.append(z)
    return np.column_stack(out), np.array(pres)
def mean_z(E, ids, g, fit): Z, p = zmat(E, ids, g); return Z[:, p].mean(1) if p.any() else np.zeros(len(ids))
def fit_cox(g):
    Z, p = zmat(tcga, TR, g); w = np.zeros(len(g))
    for j in range(len(g)):
        if p[j]:
            try: w[j] = CoxPHFitter().fit(pd.DataFrame({"z": Z[:, j], "time": ttr, "event": etr}), "time", "event").summary.loc["z", "coef"]
            except Exception: pass
    return w
def cox_w(E, ids, g, fit): Z, p = zmat(E, ids, g); w = fit.copy(); w[~p] = 0; return Z @ w
def fit_pc1(g):
    Z, p = zmat(tcga, TR, g); idx = np.where(p)[0]
    if len(idx) < 2: return None
    Zc = Z[:, idx] - Z[:, idx].mean(0); _, _, Vt = np.linalg.svd(Zc, full_matrices=False); v = Vt[0]; sc = Zc @ v
    try:
        if CoxPHFitter().fit(pd.DataFrame({"s": (sc - sc.mean()) / (sc.std() or 1), "time": ttr, "event": etr}), "time", "event").summary.loc["s", "coef"] < 0: v = -v
    except Exception: pass
    return (idx, v)
def pc1(E, ids, g, fit):
    if fit is None: return np.zeros(len(ids))
    idx, v = fit; Z, p = zmat(E, ids, g); vv = v.copy(); vv[~p[idx]] = 0; return Z[:, idx] @ vv
def fit_cen(g):
    Z, p = zmat(tcga, TR, g); idx = np.where(p)[0]
    if len(idx) < 2: return None
    y = np.where((etr == 1) & (ttr <= LMK), 1, np.where(ttr > LMK, 0, np.nan)); poor = (y == 1)
    if poor.sum() < 3: poor = etr == 1
    return (idx, Z[poor][:, idx].mean(0))
def cen(E, ids, g, fit):
    if fit is None: return np.zeros(len(ids))
    idx, tp = fit; Z, p = zmat(E, ids, g); M = Z[:, idx]; cols = p[idx]; o = np.zeros(M.shape[0])
    for i in range(M.shape[0]):
        a = M[i, cols]; b = tp[cols]
        o[i] = np.corrcoef(a, b)[0, 1] if cols.sum() >= 2 and a.std() > 0 and b.std() > 0 else 0.0
    return o
METHODS = {"mean_z": (None, mean_z), "cox_weighted": (fit_cox, cox_w), "pc1": (fit_pc1, pc1), "centroid_corr": (fit_cen, cen)}
COMPARE = ["ours-24", "Immune7-Dai", "Inflammatory5-Wu", "Ferroptosis-Qin4", "Cuproptosis-Lei7"]
mrows = []
for m, (ff, sf) in METHODS.items():
    for pn in COMPARE:
        g = SIGS[pn]; fit = ff(g) if ff else None
        r = dict(method=m, panel=pn); cs = []
        for n in COHORTS:
            E, ids, t, e = EXTD[n]; c = C_of(sf(E, ids, g, fit), t, e); r[f"C_{n}"] = round(c, 3); cs.append(c)
        r["mean_C"] = round(np.nanmean(cs), 3); mrows.append(r)
d2 = pd.DataFrame(mrows); d2.to_csv(f"{DIR}/cesc_method_matched.tsv", sep="\t", index=False)
print("\n=== Direction 2: OUR genes vs published under their scoring methods (mean external C) ===")
for m in METHODS:
    sub = d2[d2.method == m].sort_values("mean_C", ascending=False)
    print(f"--- {m} ---"); [print(f"   {r.panel:<17} mean={r.mean_C}  (GSE44001={r.C_GSE44001} GSE52903={r.C_GSE52903}){'  <==OURS' if r.panel=='ours-24' else ''}") for _, r in sub.iterrows()]
print("\nsaved -> cesc_signature_benchmark.tsv, cesc_method_matched.tsv")
