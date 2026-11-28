"""STEP 7 -- benchmark our KIRC panel vs PUBLISHED ccRCC signatures, both directions,
across 3 external cohorts (EMTAB1980, CPTAC, GSE29609).

Signatures:
  ours-25        this study (epistatic-discovery LASSO panel)
  ClearCode34    Brooks 2014 (24 ccA + 10 ccB)
  Oncotype-RCC   Rini 2015 Lancet Oncol, 11 recurrence genes (higher=worse)
  Ferroptosis-5  Wu 2020 Aging
  Ferroptosis-11 Chen 2022 BMC Cancer
  m6A-3          Zhou 2020 PeerJ
  naive-25       top-25 univariate-Cox |coef| (train only)
  random-25      null

Direction 1: their genes -> OUR CGB (train TCGA-KIRC train; eval external C per cohort).
Direction 2: OUR genes vs each signature under their gene-agnostic scoring methods
             (mean_z, cox_weighted, pc1, centroid_corr), external C per cohort.

NOTE on GSE29609: two-color (Cy5/Cy3) log-ratio array; its processed orientation is
reversed, so EVERY signature's score inverts there (C<0.5).  That a platform-wide
flip hits all panels equally is shown by the table; |C-0.5| is the comparable signal.

Output: kirc_signature_benchmark.tsv, kirc_method_matched.tsv
"""
import os, gzip, warnings
import numpy as np, pandas as pd
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
warnings.filterwarnings("ignore")

DIR = os.path.dirname(os.path.abspath(__file__))
EXT = "/mnt/data/cynthia/data/data/tcga_kirc/external"
LMK = 60.0
COHORTS = ["EMTAB1980", "CPTAC", "GSE29609"]
SIGS = {
 "ours-25": pd.read_csv(f"{DIR}/final_panel.tsv", sep="\t")["gene"].tolist(),
 "ClearCode34": ['MAPT','STK32B','FZD1','RGS5','GIPC2','PDGFD','EPAS1','MAOB','CDH5','TCEA3',
    'LEPROTL1','BNIP3L','EHBP1','VCAM1','PHYH','PRKAA2','SLC4A4','ESD','TLR3','NRP1','C11orf11','ST13','ARNT','C13orf1',
    'SERPINA3','SLC4A3','MOXD1','KCNN4','ROR2','FLJ23867','FOXM1','UNG','GALNT10','GALNT4'],
 "Oncotype-RCC": ['APOLD1','EDNRB','NOS3','PLPP3','CEACAM1','CX3CL1','CCL5','EIF4EBP1','LMNB1','TUBB2A','IL6'],
 "Ferroptosis-5": ['CARS1','NCOA4','FANCD2','HMGCR','SLC7A11'],
 "Ferroptosis-11": ['CARS1','FANCD2','ACSL4','CISD1','SLC1A5','SLC7A11','MT1G','CDKN1A','FDFT1','GLS2','NCOA4'],
 "m6A-3": ['METTL3','METTL14','HNRNPA2B1'],
}

# ---- TCGA train (symbol-indexed log2 TPM) ----
clin = pd.read_csv(f"{DIR}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{DIR}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
tx = pd.read_csv(f"{DIR}/blca_log2tpm.tsv", sep="\t")
tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tcga = tx[[c for c in tx.columns if c in clin.index]]
topvar = tcga.loc[:, TR].var(axis=1).nlargest(1000).index
def ucox(g):
    v = pd.to_numeric(tcga.loc[g, TR], errors="coerce").astype(float).values
    if np.nanstd(v) == 0: return 0.0
    z = (v - np.nanmean(v)) / np.nanstd(v)
    try: return abs(CoxPHFitter().fit(pd.DataFrame({"z": z, "time": ttr, "event": etr}), "time", "event").summary.loc["z", "coef"])
    except Exception: return 0.0
SIGS["naive-25"] = list(pd.Series({g: ucox(g) for g in topvar}).nlargest(25).index)
rng = np.random.default_rng(42); SIGS["random-25"] = list(rng.choice(list(tcga.index), 25, replace=False))

# ---- load external cohorts ----
EXTD = {}
for n in COHORTS:
    E = pd.read_csv(f"{EXT}/{n}/expr_symbol.tsv", sep="\t", index_col=0); E.columns = E.columns.astype(str)
    c = pd.read_csv(f"{EXT}/{n}/clinical_os.tsv", sep="\t", index_col=0); c.index = c.index.astype(str)
    ids = [s for s in c.index if s in E.columns]
    EXTD[n] = (E, ids, c.loc[ids, "time"].values.astype(float), c.loc[ids, "event"].astype(int).values)

def rank_vec(v):
    v = np.asarray(v, float); o = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1); return o
def feats(M, cols, g):
    av = set(M.index)
    return np.column_stack([rank_vec(pd.to_numeric(M.loc[x, cols], errors="coerce").astype(float).values) if x in av else np.full(len(cols), 0.5) for x in g])
def C_of(s, t, e): return concordance_index(t, -s, e) if np.std(s) > 0 else np.nan

# ---- Direction 1: their genes -> our CGB ----
def cgb_train(g):
    use_g = [x for x in g if x in tcga.index and len(set(tcga.loc[x, TR])) > 1]
    if not use_g: return None, 0
    m = CGB(n_estimators=300, learning_rate=0.1, random_state=42).fit(
        feats(tcga, TR, use_g), Surv.from_arrays(etr.astype(bool), ttr))
    return m, use_g
rows = []
for pn, g in SIGS.items():
    m, use_g = cgb_train(g)
    r = dict(panel=pn, n_genes=len(g), n_in_tcga=len(use_g) if m else 0)
    cs = []
    for n in COHORTS:
        E, ids, t, e = EXTD[n]
        c = C_of(m.predict(feats(E, ids, use_g)), t, e) if m else np.nan
        r[f"C_{n}"] = round(c, 3); cs.append(c)
    r["mean_C"] = round(np.nanmean(cs), 3)
    r["mean_clean"] = round(np.nanmean([r["C_EMTAB1980"], r["C_CPTAC"]]), 3)  # orientation-consistent cohorts
    rows.append(r)
d1 = pd.DataFrame(rows).sort_values("mean_clean", ascending=False)
d1.to_csv(f"{DIR}/kirc_signature_benchmark.tsv", sep="\t", index=False)
pd.set_option("display.width", 220, "display.max_columns", 30)
print("=== Direction 1: their genes -> OUR CGB  (external C per cohort) ===")
print(d1.to_string(index=False))

# ---- Direction 2: our genes vs published under their scoring methods ----
def zmat(M, cols, g):
    av = set(M.index); out = []
    for x in g:
        if x in av:
            v = pd.to_numeric(M.loc[x, cols], errors="coerce").astype(float).values
            mu, sd = np.nanmean(v), np.nanstd(v); z = (v - mu) / (sd if sd > 0 else 1); z[np.isnan(z)] = 0
        else: z = np.zeros(len(cols))
        out.append(z)
    return np.column_stack(out), np.array([x in av for x in g])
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
COMPARE = ["ours-25", "ClearCode34", "Oncotype-RCC", "Ferroptosis-11"]
mrows = []
for m, (ff, sf) in METHODS.items():
    for pn in COMPARE:
        g = SIGS[pn]; fit = ff(g) if ff else None
        r = dict(method=m, panel=pn); cs = []
        for n in COHORTS:
            E, ids, t, e = EXTD[n]; c = C_of(sf(E, ids, g, fit), t, e); r[f"C_{n}"] = round(c, 3); cs.append(c)
        r["mean_C"] = round(np.nanmean(cs), 3); r["mean_clean"] = round(np.nanmean([r["C_EMTAB1980"], r["C_CPTAC"]]), 3); mrows.append(r)
d2 = pd.DataFrame(mrows); d2.to_csv(f"{DIR}/kirc_method_matched.tsv", sep="\t", index=False)
print("\n=== Direction 2: OUR genes vs published under their scoring methods (mean external C) ===")
for m in METHODS:
    sub = d2[d2.method == m].sort_values("mean_clean", ascending=False)
    print(f"--- {m} ---"); [print(f"   {r.panel:<15} clean={r.mean_clean}  (EMTAB={r.C_EMTAB1980} CPTAC={r.C_CPTAC} | GSE-flip={r.C_GSE29609}){'  <==OURS' if r.panel=='ours-25' else ''}") for _, r in sub.iterrows()]
print("\nsaved -> kirc_signature_benchmark.tsv, kirc_method_matched.tsv")
