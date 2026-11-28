"""STEP 7 -- benchmark our LIHC panel vs PUBLISHED HCC signatures, both directions,
across 2 external cohorts (GSE14520, ICGC-LIRI-JP).

Signatures (verified gene lists; legacy symbols mapped via ALIAS):
  ours-12        this study (epistatic-discovery LASSO panel)
  Hoshida-186    Hoshida 2008 NEJM (73 poor-UP + 113 good-DN)
  Nault-5        Nault 2013 Gastroenterology (TAF9,RAMP3,HN1/JPT1,KRT19,RAN)
  Liang-Ferr-10  Liang 2020 Int J Biol Sci (ferroptosis)
  Zhu-Metab-10   Zhu 2020 PeerJ (metabolic; validated on GSE14520+ICGC)
  Wu-Metab-6     Wu 2021 Front Mol Biosci (metabolic)
  Xie-m6A-4      Xie 2021 IET Syst Biol
  naive-12       top-12 univariate-Cox |coef| (train only)
  random-12      null

Direction 1: their genes -> OUR CGB (train TCGA-LIHC train; eval external C per cohort).
Direction 2: OUR genes vs each signature under their gene-agnostic scoring methods
             (mean_z, cox_weighted, pc1, centroid_corr).  NOTE: Hoshida is excluded
             from direction 2 (it is a signed UP/DN template set, not a single-axis panel).
Output: lihc_signature_benchmark.tsv, lihc_method_matched.tsv
"""
import os, warnings
import numpy as np, pandas as pd
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
warnings.filterwarnings("ignore")

DIR = os.path.dirname(os.path.abspath(__file__))
EXT = os.path.join(DIR, "external_data")
LMK = 24.0
COHORTS = ["GSE14520", "ICGC_LIRI"]
# legacy<->current symbol aliases (looked up if the primary symbol is absent)
ALIAS = {"HN1": "JPT1", "JPT1": "HN1", "CARS": "CARS1", "CARS1": "CARS",
         "KIAA1429": "VIRMA", "VIRMA": "KIAA1429"}

HOSHIDA_UP = ["ACTR2","TNK2","HMG20B","IFI30","CHERP","AKAP13","FILIP1L","ADD3","COL4A1","COL6A3","COL16A1","CPA3","CTNND2","DAB2","AP1B1","AEBP1","DUSP5","EGF","EMP2","EPHA4","FBN1","CHSY1","CILK1","RBM34","FMO1","NCAPH","FSHB","GBA1","GPX2","ANXA1","ANXA3","IGFBP6","ITGA9","KRT7","ABLIM1","LOXL2","LPP","MMP7","NFKB2","NOS2","NTS","ATP4B","SERPINB2","NOL7","SERPINB8","PODXL","ELOVL2","PRKG2","PSMB9","BCL2","RNASE1","CCL19","CCL21","SH3GL2","SLC7A1","SLC12A2","SLIT3","SP100","TCF4","TEAD4","TGFB1I1","TRIO","WIPF1","DDR1","CXCR4","CCDC6","IQGAP1","IER3","LPAR2","CD48","HDAC9","TSC22D2","EPM2AIP1"]
HOSHIDA_DN = ["PIGK","ATP6AP2","AKR1A1","ZER1","BAIAP2","CCT8","ACOT2","PLAAT3","NIBAN1","ADH5","ADH6","CPN1","CPOX","CREB1","CTBS","ADRA2B","CYB5A","CYP2B6","ANKRD46","AARS1","DAD1","TIMM8A","EIF2B1","EMD","ERCC5","ALAS1","F9","ALDH9A1","DLGAP4","CUX2","HAAO","SLC37A4","TXN2","MPC2","GCGR","GCKR","PTPN18","GGCX","GHR","ATP2C1","GJB1","VPS41","NAAA","TMEM97","GRK4","GRM5","GSTM1","MSH6","SNX10","NENF","HABP2","HMGCL","HMGCR","AOX1","HSPE1","IGF1","IMPA1","INSM1","AR","KCNJ3","ARF4","LIPC","ART1","PCK1","MZB1","ATP5F1D","PFKFB1","PKLR","PLCB3","PLCG2","PLG","PMM1","POLRMT","PON3","PPP1R1A","PROS1","PSMB3","PTPN2","PCYT2","RAD52","RFC2","RLF","RRM1","ACSM3","SC5D","SDHC","SRSF2","SCG5","DST","AKR1D1","SREBF2","ITPRID2","TDO2","TM7SF2","TRAF6","C4BPB","C5","TTR","C8B","C9","XPA","ZBTB17","ZNF185","NARS2","CALCR","DCAF11","SLC4A4","SUCLG1","SELENBP1","TAF1C","USP14","RPS6KA5","DOCK4"]
SIGS = {
 "ours-12": pd.read_csv(f"{DIR}/final_panel.tsv", sep="\t")["gene"].tolist(),
 "Hoshida-186": HOSHIDA_UP + HOSHIDA_DN,
 "Nault-5": ["TAF9","RAMP3","JPT1","KRT19","RAN"],
 "Liang-Ferr-10": ["SLC7A11","G6PD","CISD1","CARS1","SLC1A5","ACACA","ACSL3","NQO1","NFS1","GPX4"],
 "Zhu-Metab-10": ["G6PD","LPCAT1","ME1","PRIM1","RRM2","TXNRD1","UCK2","CAD","DTYMK","ENTPD2"],
 "Wu-Metab-6": ["PRIM1","UCK2","SEPHS1","TXNRD1","SMS","GMPS"],
 "Xie-m6A-4": ["YTHDF2","IGF2BP3","VIRMA","ALKBH5"],
}

# ---- TCGA train (symbol-indexed log2 TPM) ----
clin = pd.read_csv(f"{DIR}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{DIR}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
tx = pd.read_csv(f"{DIR}/blca_log2tpm.tsv", sep="\t")
tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tcga = tx[[c for c in tx.columns if c in clin.index]]
def resolve(M, g):
    """return the symbol present in M.index (g or its alias), else None."""
    if g in M.index: return g
    a = ALIAS.get(g)
    return a if (a and a in M.index) else None
topvar = tcga.loc[:, TR].var(axis=1).nlargest(1000).index
def ucox(g):
    v = pd.to_numeric(tcga.loc[g, TR], errors="coerce").astype(float).values
    if np.nanstd(v) == 0: return 0.0
    z = (v - np.nanmean(v)) / np.nanstd(v)
    try: return abs(CoxPHFitter().fit(pd.DataFrame({"z": z, "time": ttr, "event": etr}), "time", "event").summary.loc["z", "coef"])
    except Exception: return 0.0
np_ours = len(SIGS["ours-12"])
SIGS["naive-12"] = list(pd.Series({g: ucox(g) for g in topvar}).nlargest(np_ours).index)
rng = np.random.default_rng(42); SIGS["random-12"] = list(rng.choice(list(tcga.index), np_ours, replace=False))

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
    out = []
    for x in g:
        r = resolve(M, x)
        out.append(rank_vec(pd.to_numeric(M.loc[r, cols], errors="coerce").astype(float).values) if r else np.full(len(cols), 0.5))
    return np.column_stack(out)
def C_of(s, t, e): return concordance_index(t, -s, e) if np.std(s) > 0 else np.nan

# ---- Direction 1: their genes -> our CGB ----
def cgb_train(g):
    use_g = [x for x in g if resolve(tcga, x) and len(set(tcga.loc[resolve(tcga, x), TR])) > 1]
    if not use_g: return None, []
    m = CGB(n_estimators=300, learning_rate=0.1, random_state=42).fit(
        feats(tcga, TR, use_g), Surv.from_arrays(etr.astype(bool), ttr))
    return m, use_g
rows = []
for pn, g in SIGS.items():
    m, use_g = cgb_train(g)
    r = dict(panel=pn, n_genes=len(g), n_in_tcga=len(use_g)); cs = []
    for n in COHORTS:
        E, ids, t, e = EXTD[n]; c = C_of(m.predict(feats(E, ids, use_g)), t, e) if m else np.nan
        r[f"C_{n}"] = round(c, 3); cs.append(c)
    r["mean_C"] = round(np.nanmean(cs), 3); rows.append(r)
d1 = pd.DataFrame(rows).sort_values("mean_C", ascending=False)
d1.to_csv(f"{DIR}/lihc_signature_benchmark.tsv", sep="\t", index=False)
pd.set_option("display.width", 220, "display.max_columns", 30)
print("=== Direction 1: their genes -> OUR CGB  (external C per cohort) ===")
print(d1.to_string(index=False))

# ---- Direction 2: our genes vs published under their scoring methods ----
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
COMPARE = ["ours-12", "Nault-5", "Liang-Ferr-10", "Zhu-Metab-10", "Wu-Metab-6", "Xie-m6A-4"]
mrows = []
for m, (ff, sf) in METHODS.items():
    for pn in COMPARE:
        g = SIGS[pn]; fit = ff(g) if ff else None
        r = dict(method=m, panel=pn); cs = []
        for n in COHORTS:
            E, ids, t, e = EXTD[n]; c = C_of(sf(E, ids, g, fit), t, e); r[f"C_{n}"] = round(c, 3); cs.append(c)
        r["mean_C"] = round(np.nanmean(cs), 3); mrows.append(r)
d2 = pd.DataFrame(mrows); d2.to_csv(f"{DIR}/lihc_method_matched.tsv", sep="\t", index=False)
print("\n=== Direction 2: OUR genes vs published under their scoring methods (mean external C) ===")
for m in METHODS:
    sub = d2[d2.method == m].sort_values("mean_C", ascending=False)
    print(f"--- {m} ---"); [print(f"   {r.panel:<15} mean={r.mean_C}  (GSE14520={r.C_GSE14520} ICGC={r.C_ICGC_LIRI}){'  <==OURS' if r.panel=='ours-12' else ''}") for _, r in sub.iterrows()]
print("\nsaved -> lihc_signature_benchmark.tsv, lihc_method_matched.tsv")
