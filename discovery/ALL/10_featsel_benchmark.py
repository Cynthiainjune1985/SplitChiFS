"""STEP 10 -- Benchmark the manuscript's 6 feature-selection methods AND published
pediatric B-ALL prognostic signatures, all through the IDENTICAL training pipeline
+ model (CGB on within-cohort ranks, trained on the TARGET-ALL-P2 B-ALL 80% train),
validated on the locked UNSEEN 20% and on MP2PRT-ALL (external).

Feature-selection methods (the manuscript's six: elastic-net LASSO-Cox, univariate
Cox, Random-Forest, RFE, FBED, SES). Each selects a 20-gene panel from a shared
survival pre-screen pool on TRAIN only.  FBED/SES/RFE/univariate operate on Cox
martingale residuals (standard fast Cox-surrogate); LASSO-Cox and RSF use the real
sksurv survival models.  Published signatures use fixed literature gene lists.

Downstream model + cohorts are held FIXED across all panels, so differences reflect
the GENE SET / selection method, not the model.

PUBLISHED SIGNATURE PROVENANCE -- every list below was read from the primary paper
or its verbatim reproduction; none is reconstructed from memory.  Signatures whose
gene lists could NOT be verified are deliberately EXCLUDED rather than guessed:
  * Den Boer 2009 110-probe BCR-ABL1-like set  -- Lancet webappendix unavailable
  * Harvey 2010 "ROSE" clusters                -- no prognostic classifier published
                                                  (ROSE = "Recognition of Outliers by
                                                  Sampling Ends", a gene-SELECTION
                                                  method, not a risk score)
  * Leukemia 2020 9-gene B-ALL score           -- fully paywalled, unverifiable
See README for citations.  Several signatures are Affymetrix probe-set based; probes
with no modern gene symbol (e.g. 232539_at) are necessarily dropped, and legacy
LocusLink IDs (LOC54492 etc.) cannot be re-mapped -- both are reported per panel.

Output: featsel_benchmark.tsv
"""
import os
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
from lifelines import CoxPHFitter  # noqa: E402
from lifelines.utils import concordance_index  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402
from sklearn.linear_model import Ridge  # noqa: E402
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB  # noqa: E402
from sksurv.ensemble import RandomSurvivalForest  # noqa: E402
from sksurv.linear_model import CoxnetSurvivalAnalysis  # noqa: E402
from sksurv.util import Surv  # noqa: E402

D = os.path.dirname(os.path.abspath(__file__))
MP = f"{D}/external/mp2prt"
SEED, TOPK, POOL_N = 42, 20, 400
N_EST, LR = 300, 0.1

# ---- gene-symbol aliases: published lists use pre-HGNC-update names ----
ALIAS = {
    "IGJ": "JCHAIN", "CTGF": "CCN2", "CDC2": "CDK1", "H2AFZ": "H2AZ1",
    "BRRN1": "NCAPH", "P2RY5": "LPAR6", "GPR110": "ADGRF1", "KIAA0802": "KIAA0802",
    "MAPK1IP1L": "MAPK1IP1L", "C14orf32": "MAPK1IP1L", "LRRC62": "ELFN2",
    "PCLAF": "PCLAF",
}


def resolve(genes, available):
    """map published symbols onto this matrix; report what could not be found."""
    got, miss = [], []
    av = set(available)
    for g in genes:
        for cand in (g, ALIAS.get(g, g)):
            if cand in av and cand not in got:
                got.append(cand)
                break
        else:
            miss.append(g)
    return got, miss


def rank_vec(v):
    v = np.asarray(v, float)
    out = np.full(len(v), 0.5)
    k = ~np.isnan(v)
    if k.sum() < 3:
        return out
    r = pd.Series(v[k]).rank(method="average").values
    out[k] = (r - 1.0) / (len(r) - 1.0)
    return out


# ================= TRAIN data =================
clin = pd.read_csv(f"{D}/tall_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{D}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"].case if s in clin.index]
tx = pd.read_csv(f"{D}/tall_log2tpm.tsv", sep="\t")
tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx = tx[[c for c in tx.columns if c in clin.index]]
ttr = clin.loc[TR, "time"].values.astype(float)
etr = clin.loc[TR, "event"].astype(int).values
print(f"train={len(TR)} (ev={etr.sum()})  unseen={len(UN)} (ev={int(clin.loc[UN,'event'].sum())})")

# ---- candidate pool: top variance genes on train ----
var = tx[TR].var(axis=1).sort_values(ascending=False)
pool0 = list(var.head(1000).index)
Xtr = tx.loc[pool0, TR].T.apply(pd.to_numeric, errors="coerce")
Xz = (Xtr - Xtr.mean()) / Xtr.std().replace(0, 1.0)
Xz = Xz.fillna(0.0)

# ---- Cox martingale residuals (fast Cox-surrogate target) ----
H0 = np.zeros(len(ttr))
cum = 0.0
for tt in np.sort(np.unique(ttr)):
    d = np.sum((ttr == tt) & (etr == 1))
    n = np.sum(ttr >= tt)
    if n > 0 and d > 0:
        cum += d / n
    H0[ttr == tt] = cum
yres = etr - H0

corr = Xz[pool0].apply(lambda c: np.corrcoef(c.values, yres)[0, 1]).abs().sort_values(ascending=False)
pool = list(corr.head(POOL_N).index)
Zp = Xz[pool].values
ytr_surv = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
print(f"pool: {len(pool)} genes (top-{POOL_N} by |corr with martingale|)")


# ================= 6 feature-selection methods =================
def m_univariate():
    z = {}
    for j, g in enumerate(pool):
        try:
            r = CoxPHFitter().fit(pd.DataFrame({"x": Zp[:, j], "time": ttr, "event": etr}),
                                  "time", "event").summary.loc["x"]
            z[g] = abs(float(r["z"]))
        except Exception:
            z[g] = 0.0
    return list(pd.Series(z).sort_values(ascending=False).head(TOPK).index)


def m_lasso():
    m = CoxnetSurvivalAnalysis(l1_ratio=0.9, n_alphas=60, alpha_min_ratio=0.02,
                               max_iter=40000).fit(Zp, ytr_surv)
    nz = (np.abs(m.coef_) > 1e-8).sum(0)
    j = int(np.argmin(np.abs(nz - TOPK)))
    imp = pd.Series(np.abs(m.coef_[:, j]), index=pool)
    return list(imp.sort_values(ascending=False).head(TOPK).index)


def m_rf():
    rf = RandomSurvivalForest(n_estimators=250, min_samples_leaf=10, max_features="sqrt",
                              n_jobs=4, random_state=SEED).fit(Zp, ytr_surv)
    base = rf.score(Zp, ytr_surv)
    rng = np.random.default_rng(SEED)
    imp = {}
    for i, g in enumerate(pool):
        Xp = Zp.copy()
        Xp[:, i] = rng.permutation(Xp[:, i])
        imp[g] = base - rf.score(Xp, ytr_surv)
    return list(pd.Series(imp).sort_values(ascending=False).head(TOPK).index)


def m_rfe():
    idx = list(range(len(pool)))
    while len(idx) > TOPK:
        r = Ridge(alpha=1.0).fit(Zp[:, idx], yres)
        imp = np.abs(r.coef_)
        k = max(TOPK, int(len(idx) * 0.9))
        keep = np.argsort(imp)[-k:]
        idx = [idx[i] for i in sorted(keep)]
        if k == len(idx):
            idx = idx[:TOPK]
            break
    return [pool[i] for i in idx][:TOPK]


def _partial_p(gj, sel):
    import numpy.linalg as la
    from scipy.stats import f as fdist

    def rss(cols):
        if not cols:
            return float(np.sum((yres - yres.mean()) ** 2))
        A = np.column_stack([np.ones(len(yres))] + [Zp[:, c] for c in cols])
        beta, _, _, _ = la.lstsq(A, yres, rcond=None)
        return float(np.sum((yres - A @ beta) ** 2))

    r0, r1 = rss(sel), rss(sel + [gj])
    n, p1 = len(yres), len(sel) + 2
    if r1 <= 0 or r0 <= r1:
        return 0.0
    F = ((r0 - r1) / 1) / (r1 / (n - p1))
    return float(1 - fdist.cdf(F, 1, n - p1))


def m_fbed(alpha=0.05, rounds=2):
    remaining = list(range(len(pool)))
    sel = []
    for _ in range(rounds):
        added = False
        drop = [gj for gj in list(remaining) if _partial_p(gj, sel) >= alpha]
        while len(sel) < TOPK:
            cand = [(gj, _partial_p(gj, sel)) for gj in remaining if gj not in sel]
            cand = [(gj, p) for gj, p in cand if p < alpha]
            if not cand:
                break
            sel.append(min(cand, key=lambda x: x[1])[0])
            added = True
        remaining = [g for g in remaining if g not in drop]
        if not added or len(sel) >= TOPK:
            break
    changed = True
    while changed and sel:
        changed = False
        for gj in list(sel):
            rest = [g for g in sel if g != gj]
            if _partial_p(gj, rest) > alpha:
                sel.remove(gj)
                changed = True
                break
    if len(sel) < TOPK:
        for i in range(len(pool)):
            if i not in sel:
                sel.append(i)
            if len(sel) >= TOPK:
                break
    return [pool[i] for i in sel[:TOPK]]


def m_ses(alpha=0.05):
    import numpy.linalg as la
    from scipy.stats import t as tdist

    def pcorr_p(a, b, given):
        if given.shape[1] == 0:
            r = np.corrcoef(a, b)[0, 1]
        else:
            A = np.column_stack([np.ones(len(a)), given])
            ra = a - A @ la.lstsq(A, a, rcond=None)[0]
            rb = b - A @ la.lstsq(A, b, rcond=None)[0]
            r = np.corrcoef(ra, rb)[0, 1]
        n, k = len(a), given.shape[1]
        dof = n - k - 2
        if dof <= 0 or abs(r) >= 1:
            return 0.0
        tstat = r * np.sqrt(dof / (1 - r * r))
        return float(2 * (1 - tdist.cdf(abs(tstat), dof)))

    order_g = list(np.argsort(corr[pool].values)[::-1])
    sel = []
    for gj in order_g:
        if len(sel) >= TOPK:
            break
        if not any(pcorr_p(Zp[:, gj], yres, Zp[:, [s]]) > alpha for s in sel):
            sel.append(gj)
    if len(sel) < TOPK:
        for gj in order_g:
            if gj not in sel:
                sel.append(gj)
            if len(sel) >= TOPK:
                break
    return [pool[i] for i in sel[:TOPK]]


print("selecting panels ...")
FS = {}
for name, fn in [("LASSO-Cox", m_lasso), ("Univariate-Cox", m_univariate),
                 ("Random-Forest", m_rf), ("RFE", m_rfe), ("FBED", m_fbed), ("SES", m_ses)]:
    try:
        FS[name] = fn()
        print(f"  {name}: {FS[name][:6]}...")
    except Exception as ex:
        print(f"  {name} FAILED: {type(ex).__name__}: {ex}")
        FS[name] = []

# ================= published pediatric B-ALL signatures =================
# Kang H et al., Blood 2010;115(7):1394-1405 (PMID 19880498) -- COG P9906.
# 42 probe sets / 38 unique genes associated with relapse-free survival
# (supplemental Table S4).  Named symbols only; 5 probes have no gene symbol and
# 4 legacy LocusLink IDs (LOC54492/LOC26010/LOC400581/MGC12916) are unmappable.
KANG_RFS = ["BMPR1B", "RGS2", "LDB3", "PON2", "CDC42EP3", "SEMA6A", "SCHIP1", "IGJ",
            "CTGF", "GRAMD1C", "NFKBIB", "ECM1", "TTYH2", "NRXN3", "NT5E", "RGS1",
            "NR4A3", "BTG3", "CD2", "MDFIC", "DDX21", "TSPAN7", "FMNL2",
            "MAPK1IP1L", "VPREB1", "UBE2E3", "ELFN2", "KCNQ5", "CHST2"]
# Kang 2010 supplemental Table S5 -- 23 probe sets, day-29 MRD classifier.
KANG_MRD = ["MPP6", "KLF4", "CDC42EP3", "PARP15", "EPB41L2", "BAALC", "DTX1",
            "MYBL2", "TNFSF4", "E2F8", "KCNK12", "PHLDB2", "P2RY5", "IRF4",
            "OPN3", "CD99"]
# Flotho C et al., Blood 2007;110(4):1271-1277 (PMID 17456722), Table 1 -- 14-gene
# proliferation signature retaining independent prognostic significance.
# (childhood ALL overall, B-lineage-dominant but not B-ALL-exclusive)
FLOTHO = ["TOP2A", "RNASEH2A", "POLA2", "CKS1B", "CCNB2", "CDC2", "MAD2L1",
          "BRRN1", "KLF7", "BUB3", "NUSAP1", "H2AFZ", "EXO1"]
# COG/St. Jude Ph-like (BCR-ABL1-like) TaqMan LDA predictor, Harvey RC et al.,
# Blood 2013;122(21):826; gene list per Aldoss/Tasian (PMC8649641) and
# IJMS 2020 (PMC7139642).  SUBTYPE classifier used prognostically by proxy.
PHLIKE15 = ["IGJ", "SPATS2L", "MUC4", "CRLF2", "CA6", "NRXN3", "BMPR1B", "GPR110",
            "CHN2", "SEMA6A", "PON2", "SLC2A5", "S100Z", "TP53INP1", "IFITM1"]
PHLIKE8 = ["IGJ", "SPATS2L", "CA6", "NRXN3", "MUC4", "CRLF2", "GPR110", "BMPR1B"]

GOLD = {
    "Kang-2010-RFS": KANG_RFS,
    "Kang-2010-MRD": KANG_MRD,
    "Flotho-2007-prolif": FLOTHO,
    "Ph-like-15 (LDA)": PHLIKE15,
    "Ph-like-8 (LDA)": PHLIKE8,
    "CRLF2-only": ["CRLF2"],          # single-marker clinical baseline
    "MKI67-only": ["MKI67"],          # proliferation baseline
}

OURS = pd.read_csv(f"{D}/final_panel.tsv", sep="\t")["gene"].tolist()

# ================= external cohort =================
full = f"{MP}/expr_tpm_log2.tsv"
bench = f"{MP}/expr_bench_log2.tsv"
if os.path.exists(full):
    ext = pd.read_csv(full, sep="\t", index_col=0)
    ext.index = ext.pop("gene_name").values
    print("external: FULL MP2PRT matrix")
else:
    ext = pd.read_csv(bench, sep="\t", index_col=0)
    print("external: benchmark-subset MP2PRT matrix")
import json  # noqa: E402
f2c = json.load(open(f"{MP}/file2case.json"))
ext.columns = [f2c.get(c, c) for c in ext.columns]
ext = ext.loc[:, ~ext.columns.duplicated(keep="first")]
ext = ext[~ext.index.duplicated(keep="first")]

ecl = pd.read_csv(f"{MP}/clinical.tsv", sep="\t")
ecl = ecl[ecl["os_mo"].notna() & (ecl["os_mo"] > 0)]
ecl = ecl[ecl["dx"].astype(str).str.contains("precursor B|B ALL|B-cell", case=False, na=False)]
eclin = (ecl.rename(columns={"os_mo": "time"})[["case", "time", "event"]]
         .drop_duplicates("case").set_index("case"))
ES = [s for s in eclin.index if s in ext.columns]
print(f"external: n={len(ES)} ev={int(eclin.loc[ES,'event'].sum())}")


def feats(expr, samples, panel):
    cols = {}
    for g in panel:
        if g in expr.index:
            cols[g] = pd.Series(rank_vec(pd.to_numeric(expr.loc[g, samples],
                                                       errors="coerce").astype(float).values),
                                index=samples)
        else:
            cols[g] = pd.Series(np.full(len(samples), 0.5), index=samples)
    return pd.DataFrame(cols)[panel]


def landmark_y(t, e, T):
    """binary label at landmark T: 1=died by T, 0=alive past T, NaN=censored before T."""
    y = np.full(len(t), np.nan)
    y = np.where((e == 1) & (t <= T), 1, y)
    return np.where(t > T, 0, y)


def auc_at(t, e, s, T):
    y = landmark_y(t, e, T)
    k = ~np.isnan(y)
    yy = y[k].astype(int)
    return roc_auc_score(yy, s[k]) if len(set(yy)) >= 2 else np.nan


def run_panel(name, panel_raw):
    panel, miss = resolve(panel_raw, set(tx.index) | set(ext.index))
    if not panel:
        return None
    Ftr = feats(tx, TR, panel)
    mdl = CGB(n_estimators=N_EST, learning_rate=LR, random_state=SEED).fit(Ftr.values, ytr_surv)

    def ev(expr, samples, cl, horizons):
        F = feats(expr, samples, panel)
        s = mdl.predict(F.values)
        t = cl.loc[samples, "time"].values.astype(float)
        e = cl.loc[samples, "event"].astype(int).values
        C = concordance_index(t, -s, e)
        sz = (s - s.mean()) / (s.std() if s.std() > 0 else 1.0)
        r = CoxPHFitter().fit(pd.DataFrame({"s": sz, "time": t, "event": e}),
                              "time", "event").summary.loc["s"]
        aucs = [auc_at(t, e, s, T) for T in horizons]
        return C, float(r["exp(coef)"]), float(r["p"]), aucs

    cu, hu, pu, au = ev(tx, UN, clin, [24, 60])
    ce, he, pe, ae = ev(ext, ES, eclin, [24, 60, 120])
    rnd = lambda x: round(x, 3) if x == x else np.nan  # noqa: E731
    return dict(panel=name, n_genes=len(panel), n_missing=len(miss),
                C_unseen=round(cu, 3), AUC24_unseen=rnd(au[0]), AUC60_unseen=rnd(au[1]),
                HR_unseen=round(hu, 2), p_unseen=pu,
                C_external=round(ce, 3), AUC24_ext=rnd(ae[0]), AUC60_ext=rnd(ae[1]),
                AUC120_ext=rnd(ae[2]), HR_external=round(he, 2), p_external=pe,
                panel_genes=";".join(panel), missing=",".join(miss) if miss else "")


json.dump({"ours-BALL-27": OURS, **{f"{k}-20": v for k, v in FS.items() if v}, **GOLD},
          open(f"{D}/benchmark_panels.json", "w"), indent=1)

rows = []
print("\nevaluating panels ...")
r = run_panel("ours-BALL-27", OURS)
rows.append(r)
for k, v in FS.items():
    if v:
        rows.append(run_panel(f"{k}-20", v))
for k, v in GOLD.items():
    rows.append(run_panel(k, v))

# random-20 null distribution
rng = np.random.default_rng(SEED)
rnd = [run_panel(f"__rnd{i}", list(rng.choice(pool0, TOPK, replace=False))) for i in range(30)]
rnd = [r for r in rnd if r]
mean_of = lambda k: round(float(np.nanmean([r[k] for r in rnd])), 3)  # noqa: E731
rows.append(dict(panel="random-20 (null, mean of 30)", n_genes=TOPK, n_missing=0,
                 C_unseen=mean_of("C_unseen"), AUC24_unseen=mean_of("AUC24_unseen"),
                 AUC60_unseen=mean_of("AUC60_unseen"),
                 HR_unseen=round(float(np.mean([r["HR_unseen"] for r in rnd])), 2), p_unseen=np.nan,
                 C_external=mean_of("C_external"), AUC24_ext=mean_of("AUC24_ext"),
                 AUC60_ext=mean_of("AUC60_ext"), AUC120_ext=mean_of("AUC120_ext"),
                 HR_external=round(float(np.mean([r["HR_external"] for r in rnd])), 2),
                 p_external=np.nan, panel_genes="", missing=""))

out = pd.DataFrame([r for r in rows if r]).sort_values("C_external", ascending=False)
out.to_csv(f"{D}/featsel_benchmark.tsv", sep="\t", index=False)
print()
print(out.drop(columns=["missing", "panel_genes"]).to_string(index=False))
print("\nsaved -> featsel_benchmark.tsv")
miss_rep = out[out.n_missing > 0][["panel", "n_missing", "missing"]]
if len(miss_rep):
    print("\ngenes not found in these matrices (dropped, not imputed into the panel):")
    print(miss_rep.to_string(index=False))
