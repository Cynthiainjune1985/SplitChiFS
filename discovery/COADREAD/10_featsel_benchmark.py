"""STEP 10 (COADREAD) -- benchmark the manuscript's 6 feature-selection methods AND the
published colorectal prognostic signatures, all through the IDENTICAL training
pipeline + model (CGB on within-cohort ranks, trained on the TCGA-COADREAD 80% train fold),
validated on the held-out 20% + two colorectal external cohorts.

Feature-selection methods (the manuscript's six: elastic-net LASSO-Cox, univariate Cox,
Random-Forest, RFE, FBED, SES). Each selects a TOPK-gene panel from a shared survival
pre-screen pool on TRAIN only. FBED/SES/RFE/univariate operate on Cox martingale residuals
(standard fast Cox-surrogate); LASSO-Cox and RSF use the real sksurv survival models.
Published signatures use fixed gene lists (see published_signatures.py for provenance).

Downstream model + cohorts are held FIXED across all panels -- differences reflect the
gene set / selection method, not the model (the manuscript's design).

Outputs: crc_featsel_benchmark.tsv (long: panel x cohort x metrics)
         crc_featsel_summary.tsv   (wide: mean over the 2 externals)
         crc_featsel_panels.json   (the genes each method/signature selected)
"""
import os, json, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import Ridge
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB, RandomSurvivalForest
from sksurv.linear_model import CoxnetSurvivalAnalysis
from published_signatures import GOLD, ALIAS

D = os.path.dirname(os.path.abspath(__file__)); EXTD = f"{D}/external_data"
SEED = 42; TOPK = 20; POOL_N = 400; LMK = 36.0
EXTNAMES = ["GSE39582", "GSE17536"]
np.random.seed(SEED)

def resolve(g, av):
    if g in av: return g
    for a in ALIAS.get(g, []):
        if a in av: return a
    return None
def rank_vec(v):
    v = np.asarray(v, float); o = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1); return o
def feats(E, s, panel):
    av = set(E.index)
    cols = []
    for g in panel:
        r = resolve(g, av)
        cols.append(rank_vec(pd.to_numeric(E.loc[r, s], errors="coerce").astype(float).values)
                    if r else np.full(len(s), 0.5))
    return np.column_stack(cols)
def lm(t, e, T):
    y = np.full(len(t), np.nan); y = np.where((e == 1) & (t <= T), 1, y); y = np.where(t > T, 0, y); return y

# ================= TRAIN data =================
clin = pd.read_csv(f"{D}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{D}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"].case_submitter_id if s in clin.index]
tx = pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t")
tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx = tx[[c for c in tx.columns if c in clin.index]]
ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
ytr_surv = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))

var = tx[TR].var(axis=1).sort_values(ascending=False)
pool0 = list(var.head(1000).index)
Xtr = tx.loc[pool0, TR].T.apply(pd.to_numeric, errors="coerce")
Xz = (Xtr - Xtr.mean()) / Xtr.std().replace(0, 1.0); Xz = Xz.fillna(0.0)

# ---- Nelson-Aalen baseline -> Cox martingale residuals (fast Cox-surrogate target) ----
H0 = np.zeros(len(ttr)); cum = 0.0
for tt in np.sort(np.unique(ttr)):
    d = np.sum((ttr == tt) & (etr == 1)); n = np.sum(ttr >= tt)
    if n > 0 and d > 0: cum += d / n
    H0[ttr == tt] = cum
yres = etr - H0

corr = Xz[pool0].apply(lambda c: np.corrcoef(c.values, yres)[0, 1]).abs().sort_values(ascending=False)
pool = list(corr.head(POOL_N).index)
Zp = Xz[pool].values
print(f"pool: {len(pool)} genes (top-{POOL_N} by |corr with martingale|)")

# ================= the 6 feature-selection methods =================
def m_univariate():
    z = {}
    for j, g in enumerate(pool):
        try:
            r = CoxPHFitter().fit(pd.DataFrame({"x": Zp[:, j], "time": ttr, "event": etr}),
                                  "time", "event").summary.loc["x"]
            z[g] = abs(float(r["z"]))
        except Exception: z[g] = 0.0
    return list(pd.Series(z).sort_values(ascending=False).head(TOPK).index)
def m_lasso():
    m = CoxnetSurvivalAnalysis(l1_ratio=0.9, n_alphas=60, alpha_min_ratio=0.02, max_iter=40000).fit(Zp, ytr_surv)
    nz = (np.abs(m.coef_) > 1e-8).sum(0); j = int(np.argmin(np.abs(nz - TOPK)))
    return list(pd.Series(np.abs(m.coef_[:, j]), index=pool).sort_values(ascending=False).head(TOPK).index)
def m_rf():
    rf = RandomSurvivalForest(n_estimators=250, min_samples_leaf=10, max_features="sqrt",
                              n_jobs=4, random_state=SEED).fit(Zp, ytr_surv)
    base = rf.score(Zp, ytr_surv); rng = np.random.default_rng(SEED); imp = {}
    for i, g in enumerate(pool):
        Xp = Zp.copy(); Xp[:, i] = rng.permutation(Xp[:, i]); imp[g] = base - rf.score(Xp, ytr_surv)
    return list(pd.Series(imp).sort_values(ascending=False).head(TOPK).index)
def m_rfe():
    idx = list(range(len(pool)))
    while len(idx) > TOPK:
        r = Ridge(alpha=1.0).fit(Zp[:, idx], yres)
        imp = np.abs(r.coef_); k = max(TOPK, int(len(idx) * 0.9)); keep = np.argsort(imp)[-k:]
        idx = [idx[i] for i in sorted(keep)]
        if k == len(idx): idx = idx[:TOPK]; break
    return [pool[i] for i in idx][:TOPK]
def _partial_p(gj, sel):
    import numpy.linalg as la
    from scipy.stats import f as fdist
    def rss(cols):
        if not cols: return float(np.sum((yres - yres.mean()) ** 2))
        A = np.column_stack([np.ones(len(yres))] + [Zp[:, c] for c in cols])
        beta, _, _, _ = la.lstsq(A, yres, rcond=None); return float(np.sum((yres - A @ beta) ** 2))
    r0 = rss(sel); r1 = rss(sel + [gj]); n = len(yres); p1 = len(sel) + 2
    if r1 <= 0 or r0 <= r1: return 0.0
    F = ((r0 - r1) / 1) / (r1 / (n - p1)); return float(1 - fdist.cdf(F, 1, n - p1))
def m_fbed(alpha=0.05, rounds=2):
    remaining = list(range(len(pool))); sel = []
    for _ in range(rounds):
        added = False
        drop = [gj for gj in list(remaining) if _partial_p(gj, sel) >= alpha]
        while len(sel) < TOPK:
            cand = [(gj, _partial_p(gj, sel)) for gj in remaining if gj not in sel]
            cand = [(gj, p) for gj, p in cand if p < alpha]
            if not cand: break
            sel.append(min(cand, key=lambda x: x[1])[0]); added = True
        remaining = [g for g in remaining if g not in drop]
        if not added or len(sel) >= TOPK: break
    changed = True
    while changed and sel:
        changed = False
        for gj in list(sel):
            rest = [g for g in sel if g != gj]
            if _partial_p(gj, rest) > alpha: sel.remove(gj); changed = True; break
    if len(sel) < TOPK:
        for i in range(len(pool)):
            if i not in sel: sel.append(i)
            if len(sel) >= TOPK: break
    return [pool[i] for i in sel[:TOPK]]
def m_ses(alpha=0.05):
    from scipy.stats import t as tdist
    import numpy.linalg as la
    def pcorr_p(a, b, given):
        if given.shape[1] == 0:
            r = np.corrcoef(a, b)[0, 1]
        else:
            A = np.column_stack([np.ones(len(a)), given])
            ra = a - A @ la.lstsq(A, a, rcond=None)[0]; rb = b - A @ la.lstsq(A, b, rcond=None)[0]
            r = np.corrcoef(ra, rb)[0, 1]
        n = len(a); k = given.shape[1]; dof = n - k - 2
        if dof <= 0 or abs(r) >= 1: return 0.0
        tstat = r * np.sqrt(dof / (1 - r * r)); return float(2 * (1 - tdist.cdf(abs(tstat), dof)))
    order_g = list(np.argsort(corr[pool].values)[::-1]); sel = []
    for gj in order_g:
        if len(sel) >= TOPK: break
        if not any(pcorr_p(Zp[:, gj], yres, Zp[:, [s]]) > alpha for s in sel): sel.append(gj)
    if len(sel) < TOPK:
        for gj in order_g:
            if gj not in sel: sel.append(gj)
            if len(sel) >= TOPK: break
    return [pool[i] for i in sel[:TOPK]]

print("selecting panels ...")
FS = {}
for name, fn in [("LASSO-Cox", m_lasso), ("Univariate-Cox", m_univariate), ("Random-Forest", m_rf),
                 ("RFE", m_rfe), ("FBED", m_fbed), ("SES", m_ses)]:
    try: FS[name] = fn(); print(f"  {name}: {FS[name][:6]}...")
    except Exception as ex: print(f"  {name} FAILED: {type(ex).__name__}: {ex}"); FS[name] = []

ours = pd.read_csv(f"{D}/final_panel.tsv", sep="\t").gene.tolist()
OURS = {f"ours-{len(ours)}": ours}
KIND = {**{k: "deployed" for k in OURS}, **{k: "FS-method" for k in FS}, **{k: "published" for k in GOLD}}
ALL = {**OURS, **FS, **GOLD}

# ================= validation cohorts =================
COH = [("TCGA-unseen", tx, UN, clin.loc[UN, "time"].values.astype(float), clin.loc[UN, "event"].astype(int).values)]
for nm in EXTNAMES:
    E = pd.read_csv(f"{EXTD}/{nm}/expr_symbol.tsv", sep="\t", index_col=0)
    E = E[~E.index.duplicated(keep="first")]
    cl = pd.read_csv(f"{EXTD}/{nm}/clinical_os.tsv", sep="\t", index_col=0)
    E.columns = E.columns.astype(str); cl.index = cl.index.astype(str)
    ss = [x for x in cl.index if x in E.columns]; cl = cl.loc[ss]
    COH.append((nm, E, ss, cl.time.values.astype(float), cl.event.astype(int).values))

def metr(s, t, e):
    if np.std(s) == 0: return np.nan, np.nan, np.nan, np.nan
    C = concordance_index(t, -s, e); sz = (s - s.mean()) / (s.std() or 1)
    try:
        rc = CoxPHFitter().fit(pd.DataFrame({"s": sz, "time": t, "event": e}), "time", "event").summary.loc["s"]
        HR = float(rc["exp(coef)"]); pv = float(rc["p"])
    except Exception: HR = np.nan; pv = np.nan
    y = lm(t, e, LMK); k = ~np.isnan(y)
    A = roc_auc_score(y[k].astype(int), s[k]) if k.sum() and len(set(y[k])) >= 2 else np.nan
    return round(C, 3), (round(A, 3) if A == A else np.nan), (round(HR, 2) if HR == HR else np.nan), pv

print("\ntraining+validating each panel through the identical CGB-on-rank pipeline ...")
long_rows = []; summ = []
for name, panel in ALL.items():
    if not panel: continue
    use = [g for g in panel if g in tx.index and tx.loc[g, TR].nunique() > 1]
    if not use:
        print(f"  {name:<18} SKIPPED (no panel gene measured on TCGA-COADREAD)"); continue
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, use), ytr_surv)
    per = {}
    for cn, E, ss, t, e in COH:
        C, A, HR, p = metr(mdl.predict(feats(E, ss, use)), t, e)
        per[cn] = (C, A, HR, p)
        long_rows.append(dict(panel=name, kind=KIND[name], cohort=cn, n=len(ss), events=int(e.sum()),
                              n_genes=len(use), C=C, AUC36=A, HR_perSD=HR, p=p))
    ext = [per[c] for c in EXTNAMES]
    nsig = sum(1 for c in EXTNAMES if per[c][3] == per[c][3] and per[c][3] < 0.05)
    summ.append(dict(panel=name, kind=KIND[name], n_genes=len(use), n_requested=len(panel),
                     mean_C=round(float(np.nanmean([x[0] for x in ext])), 3),
                     mean_AUC36=round(float(np.nanmean([x[1] for x in ext])), 3),
                     mean_HR=round(float(np.nanmean([x[2] for x in ext])), 2),
                     sig_of_2=f"{nsig}/{len(EXTNAMES)}", TCGA_unseen=per["TCGA-unseen"][0],
                     **{c: per[c][0] for c in EXTNAMES}))
    print(f"  {name:<18} genes={len(use):<3} meanExtC={summ[-1]['mean_C']:.3f}  sig={nsig}/{len(EXTNAMES)}")

LONG = pd.DataFrame(long_rows); LONG.to_csv(f"{D}/crc_featsel_benchmark.tsv", sep="\t", index=False)
SUMM = pd.DataFrame(summ).sort_values("mean_C", ascending=False)
SUMM.to_csv(f"{D}/crc_featsel_summary.tsv", sep="\t", index=False)
json.dump({k: v for k, v in ALL.items() if v}, open(f"{D}/crc_featsel_panels.json", "w"), indent=1)
pd.set_option("display.width", 250)
print("\n=== COADREAD panel benchmark (mean over 2 colorectal external cohorts) ===")
print(SUMM.to_string(index=False))
print("\nsaved -> crc_featsel_benchmark.tsv, crc_featsel_summary.tsv, crc_featsel_panels.json")
