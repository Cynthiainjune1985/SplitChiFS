"""STEP 10 -- Benchmark the manuscript's 6 feature-selection methods AND the published HCC
signatures against ours-12, all through the IDENTICAL training pipeline + model
(CGB on within-cohort rank features, trained on the TCGA-LIHC 80% TRAIN), validated on
the held-out 20% and BOTH external cohorts (GSE14520, ICGC-LIRI-JP).

The six selectors (elastic-net LASSO-Cox, univariate Cox, Random-Forest, RFE, FBED, SES)
each select a K=12 panel -- matched to ours-12 -- from a shared survival pre-screen pool
built on TRAIN only. FBED/SES/RFE/univariate operate on Cox martingale residuals (the
standard fast Cox surrogate); LASSO-Cox and RSF use the real sksurv survival models.
Selector implementations are a verbatim port of Rep/BRCA/10_featsel_benchmark.py; only
the landmark (24 mo) and K=12 differ.

Published HCC signature gene lists are identical to 07_benchmark_signatures.py
(Hoshida-186 is read from that script so the two stay in sync).

Output: lihc_featsel_benchmark.tsv, lihc_featsel_panels.json
"""
import json
import os
import re
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
from lifelines import CoxPHFitter  # noqa: E402
from lifelines.utils import concordance_index  # noqa: E402
from sklearn.linear_model import Ridge  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB  # noqa: E402
from sksurv.ensemble import RandomSurvivalForest  # noqa: E402
from sksurv.linear_model import CoxnetSurvivalAnalysis  # noqa: E402
from sksurv.util import Surv  # noqa: E402

D = os.path.dirname(os.path.abspath(__file__))
SEED, TOPK, POOL_N = 42, 12, 400
N_EST, LR, LMK = 300, 0.1, 24.0


def rank_vec(v):
    v = np.asarray(v, float)
    out = np.full(len(v), 0.5)
    k = ~np.isnan(v)
    if k.sum() < 3:
        return out
    out[k] = (pd.Series(v[k]).rank(method="average").values - 1.0) / (k.sum() - 1.0)
    return out


# ================= TRAIN data =================
clin = pd.read_csv(f"{D}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{D}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"].case_submitter_id if s in clin.index]
tx = pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t")
tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx = tx[[c for c in tx.columns if c in clin.index]]
ttr = clin.loc[TR, "time"].values.astype(float)
etr = clin.loc[TR, "event"].astype(int).values
print(f"train={len(TR)} (ev={etr.sum()})  unseen={len(UN)} (ev={int(clin.loc[UN,'event'].sum())})")

var = tx[TR].var(axis=1).sort_values(ascending=False)
pool0 = list(var.head(1000).index)
Xtr = tx.loc[pool0, TR].T.apply(pd.to_numeric, errors="coerce")
Xz = ((Xtr - Xtr.mean()) / Xtr.std().replace(0, 1.0)).fillna(0.0)

# Cox martingale residuals (fast Cox-surrogate target)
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
    return list(pd.Series(np.abs(m.coef_[:, j]), index=pool).sort_values(ascending=False).head(TOPK).index)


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
    if r1 <= 0 or r0 <= r1 or n - p1 <= 0:
        return 0.0
    return float(1 - fdist.cdf(((r0 - r1)) / (r1 / (n - p1)), 1, n - p1))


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
        return float(2 * (1 - tdist.cdf(abs(r * np.sqrt(dof / (1 - r * r))), dof)))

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

# ================= published HCC signatures =================
# Hoshida-186 lives as two long literals in 07_benchmark_signatures.py; pull them from
# there rather than duplicating, so the two scripts cannot drift apart.
_s = open(f"{D}/07_benchmark_signatures.py").read()


def _lit(name):
    m = re.search(rf"{name}\s*=\s*(\[[^\]]*\])", _s, re.S)
    return eval(m.group(1)) if m else []


GOLD = {
    "Hoshida-186": _lit("HOSHIDA_UP") + _lit("HOSHIDA_DN"),
    "Nault-5": ["TAF9", "RAMP3", "JPT1", "KRT19", "RAN"],
    "Liang-Ferr-10": ["SLC7A11", "G6PD", "CISD1", "CARS1", "SLC1A5", "ACACA", "ACSL3", "NQO1", "NFS1", "GPX4"],
    "Zhu-Metab-10": ["G6PD", "LPCAT1", "ME1", "PRIM1", "RRM2", "TXNRD1", "UCK2", "CAD", "DTYMK", "ENTPD2"],
    "Wu-Metab-6": ["PRIM1", "UCK2", "SEPHS1", "TXNRD1", "SMS", "GMPS"],
    "Xie-m6A-4": ["YTHDF2", "IGF2BP3", "VIRMA", "ALKBH5"],
}
OURS = pd.read_csv(f"{D}/final_panel.tsv", sep="\t")["gene"].tolist()
print(f"Hoshida-186 genes parsed: {len(GOLD['Hoshida-186'])}")

# ================= external cohorts =================
EXTD = f"{D}/external_data"
COH = {}
for nm in ("GSE14520", "ICGC_LIRI"):
    E = pd.read_csv(f"{EXTD}/{nm}/expr_symbol.tsv", sep="\t", index_col=0)
    E.columns = E.columns.astype(str)
    E = E[~E.index.duplicated(keep="first")]
    c = pd.read_csv(f"{EXTD}/{nm}/clinical_os.tsv", sep="\t", index_col=0)
    c.index = c.index.astype(str)
    ids = [s for s in c.index if s in E.columns]
    COH[nm] = (E, ids, c.loc[ids, "time"].values.astype(float), c.loc[ids, "event"].astype(int).values)
    print(f"  {nm}: n={len(ids)} events={int(COH[nm][3].sum())}")


def feats(E, samples, panel):
    av = set(E.index)
    return np.column_stack([rank_vec(pd.to_numeric(E.loc[g, samples], errors="coerce").astype(float).values)
                            if g in av else np.full(len(samples), 0.5) for g in panel])


def auc_at(t, e, s, T=LMK):
    y = np.full(len(t), np.nan)
    y = np.where((e == 1) & (t <= T), 1, y)
    y = np.where(t > T, 0, y)
    k = ~np.isnan(y)
    yy = y[k].astype(int)
    return roc_auc_score(yy, s[k]) if len(set(yy)) >= 2 else np.nan


def run_panel(name, raw):
    use = [g for g in raw if g in tx.index and tx.loc[g, TR].nunique() > 1]
    if not use:
        return None
    mdl = CGB(n_estimators=N_EST, learning_rate=LR, random_state=SEED).fit(feats(tx, TR, use), ytr_surv)
    row = dict(panel=name, n_genes=len(use))

    def ev(E, samples, t, e, tag):
        s = mdl.predict(feats(E, samples, use))
        C = concordance_index(t, -s, e)
        sz = (s - s.mean()) / (s.std() if s.std() > 0 else 1.0)
        r = CoxPHFitter().fit(pd.DataFrame({"s": sz, "time": t, "event": e}),
                              "time", "event").summary.loc["s"]
        a = auc_at(t, e, s)
        row[f"C_{tag}"] = round(C, 3)
        row[f"AUC24_{tag}"] = round(a, 3) if a == a else np.nan
        row[f"HR_{tag}"] = round(float(r["exp(coef)"]), 2)
        row[f"p_{tag}"] = float(r["p"])
        row[f"miss_{tag}"] = len([g for g in use if g not in set(E.index)])
        return C

    ev(tx, UN, clin.loc[UN, "time"].values.astype(float), clin.loc[UN, "event"].astype(int).values, "unseen")
    cs = [ev(COH[nm][0], COH[nm][1], COH[nm][2], COH[nm][3], nm) for nm in COH]
    row["mean_external_C"] = round(float(np.mean(cs)), 3)
    return row


rows = [run_panel("ours-12", OURS)]
for k, v in FS.items():
    if v:
        rows.append(run_panel(f"{k}-12", v))
for k, v in GOLD.items():
    rows.append(run_panel(k, v))

rng = np.random.default_rng(SEED)
rnd = [r for r in (run_panel(f"__r{i}", list(rng.choice(pool0, TOPK, replace=False)))
                   for i in range(30)) if r]
rows.append(dict(panel="random-12 (null, mean of 30)", n_genes=TOPK,
                 **{k: round(float(np.nanmean([r[k] for r in rnd])), 3)
                    for k in ("C_unseen", "C_GSE14520", "C_ICGC_LIRI", "mean_external_C")}))

out = pd.DataFrame([r for r in rows if r]).sort_values("mean_external_C", ascending=False)
out.to_csv(f"{D}/lihc_featsel_benchmark.tsv", sep="\t", index=False)
json.dump({"ours-12": OURS, **{f"{k}-12": v for k, v in FS.items() if v}, **GOLD},
          open(f"{D}/lihc_featsel_panels.json", "w"), indent=1)
show = ["panel", "n_genes", "C_unseen", "C_GSE14520", "C_ICGC_LIRI", "mean_external_C"]
print()
print(out[show].to_string(index=False))
print("\nsaved -> lihc_featsel_benchmark.tsv, lihc_featsel_panels.json")
