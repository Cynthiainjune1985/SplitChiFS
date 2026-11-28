"""STEP 6 -- EXTERNAL validation of the frozen TARGET-ALL-P2 B-ALL model.

Applies the frozen 27-gene Componentwise GB model (model.pkl, trained on the
141-case TARGET-ALL-P2 B-ALL train split) to an independent pediatric B-ALL
cohort:

  MP2PRT-ALL (GDC, RNA-seq, 1479 cases / 136 deaths)  external/mp2prt

MP2PRT played NO part in discovery/selection/training -> truly external.
Encoding = within-cohort quantile RANK [0,1] of expression (same as step 5;
rank is monotone-invariant, so it neutralizes any library-size/batch offset).
Panel genes absent -> imputed to rank 0.5.  KM split uses the FROZEN
train-median cutoff -- no external label is used to pick a threshold.

Risk-stratum caveat (recorded up front, not after seeing results): MP2PRT is
COG standard-risk B-ALL (9% mortality, median age 4.1y) while the training arm
is relapse-enriched TARGET-P2 (46% mortality, median age 7.9y).  This is a
harder, out-of-stratum test than a like-for-like replication.

Outputs: external_metrics.tsv, external_km.png
"""
import os
import pickle
import warnings

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index
from sklearn.metrics import roc_auc_score

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

warnings.filterwarnings("ignore")

DIR = os.path.dirname(os.path.abspath(__file__))
MP = f"{DIR}/external/mp2prt"

M = pickle.load(open(f"{DIR}/model.pkl", "rb"))
mdl, panel, CUT = M["model"], M["panel"], M["cut_value"]
print(f"frozen model: {len(panel)} genes, train-median cutoff={CUT:.4f}")


def rank_vec(v):
    v = np.asarray(v, float)
    out = np.full(len(v), 0.5)
    keep = ~np.isnan(v)
    if keep.sum() < 3:
        return out
    r = pd.Series(v[keep]).rank(method="average").values
    out[keep] = (r - 1.0) / (len(r) - 1.0) if len(r) > 1 else 0.5
    return out


def feats_from(expr_by_sym, samples):
    cols, miss = {}, []
    for g in panel:
        if g in expr_by_sym.index:
            vals = pd.to_numeric(expr_by_sym.loc[g, samples], errors="coerce").astype(float).values
            cols[g] = pd.Series(rank_vec(vals), index=samples)
        else:
            miss.append(g)
            cols[g] = pd.Series(np.full(len(samples), 0.5), index=samples)
    return pd.DataFrame(cols)[panel], miss


def landmark_y(t, e, T):
    y = np.full(len(t), np.nan)
    y = np.where((e == 1) & (t <= T), 1, y)
    return np.where(t > T, 0, y)


def auc_at(t, e, s, T):
    y = landmark_y(t, e, T)
    k = ~np.isnan(y)
    yy = y[k].astype(int)
    return roc_auc_score(yy, s[k]) if len(set(yy)) >= 2 else np.nan


def evaluate(name, expr_by_sym, clin):
    samples = [s for s in clin.index if s in expr_by_sym.columns]
    F, miss = feats_from(expr_by_sym, samples)
    s = mdl.predict(F.loc[samples, panel].values)
    tt = clin.loc[samples, "time"].values.astype(float)
    ee = clin.loc[samples, "event"].astype(int).values
    C = concordance_index(tt, -s, ee)
    sz = (s - s.mean()) / (s.std() if s.std() > 0 else 1.0)
    rc = CoxPHFitter().fit(pd.DataFrame({"s": sz, "time": tt, "event": ee}),
                           "time", "event").summary.loc["s"]
    HRc, clo, chh, pc = (float(rc["exp(coef)"]), float(rc["exp(coef) lower 95%"]),
                         float(rc["exp(coef) upper 95%"]), float(rc["p"]))
    hi = (s >= CUT).astype(int)
    if hi.sum() and (1 - hi).sum():
        rb = CoxPHFitter().fit(pd.DataFrame({"hi": hi, "time": tt, "event": ee}),
                               "time", "event").summary.loc["hi"]
        HRb, pb = float(rb["exp(coef)"]), float(rb["p"])
        kmp = logrank_test(tt[hi == 1], tt[hi == 0], ee[hi == 1], ee[hi == 0]).p_value
    else:
        HRb = pb = kmp = np.nan
    print(f"  {name:<12} n={len(samples)} ev={int(ee.sum())} miss={len(miss)}  C={C:.3f}  "
          f"HR/SD={HRc:.2f}[{clo:.2f},{chh:.2f}] p={pc:.2g}  HRb={HRb:.2f} p={pb:.2g}  "
          f"KM_p={kmp:.2g}")
    if miss:
        print(f"    missing panel genes: {miss}")
    return (dict(cohort=name, n=len(samples), events=int(ee.sum()), missing_genes=len(miss),
                 C=round(C, 3), HR_perSD=round(HRc, 2), HR_perSD_lo=round(clo, 2),
                 HR_perSD_hi=round(chh, 2), HR_perSD_p=pc, HRb=round(HRb, 2), HRb_p=pb,
                 AUC36=round(auc_at(tt, ee, s, 36), 3), AUC60=round(auc_at(tt, ee, s, 60), 3),
                 AUC120=round(auc_at(tt, ee, s, 120), 3), KM_p=kmp),
            (name, s, tt, ee, hi))


# ================= MP2PRT-ALL =================
cl = pd.read_csv(f"{MP}/clinical.tsv", sep="\t")
cl = cl[cl["os_mo"].notna() & (cl["os_mo"] > 0)]
# restrict to B-lineage diagnoses to match the training cohort's lineage
BCELL = cl["dx"].astype(str).str.contains("precursor B|B ALL|B-cell", case=False, na=False)
cl_b = cl[BCELL].copy()
print(f"MP2PRT clinical: {len(cl)} usable OS; B-lineage-labelled {len(cl_b)}")
clin = (cl_b.rename(columns={"os_mo": "time"})[["case", "time", "event"]]
        .drop_duplicates("case").set_index("case"))

import json  # noqa: E402

# The full MP2PRT matrix (19944 genes, ~476 MB) is regenerated by
# 00_download.sh + 00a_assemble.py.  Only the 27 panel genes are ever used here
# -- rank encoding is per-gene across samples -- so a panel-subset matrix
# reproduces this step exactly and is what ships in the repo.
full = f"{MP}/expr_tpm_log2.tsv"
if os.path.exists(full):
    ex = pd.read_csv(full, sep="\t", index_col=0)
    ex.index = ex.pop("gene_name").values
    print("using FULL MP2PRT matrix")
else:
    ex = pd.read_csv(f"{MP}/expr_panel_log2.tsv", sep="\t", index_col=0)
    print("using panel-subset MP2PRT matrix (equivalent for this step)")

f2c = json.load(open(f"{MP}/file2case.json"))
ex.columns = [f2c.get(c, c) for c in ex.columns]
ex = ex.loc[:, ~ex.columns.duplicated(keep="first")]
ex = ex[~ex.index.duplicated(keep="first")]
print(f"MP2PRT expression: genes={ex.shape[0]} x samples={ex.shape[1]}")

rows, curves = [], []
r, c = evaluate("MP2PRT-ALL", ex, clin)
rows.append(r)
curves.append(c)

pd.DataFrame(rows).to_csv(f"{DIR}/external_metrics.tsv", sep="\t", index=False)

fig, axes = plt.subplots(1, len(curves), figsize=(6 * len(curves), 5), squeeze=False)
for ax, (name, s, tt, ee, hi) in zip(axes[0], curves):
    km = KaplanMeierFitter()
    for grp, lab, col in [(1, "high risk", "#c0392b"), (0, "low risk", "#2471a3")]:
        m = hi == grp
        if m.sum():
            km.fit(tt[m], ee[m], label=f"{lab} (n={int(m.sum())})").plot_survival_function(ax=ax, color=col, ci_show=True)
    p = logrank_test(tt[hi == 1], tt[hi == 0], ee[hi == 1], ee[hi == 0]).p_value
    ax.set_title(f"{name}  (frozen cutoff)  log-rank p={p:.3g}")
    ax.set_xlabel("months")
    ax.set_ylabel("overall survival")
plt.tight_layout()
plt.savefig(f"{DIR}/external_km.png", dpi=150)
print("saved -> external_metrics.tsv, external_km.png")
