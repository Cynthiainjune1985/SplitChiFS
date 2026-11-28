"""STEP 5 -- Componentwise Gradient Boosting: train on 80%, validate on UNSEEN 20%.

Mirrors run_model.py:
  * Features = within-cohort QUANTILE RANK [0,1] of log2(TPM+1) for the LASSO
    panel genes.  Ranks are computed within each split independently (label-free,
    platform-invariant) -- the train ranking never sees unseen samples and vice
    versa.
  * Model = ComponentwiseGradientBoostingSurvivalAnalysis (n=300, lr=0.1, seed=42)
    fit on the 256 TRAIN cases.
  * Risk cutoff for the KM high/low split is FROZEN as the median train risk and
    applied to the unseen set (no unseen label/threshold leakage).

Validation cohorts reported: TRAIN (resubstitution, for reference) and UNSEEN
(the held-out 20%, the honest estimate).

Outputs:
  metrics.tsv, model.pkl, km.png, auc_roc.png
"""
import os, pickle, warnings
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score, roc_curve, balanced_accuracy_score, confusion_matrix
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")

DIR = os.path.dirname(os.path.abspath(__file__))
N_EST, LR, SEED = 300, 0.1, 42

# ---- inputs ----
clin = pd.read_csv(f"{DIR}/blca_clinical.tsv", sep="\t", index_col=0)
split = pd.read_csv(f"{DIR}/split_ids.tsv", sep="\t")
train_ids = split.loc[split.split == "train", "case_submitter_id"].tolist()
unseen_ids = split.loc[split.split == "unseen", "case_submitter_id"].tolist()
panel = pd.read_csv(f"{DIR}/final_panel.tsv", sep="\t")["gene"].tolist()
lab_map = pd.read_csv(f"{DIR}/gene_label_map.tsv", sep="\t")
label_to_gid = dict(zip(lab_map.label, lab_map.gene_id))
print(f"panel ({len(panel)}): {panel}")

ex = pd.read_csv(f"{DIR}/blca_log2tpm.tsv", sep="\t")          # gene_id, gene_name, gene_type, + cases (log2 TPM)
ex_by_gid = ex.set_index("gene_id")

def rank_vec(v):
    v = np.asarray(v, float); out = np.full(len(v), 0.5); keep = ~np.isnan(v)
    if keep.sum() < 3: return out
    r = pd.Series(v[keep]).rank(method="average").values
    out[keep] = (r - 1.0) / (len(r) - 1.0) if len(r) > 1 else 0.5
    return out
def build_feats(samples):
    """within-cohort rank features for `samples` (ranking done within this set)."""
    feats = {}
    for g in panel:
        gid = label_to_gid.get(g, None)
        if gid is None or gid not in ex_by_gid.index:
            feats[g] = pd.Series(np.full(len(samples), 0.5), index=samples); continue
        vals = pd.to_numeric(ex_by_gid.loc[gid, samples], errors="coerce").astype(float).values  # already log2
        feats[g] = pd.Series(rank_vec(vals), index=samples)
    return pd.DataFrame(feats)

def landmark_y(t, e, T):
    y = np.full(len(t), np.nan); y = np.where((e == 1) & (t <= T), 1, y); y = np.where(t > T, 0, y); return y
def auc_at(t, e, s, T):
    y = landmark_y(t, e, T); k = ~np.isnan(y); yy = y[k].astype(int)
    return roc_auc_score(yy, s[k]) if len(set(yy)) >= 2 else np.nan
def km_p(t, e, hi):
    hi = np.asarray(hi).astype(bool); lo = ~hi
    if hi.sum() == 0 or lo.sum() == 0: return np.nan
    return logrank_test(t[hi], t[lo], e[hi], e[lo]).p_value
def full_stats(s, t, e, cut):
    hi = (s >= cut).astype(int)
    if hi.sum() and (1 - hi).sum():
        d = pd.DataFrame({"hi": hi, "time": t, "event": e})
        r = CoxPHFitter().fit(d, duration_col="time", event_col="event").summary.loc["hi"]
        HRb, lo, hh, hp = float(r["exp(coef)"]), float(r["exp(coef) lower 95%"]), float(r["exp(coef) upper 95%"]), float(r["p"])
    else:
        HRb = lo = hh = hp = np.nan
    sz = (s - s.mean()) / (s.std() if s.std() > 0 else 1.0)
    dc = pd.DataFrame({"s": sz, "time": t, "event": e})
    rc = CoxPHFitter().fit(dc, duration_col="time", event_col="event").summary.loc["s"]
    HRc, clo, chh, HRcp = float(rc["exp(coef)"]), float(rc["exp(coef) lower 95%"]), float(rc["exp(coef) upper 95%"]), float(rc["p"])
    kp = km_p(t, e, hi)
    y = landmark_y(t, e, 12.0); k = ~np.isnan(y); y = y[k].astype(int); h = hi[k]
    if len(set(y)) >= 2 and len(set(h)) >= 2:
        bac = balanced_accuracy_score(y, h); tn, fp, fn, tp = confusion_matrix(y, h, labels=[0, 1]).ravel()
        a, b, c, dd = tp, fp, fn, tn
        if min(a, b, c, dd) == 0: a, b, c, dd = a + 0.5, b + 0.5, c + 0.5, dd + 0.5
        RR = (a / (a + b)) / (c / (c + dd)); OR = (a * dd) / (b * c)
    else:
        bac = RR = OR = np.nan
    return dict(HRb=HRb, HRb_lo=lo, HRb_hi=hh, HRb_p=hp, HRc=HRc, HRc_lo=clo, HRc_hi=chh, HRc_p=HRcp,
                KM_p=kp, BAC=bac, RR=RR, OR=OR, n_hi=int(hi.sum()), n_lo=int((1 - hi).sum()))

# ---- train ----
train_ids = [s for s in train_ids if s in clin.index]
unseen_ids = [s for s in unseen_ids if s in clin.index]
Ftr = build_feats(train_ids)
Xtr = Ftr.loc[train_ids, panel].values
ttr = clin.loc[train_ids, "time"].values.astype(float)
etr = clin.loc[train_ids, "event"].astype(int).values
mdl = CGB(n_estimators=N_EST, learning_rate=LR, random_state=SEED).fit(Xtr, Surv.from_arrays(etr.astype(bool), ttr))
risk_tr = mdl.predict(Xtr)
CUT = float(np.median(risk_tr))      # frozen cutoff = median train risk
print(f"trained CGB on n={len(train_ids)} train; frozen median-train cutoff={CUT:.4f}")

# ---- evaluate train (resub) + unseen ----
SCORES = {}
def evaluate(name, ids):
    F = build_feats(ids)
    s = mdl.predict(F.loc[ids, panel].values)
    tt = clin.loc[ids, "time"].values.astype(float); ee = clin.loc[ids, "event"].astype(int).values
    SCORES[name] = (s, tt, ee)
    C = concordance_index(tt, -s, ee); st = full_stats(s, tt, ee, CUT)
    return dict(cohort=name, n=len(ids), events=int(ee.sum()), C=round(C, 3),
                AUC12=round(auc_at(tt, ee, s, 12), 3), AUC24=round(auc_at(tt, ee, s, 24), 3),
                BAC=round(st["BAC"], 3), RR=round(st["RR"], 2), OR=round(st["OR"], 2),
                HRb=round(st["HRb"], 2), HRb_lo=round(st["HRb_lo"], 2), HRb_hi=round(st["HRb_hi"], 2), HRb_p=st["HRb_p"],
                HR_perSD=round(st["HRc"], 2), HR_perSD_lo=round(st["HRc_lo"], 2), HR_perSD_hi=round(st["HRc_hi"], 2),
                HR_perSD_p=st["HRc_p"], KM_p=st["KM_p"], n_hi=st["n_hi"], n_lo=st["n_lo"])

ROWS = [evaluate("TRAIN (resub)", train_ids), evaluate("UNSEEN (20%)", unseen_ids)]
out = pd.DataFrame(ROWS); out.to_csv(f"{DIR}/metrics.tsv", sep="\t", index=False)

with open(f"{DIR}/model.pkl", "wb") as fh:
    pickle.dump(dict(model=mdl, panel=panel, label_to_gid=label_to_gid,
                     encoding="within-cohort rank [0,1] of log2(tpm+1)",
                     n_estimators=N_EST, learning_rate=LR, random_state=SEED,
                     cutoff="median train risk (frozen)", cut_value=CUT,
                     train_ids=train_ids, unseen_ids=unseen_ids,
                     signature_label="MESOMICS epistatic-discovery CGB"), fh)

# ---- figures ----
COH = ["TRAIN (resub)", "UNSEEN (20%)"]
fig, axes = plt.subplots(1, 2, figsize=(12, 5.4))
for i, coh in enumerate(COH):
    ax = axes[i]; s, tt, ee = SCORES[coh]; C = concordance_index(tt, -s, ee)
    hi = (s >= CUT); lo = ~hi; r = out[out.cohort == coh].iloc[0]
    KaplanMeierFitter().fit(tt[hi], ee[hi], label=f"high (n={int(hi.sum())})").plot_survival_function(ax=ax, color="#cc2222", ci_show=True)
    KaplanMeierFitter().fit(tt[lo], ee[lo], label=f"low (n={int(lo.sum())})").plot_survival_function(ax=ax, color="#4a6a99", ci_show=True)
    ax.set_title(f"{coh}  n={len(tt)} ev={int(ee.sum())}\nC={C:.3f}  HRb={r['HRb']:.2f}  perSD p={r['HR_perSD_p']:.2g}  logrank P={r['KM_p']:.2g}", fontsize=10)
    ax.set_xlabel("Time (months)"); ax.set_ylabel("Survival" if i == 0 else ""); ax.grid(alpha=0.3); ax.set_ylim(-0.02, 1.05)
plt.suptitle("MESOMICS epistatic-discovery CGB (12-gene)  --  KM high vs low (frozen train-median split)", fontsize=13, weight="bold", y=1.03)
plt.tight_layout(); plt.savefig(f"{DIR}/km.png", dpi=140, bbox_inches="tight", facecolor="white"); plt.close()

fig, axes = plt.subplots(1, 2, figsize=(12, 5.2))
for i, coh in enumerate(COH):
    ax = axes[i]; s, tt, ee = SCORES[coh]; C = concordance_index(tt, -s, ee)
    for T, col in [(12, "#cc2222"), (24, "#2a7ab0")]:
        y = landmark_y(tt, ee, T); k = ~np.isnan(y); yy = y[k].astype(int)
        if len(set(yy)) < 2: continue
        fpr, tpr, _ = roc_curve(yy, s[k]); ac = roc_auc_score(yy, s[k])
        ax.plot(fpr, tpr, color=col, lw=2.2, label=f"{T} mo AUC={ac:.3f}")
    ax.plot([0, 1], [0, 1], "--", color="grey", lw=1)
    ax.set_title(f"{coh}\nn={len(tt)} ev={int(ee.sum())}  C={C:.3f}", fontsize=11, weight="bold")
    ax.set_xlabel("1 - Specificity"); ax.set_ylabel("Sensitivity" if i == 0 else ""); ax.grid(alpha=0.3)
    ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02); ax.legend(loc="lower right", fontsize=9)
plt.suptitle("MESOMICS epistatic-discovery CGB (12-gene)  --  time-dependent ROC (12 & 24 mo)", fontsize=13, weight="bold", y=1.03)
plt.tight_layout(); plt.savefig(f"{DIR}/auc_roc.png", dpi=140, bbox_inches="tight", facecolor="white"); plt.close()

pd.set_option("display.width", 240, "display.max_columns", 30)
print("\n" + "=" * 120)
print("VALIDATION  (CGB frozen after training on 80%; UNSEEN = held-out 20%)")
print("=" * 120)
show = ["cohort", "n", "events", "C", "AUC12", "AUC24", "BAC", "RR", "OR", "HRb", "HRb_p", "HR_perSD", "HR_perSD_p", "KM_p"]
print(out[show].to_string(index=False))
u = out[out.cohort == "UNSEEN (20%)"].iloc[0]
print(f"\nUNSEEN 20%:  C={u.C}  HR/SD={u.HR_perSD} [{u.HR_perSD_lo},{u.HR_perSD_hi}] p={u.HR_perSD_p:.3g}  KM_p={u.KM_p:.3g}")
print("saved -> metrics.tsv, model.pkl, km.png, auc_roc.png")
