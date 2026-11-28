"""Score MESO's pathway-4split panels on the PUBLICATION-SAFE external cohorts.

Rep/MESO carries a pathway-4split panel (meso_pathway4split_panel10/20.tsv) but its only
prognostic numbers live in pathway_full_summary.tsv, which reports C alone -- no AUC, HR or p --
and whose mean_external_C INCLUDES the access-restricted NCARD cohort.

⚠ NCARD (n=56) is authorised for INTERNAL reporting only and must NOT appear in any publication,
preprint, public repository or external presentation -- see INTERNAL_NCARD_NOTICE.txt. This script
scores ONLY the publication-safe externals:
      Blum     (biomarkerRep/MESO/_data/expression_blum_external.tsv.gz + survival_blum_external.tsv)
      NCI2023  (biomarkerRep/MESO/_data/NCI2023_expr.xlsx + NCI2023_clinical.csv)
Training fold: Cancer/MESO (blca_log2tpm.tsv + blca_clinical.tsv + split_ids.tsv) -- Rep/MESO has
no expression matrix of its own.

Model: CGB-on-rank (n=300, lr=0.1, seed 42), identical to every other arm. AUC at an 18-month
landmark, matching MESO's own external_validation_all.tsv (AUC18) -- mesothelioma survival is short.

Output: meso_scored_panels.tsv (long: panel x cohort), picked up by ../_crossarm_table.py
Env: python
"""
import os, glob, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB

D = os.path.dirname(os.path.abspath(__file__))
TRAIN = f"{D}/../../Cancer/MESO"
EXT = f"{D}/../../biomarkerRep/MESO/_data"
SEED = 42; LMK = 18.0
np.random.seed(SEED)

def rank_vec(v):
    v = np.asarray(v, float); o = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1); return o
def feats(E, s, g):
    av = set(E.index)
    return np.column_stack([rank_vec(pd.to_numeric(E.loc[x, s], errors="coerce").astype(float).values)
                            if x in av else np.full(len(s), 0.5) for x in g])
def metrics(sc, t, e):
    t = np.asarray(t, float); e = np.asarray(e, int)
    C = concordance_index(t, -sc, e)
    y = np.where((e == 1) & (t <= LMK), 1, np.where(t > LMK, 0, np.nan)); k = ~np.isnan(y)
    A = roc_auc_score(y[k].astype(int), sc[k]) if k.sum() and len(set(y[k])) >= 2 else np.nan
    if np.std(sc) == 0: return round(C, 3), np.nan, np.nan, np.nan
    z = (sc - sc.mean()) / (sc.std() or 1)
    try:
        r = CoxPHFitter().fit(pd.DataFrame({"s": z, "time": t, "event": e}), "time", "event").summary.loc["s"]
        HR, p = float(r["exp(coef)"]), float(r["p"])
    except Exception: HR, p = np.nan, np.nan
    return round(C, 3), (round(A, 3) if A == A else np.nan), (round(HR, 2) if HR == HR else np.nan), p

clin = pd.read_csv(f"{TRAIN}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{TRAIN}/split_ids.tsv", sep="\t")
idc = "case_submitter_id" if "case_submitter_id" in sp.columns else sp.columns[0]
TR = [s for s in sp[sp.split == "train"][idc] if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"][idc] if s in clin.index]
tx = pd.read_csv(f"{TRAIN}/blca_log2tpm.tsv", sep="\t")
gc = "gene_name" if "gene_name" in tx.columns else tx.columns[0]
tx = tx[~tx[gc].duplicated(keep="first")].set_index(gc)
tx = tx[[c for c in tx.columns if c in clin.index]]
ytr = Surv.from_arrays(clin.loc[TR, "event"].astype(bool).values, np.clip(clin.loc[TR, "time"].values.astype(float), 1e-3, None))
print(f"train n={len(TR)}  held-out n={len(UN)}  genes={tx.shape[0]}")

COH = [("held-out", tx, UN, clin.loc[UN, "time"].values, clin.loc[UN, "event"].astype(int).values)]

# --- Blum ---
b = pd.read_csv(f"{EXT}/expression_blum_external.tsv.gz", sep="\t", index_col=0)
b = b[~b.index.duplicated(keep="first")]
bs = pd.read_csv(f"{EXT}/survival_blum_external.tsv", sep="\t").dropna(subset=["months", "event"])
bs = bs[bs.months > 0].drop_duplicates("sample").set_index("sample")
ss = [x for x in bs.index if x in b.columns]
COH.append(("Blum", b, ss, bs.loc[ss, "months"].values.astype(float), bs.loc[ss, "event"].astype(int).values))

# --- NCI2023 ---
try:
    ne = pd.read_excel(f"{EXT}/NCI2023_expr.xlsx", index_col=0)
    ne = ne[~ne.index.duplicated(keep="first")]; ne.columns = ne.columns.astype(str)
    nc = pd.read_csv(f"{EXT}/NCI2023_clinical.csv")
    nc.columns = [c.strip().lstrip("﻿") for c in nc.columns]
    pid = next(c for c in nc.columns if "Patient" in c)
    ev = next(c for c in nc.columns if "live/dead" in c.lower())
    osc = next(c for c in nc.columns if c.strip().lower() == "overall survival")
    nc = nc.assign(time=pd.to_numeric(nc[osc], errors="coerce") / 30.4375,
                   event=pd.to_numeric(nc[ev], errors="coerce")).dropna(subset=["time", "event"])
    nc = nc[nc.time > 0].drop_duplicates(pid).set_index(pid)
    nc.index = nc.index.astype(str)
    ns = [x for x in nc.index if x in ne.columns]
    if len(ns) >= 10:
        COH.append(("NCI2023", ne, ns, nc.loc[ns, "time"].values.astype(float), nc.loc[ns, "event"].astype(int).values))
    else:
        print(f"  [warn] NCI2023: only {len(ns)} matched samples -- skipped")
except Exception as ex:
    print(f"  [warn] NCI2023 unavailable: {type(ex).__name__}: {ex}")

PAN = {}
# the deployed panel (Cancer/MESO/final_panel.tsv) and every benchmarked MESO panel, so the whole
# arm is scored on the SAME publication-safe cohorts -- including the BIRC5+CEP55 focus panel.
import json as _js
fp = f"{TRAIN}/final_panel.tsv"
if os.path.exists(fp):
    g = pd.read_csv(fp, sep="\t").iloc[:, 0].dropna().astype(str).tolist()
    if g: PAN[f"ours-{len(g)}"] = list(dict.fromkeys(g))
for jf in sorted(glob.glob(f"{D}/*panels.json")):
    try: j = _js.load(open(jf))
    except Exception: continue
    if isinstance(j, dict):
        for k, v in j.items():
            if v: PAN.setdefault(k, list(dict.fromkeys(v)))
for f in sorted(glob.glob(f"{D}/meso_pathway4split_panel*.tsv")):
    g = pd.read_csv(f).iloc[:, 0].dropna().astype(str).tolist()
    tag = "".join(c for c in os.path.basename(f).split("panel")[-1] if c.isdigit()) or "20"
    if g: PAN[f"pathway-4split-{tag}"] = list(dict.fromkeys(g))

rows = []
for name, panel in PAN.items():
    use = [g for g in panel if g in tx.index and tx.loc[g, TR].nunique() > 1]
    if not use: continue
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, use), ytr)
    for cn, ex, s_, t, e in COH:
        C, A, HR, p = metrics(mdl.predict(feats(ex, s_, use)), t, e)
        rows.append(dict(panel=name, cohort=cn, n=len(s_), events=int(np.sum(e)),
                         n_genes=len(use), C=C, AUC36=A, HR_perSD=HR, p=p))
L = pd.DataFrame(rows)
L.to_csv(f"{D}/meso_scored_panels.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(f"\ncohorts: {[c[0] for c in COH]}  (NCARD deliberately excluded -- restricted)")
print(L.to_string(index=False))
print("\nsaved -> meso_scored_panels.tsv")
