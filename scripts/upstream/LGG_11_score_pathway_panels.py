"""Score LGG's pathway-4split panels through the SAME pipeline as 10_lgg_featsel_benchmark.py.

The pathway-4split panels (lgg_pathway4split_panel10/20.tsv) were produced by
lgg_pathway4split_pipeline.py but never benchmarked prognostically -- lgg_pathway4split_function.py
only emitted DepMap/KEGG tables, so the panels had no C / AUC36 / HR / p and were missing from the
cross-arm tables entirely.

This scores them identically to every other LGG panel (CGB-on-rank, n=300, lr=0.1, seed 42, trained
on the TCGA-LGG 80% fold; 36-mo landmark) across TCGA-unseen + CGGA_693 + CGGA_325 + Gravendeel +
Rembrandt, and APPENDS the rows to lgg_featsel_benchmark.tsv / lgg_featsel_summary.tsv so the
existing tables pick them up without re-running the whole benchmark.

Env: python
"""
import os, json, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB

SRC = os.path.dirname(os.path.abspath(__file__)); LMK = 36.0; SEED = 42
np.random.seed(SEED)

def rank_vec(v):
    v = np.asarray(v, float); o = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1); return o
def feats(E, s, g):
    av = set(E.index)
    return np.column_stack([rank_vec(pd.to_numeric(E.loc[x, s], errors="coerce").astype(float).values)
                            if x in av else np.full(len(s), 0.5) for x in g])
def metrics(s, t, e):
    t = np.asarray(t, float); e = np.asarray(e, int)
    C = concordance_index(t, -s, e)
    y = np.where((e == 1) & (t <= LMK), 1, np.where(t > LMK, 0, np.nan)); k = ~np.isnan(y)
    A = roc_auc_score(y[k].astype(int), s[k]) if len(set(y[k])) >= 2 else np.nan
    sz = (s - s.mean()) / (s.std() or 1)
    try:
        r = CoxPHFitter().fit(pd.DataFrame({"s": sz, "time": t, "event": e}), "time", "event").summary.loc["s"]
        HR, p = float(r["exp(coef)"]), float(r["p"])
    except Exception:
        HR, p = np.nan, np.nan
    return round(C, 3), round(A, 3), round(HR, 2), p

clin = pd.read_csv(f"{SRC}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{SRC}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"].case_submitter_id if s in clin.index]
tx = pd.read_csv(f"{SRC}/blca_log2tpm.tsv", sep="\t")
tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx = tx[[c for c in tx.columns if c in clin.index]]
ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))

COH = [("TCGA-unseen", tx, UN, clin.loc[UN, "time"].values, clin.loc[UN, "event"].astype(int).values)]
for coh in ["CGGA_693", "CGGA_325", "Gravendeel", "Rembrandt"]:
    ge = pd.read_csv(f"{SRC}/external_data/{coh}/expr_symbol.tsv", sep="\t", index_col=0)
    ge = ge[~ge.index.duplicated(keep="first")]
    cl = pd.read_csv(f"{SRC}/external_data/{coh}/clinical_os.tsv", sep="\t", index_col=0)
    ss = [x for x in cl.index if x in ge.columns]
    COH.append((coh, ge, ss, cl.loc[ss, "time"].values, cl.loc[ss, "event"].astype(int).values))

PAN = {}
for tag in ("10", "20"):
    f = f"{SRC}/lgg_pathway4split_panel{tag}.tsv"
    if os.path.exists(f):
        g = pd.read_csv(f).gene.tolist()
        if g: PAN[f"pathway-4split-{tag}"] = g
if not PAN: raise SystemExit("no lgg_pathway4split_panel*.tsv found")

rows = []
for name, panel in PAN.items():
    use = [g for g in panel if g in tx.index and tx.loc[g, TR].nunique() > 1]
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, use), ytr)
    for cn, expr, ss, t, e in COH:
        C, A, HR, p = metrics(mdl.predict(feats(expr, ss, use)), t, e)
        rows.append(dict(panel=name, kind="pathway-4split", cohort=cn, n=len(ss),
                         events=int(np.sum(e)), n_genes=len(use), C=C, AUC36=A, HR_perSD=HR, p=p))
    print(f"  {name}: {len(use)}/{len(panel)} genes used")

NEW = pd.DataFrame(rows)
BF = f"{SRC}/lgg_featsel_benchmark.tsv"
L = pd.read_csv(BF, sep="\t")
L = L[~L.panel.isin(NEW.panel.unique())]              # idempotent: replace on re-run
L = pd.concat([L, NEW], ignore_index=True)
L.to_csv(BF, sep="\t", index=False)

ext = L[L.cohort != "TCGA-unseen"]
summ = (ext.groupby("panel").agg(kind=("kind", "first"), n_genes=("n_genes", "first"),
        meanC=("C", "mean"), meanAUC=("AUC36", "mean"), meanHR=("HR_perSD", "mean"),
        nsig=("p", lambda s: int((s < 0.05).sum()))).reset_index().sort_values("meanC", ascending=False))
for c in ["meanC", "meanAUC", "meanHR"]: summ[c] = summ[c].round(3)
summ.to_csv(f"{SRC}/lgg_featsel_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print("\n=== LGG, mean over the 4 external cohorts ===")
print(summ.to_string(index=False))
print("\nappended -> lgg_featsel_benchmark.tsv, lgg_featsel_summary.tsv")
