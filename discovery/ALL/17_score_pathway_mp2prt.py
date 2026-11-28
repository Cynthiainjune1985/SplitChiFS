"""Score ALL's pathway-4split panel on MP2PRT using the FULL expression matrix.

Why this exists: ALL/external/mp2prt/expr_bench_log2.tsv is a GENE SUBSET (1,035 genes) assembled
to benchmark the panels that existed at the time. The pathway-4split panel was derived later and
only 1 of its 16 genes is in that subset, so scoring against it silently substituted a constant
0.5 for 15 features and produced a degenerate C of exactly 0.500 -- an artefact, not a null.

The FULL MP2PRT matrix does exist:  ../TARGET_ALL_P2/external/mp2prt/expr_tpm_log2.tsv
(19,938 genes x 1,479 samples, gene_name + gene_id columns, sample columns are file UUIDs).
All 16 pathway genes are present in it. This script scores against that instead.

Train: ALL/tall_log2tpm.tsv + tall_clinical.tsv + split_ids.tsv (seed-42 80/20 fold)
Model: CGB-on-rank (n=300, lr=0.1, seed 42) -- identical to every other arm. AUC at 60 months
(paediatric B-ALL survival is long; ALL's own benchmark reports AUC60).

Output: all_scored_panels.tsv, picked up by ../_crossarm_table.py
Env: python
"""
import os, json, glob, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB

D = os.path.dirname(os.path.abspath(__file__)); SEED = 42; LMK = 60.0
FULL = f"{D}/../TARGET_ALL_P2/external/mp2prt/expr_tpm_log2.tsv"
MP = f"{D}/external/mp2prt"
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

clin = pd.read_csv(f"{D}/tall_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{D}/split_ids.tsv", sep="\t")
idc = "case_submitter_id" if "case_submitter_id" in sp.columns else sp.columns[0]
TR = [s for s in sp[sp.split == "train"][idc] if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"][idc] if s in clin.index]
tx = pd.read_csv(f"{D}/tall_log2tpm.tsv", sep="\t")
tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx = tx[[c for c in tx.columns if c in clin.index]]
ytr = Surv.from_arrays(clin.loc[TR, "event"].astype(bool).values,
                       np.clip(clin.loc[TR, "time"].values.astype(float), 1e-3, None))
print(f"train n={len(TR)}  held-out n={len(UN)}")

PAN = {}
for f in sorted(glob.glob(f"{D}/*pathway4split*panel*.tsv")):
    g = pd.read_csv(f).iloc[:, 0].dropna().astype(str).tolist()
    tag = "".join(c for c in os.path.basename(f).split("panel")[-1] if c.isdigit()) or "20"
    if g: PAN[f"pathway-4split-{tag}"] = list(dict.fromkeys(g))
need = sorted(set(g for v in PAN.values() for g in v))

# --- MP2PRT, full matrix: read only the rows we need, then map UUID columns -> case ids ---
hdr = pd.read_csv(FULL, sep="\t", nrows=0).columns.tolist()
it = pd.read_csv(FULL, sep="\t", usecols=["gene_name"] + hdr[2:], chunksize=4000)
parts = [c[c.gene_name.isin(need)] for c in it]
E = pd.concat(parts).drop_duplicates("gene_name").set_index("gene_name")
f2c = json.load(open(f"{MP}/file2case.json"))
E.columns = [f2c.get(c, c) for c in E.columns]
E = E.loc[:, ~pd.Index(E.columns).duplicated(keep="first")]
cl = pd.read_csv(f"{MP}/clinical.tsv", sep="\t")
cl = cl.assign(time=pd.to_numeric(cl["os_days"], errors="coerce") / 30.4375,
               event=pd.to_numeric(cl["event"], errors="coerce")).dropna(subset=["time", "event"])
cl = cl[cl.time > 0].drop_duplicates("case").set_index("case")
ss = [x for x in cl.index if x in E.columns]
print(f"MP2PRT: {E.shape[0]}/{len(need)} panel genes found, {len(ss)} samples, {int(cl.loc[ss,'event'].sum())} events")

COH = [("held-out", tx, UN, clin.loc[UN, "time"].values, clin.loc[UN, "event"].astype(int).values),
       ("MP2PRT", E, ss, cl.loc[ss, "time"].values.astype(float), cl.loc[ss, "event"].astype(int).values)]

rows = []
for name, panel in PAN.items():
    use = [g for g in panel if g in tx.index and tx.loc[g, TR].nunique() > 1]
    if not use: continue
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, use), ytr)
    for cn, ex, s_, t, e in COH:
        miss = len([g for g in use if g not in set(ex.index)])
        C, A, HR, p = metrics(mdl.predict(feats(ex, s_, use)), t, e)
        rows.append(dict(panel=name, cohort=cn, n=len(s_), events=int(np.sum(e)),
                         n_genes=len(use), missing=miss, C=C, AUC36=A, HR_perSD=HR, p=p))
L = pd.DataFrame(rows)
L.to_csv(f"{D}/all_scored_panels.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(L.to_string(index=False))
print("\nsaved -> all_scored_panels.tsv")
