"""STEP 11 -- Head-to-head: pathway4split panels vs the 6 feature-selection methods
vs published pediatric B-ALL signatures, all through the IDENTICAL model
(CGB-on-within-cohort-rank, n=300, lr=0.1, seed 42, trained on the same 141 TRAIN cases),
validated on the locked UNSEEN 20% and MP2PRT-ALL.

The FS-method and published panels are REUSED from Rep/ALL/benchmark_panels.json rather
than re-selected, so they are literally the same gene sets as Rep/ALL step 10 -- the
expensive selection (RF permutation importance over 400 genes) is not repeated and the
two tables are directly comparable.

COVERAGE IS CHECKED, NOT IMPUTED.  Rep/ALL's feats() silently substitutes rank 0.5 for a
gene missing from a cohort matrix; that produced a spurious C=0.549 for the pathway panel
when only 4/20 of its genes were present in the shipped subset.  Here every panel's
coverage is verified up front and any panel with missing genes is reported explicitly
(and excluded from the ranking) instead of being scored on constant features.

Output: pathway_vs_methods_benchmark.tsv
"""
import json
import os
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
from lifelines import CoxPHFitter  # noqa: E402
from lifelines.utils import concordance_index  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB  # noqa: E402
from sksurv.util import Surv  # noqa: E402

D = os.path.dirname(os.path.abspath(__file__))
ALLDIR = os.path.join(os.path.dirname(D), "ALL")
MP = f"{D}/external/mp2prt"
SEED, N_EST, LR = 42, 300, 0.1

# ---------------- training data ----------------
clin = pd.read_csv(f"{D}/tall_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{D}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"].case if s in clin.index]
tx = pd.read_csv(f"{D}/tall_log2tpm.tsv", sep="\t")
tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx = tx[[c for c in tx.columns if c in clin.index]]
ttr = clin.loc[TR, "time"].values.astype(float)
etr = clin.loc[TR, "event"].astype(int).values
ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))

# ---------------- external cohort ----------------
_full = f"{MP}/expr_tpm_log2.tsv"
if os.path.exists(_full):
    ext = pd.read_csv(_full, sep="\t", index_col=0)
    ext.index = ext.pop("gene_name").values
    print("external: FULL MP2PRT matrix")
else:
    ext = pd.read_csv(f"{MP}/expr_bench_log2.tsv", sep="\t", index_col=0)
    print("external: shipped gene-subset MP2PRT matrix")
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
print(f"train={len(TR)} unseen={len(UN)} external={len(ES)} (ev={int(eclin.loc[ES,'event'].sum())})")

# ---------------- panels ----------------
PANELS = json.load(open(f"{ALLDIR}/benchmark_panels.json"))
for n in (20, 10):
    PANELS[f"pathway4split-{n}"] = pd.read_csv(f"{D}/tall_pathway4split_panel{n}.tsv")["gene"].tolist()

ALIAS = {"IGJ": "JCHAIN", "CTGF": "CCN2", "CDC2": "CDK1", "H2AFZ": "H2AZ1",
         "BRRN1": "NCAPH", "P2RY5": "LPAR6", "GPR110": "ADGRF1", "LRRC62": "ELFN2"}


def resolve(genes, av):
    out = []
    for g in genes:
        for c in (g, ALIAS.get(g, g)):
            if c in av and c not in out:
                out.append(c)
                break
    return out


def rank_vec(v):
    v = np.asarray(v, float)
    out = np.full(len(v), 0.5)
    k = ~np.isnan(v)
    if k.sum() < 3:
        return out
    out[k] = (pd.Series(v[k]).rank(method="average").values - 1.0) / (k.sum() - 1.0)
    return out


def feats(E, samples, panel):
    return np.column_stack([rank_vec(pd.to_numeric(E.loc[g, samples], errors="coerce")
                                     .astype(float).values) for g in panel])


def auc_at(t, e, s, T):
    y = np.full(len(t), np.nan)
    y = np.where((e == 1) & (t <= T), 1, y)
    y = np.where(t > T, 0, y)
    k = ~np.isnan(y)
    yy = y[k].astype(int)
    return roc_auc_score(yy, s[k]) if len(set(yy)) >= 2 else np.nan


rows, skipped = [], []
for name, raw in PANELS.items():
    tr_genes = resolve(raw, set(tx.index))
    ex_genes = resolve(raw, set(ext.index))
    # a gene must be present in BOTH matrices to be scored honestly
    panel = [g for g in tr_genes if g in set(ex_genes)]
    n_unmapped = len(set(tr_genes)) - len(panel)
    if not panel:
        skipped.append((name, "no usable genes"))
        continue
    if n_unmapped:
        skipped.append((name, f"{n_unmapped}/{len(tr_genes)} genes absent from the external matrix"))
        continue
    mdl = CGB(n_estimators=N_EST, learning_rate=LR, random_state=SEED).fit(feats(tx, TR, panel), ytr)

    def ev(E, samples, cl, horizons):
        s = mdl.predict(feats(E, samples, panel))
        t = cl.loc[samples, "time"].values.astype(float)
        e = cl.loc[samples, "event"].astype(int).values
        C = concordance_index(t, -s, e)
        sz = (s - s.mean()) / (s.std() if s.std() > 0 else 1.0)
        r = CoxPHFitter().fit(pd.DataFrame({"s": sz, "time": t, "event": e}),
                              "time", "event").summary.loc["s"]
        return C, float(r["exp(coef)"]), float(r["p"]), [auc_at(t, e, s, T) for T in horizons]

    cu, hu, pu, au = ev(tx, UN, clin, [24, 60])
    ce, he, pe, ae = ev(ext, ES, eclin, [24, 60, 120])
    rnd = lambda x: round(x, 3) if x == x else np.nan  # noqa: E731
    rows.append(dict(panel=name, n_genes=len(panel),
                     C_unseen=round(cu, 3), AUC24_unseen=rnd(au[0]), AUC60_unseen=rnd(au[1]),
                     HR_unseen=round(hu, 2), p_unseen=pu,
                     C_external=round(ce, 3), AUC24_ext=rnd(ae[0]), AUC60_ext=rnd(ae[1]),
                     AUC120_ext=rnd(ae[2]), HR_external=round(he, 2), p_external=pe))

# random-20 null from the same top-1000-variance pool the selectors drew from
var = tx[TR].var(axis=1).sort_values(ascending=False)
pool0 = [g for g in var.head(1000).index if g in ext.index]
rng = np.random.default_rng(SEED)
nulls = []
for i in range(30):
    panel = list(rng.choice(pool0, 20, replace=False))
    mdl = CGB(n_estimators=N_EST, learning_rate=LR, random_state=SEED).fit(feats(tx, TR, panel), ytr)
    s = mdl.predict(feats(ext, ES, panel))
    t = eclin.loc[ES, "time"].values.astype(float)
    e = eclin.loc[ES, "event"].astype(int).values
    su = mdl.predict(feats(tx, UN, panel))
    nulls.append((concordance_index(t, -s, e), auc_at(t, e, s, 24), auc_at(t, e, s, 60),
                  auc_at(t, e, s, 120),
                  concordance_index(clin.loc[UN, "time"].values.astype(float), -su,
                                    clin.loc[UN, "event"].astype(int).values)))
nl = np.array(nulls)
rows.append(dict(panel="random-20 (null, mean of 30)", n_genes=20,
                 C_unseen=round(nl[:, 4].mean(), 3), AUC24_unseen=np.nan, AUC60_unseen=np.nan,
                 HR_unseen=np.nan, p_unseen=np.nan,
                 C_external=round(nl[:, 0].mean(), 3), AUC24_ext=round(nl[:, 1].mean(), 3),
                 AUC60_ext=round(nl[:, 2].mean(), 3), AUC120_ext=round(nl[:, 3].mean(), 3),
                 HR_external=np.nan, p_external=np.nan))

out = pd.DataFrame(rows).sort_values("C_external", ascending=False)
out.to_csv(f"{D}/pathway_vs_methods_benchmark.tsv", sep="\t", index=False)
print()
print(out.to_string(index=False))
if skipped:
    print("\nEXCLUDED (would have been scored on imputed constant features):")
    for n, why in skipped:
        print(f"  {n}: {why}")
print("\nsaved -> pathway_vs_methods_benchmark.tsv")
