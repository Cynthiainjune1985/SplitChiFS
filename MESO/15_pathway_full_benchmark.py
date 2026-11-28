"""STEP 15 -- Full benchmark of the pathway4split panels against the 6 feature-selection
methods and the published mesothelioma signatures: every panel trained on the SAME merged
pan-MPM 148-sample train and validated on the merged held-out plus every truly-external
cohort, with survival metrics AND biological/functional support reported side by side.

Cohorts: merged-heldout (internal reference, 172) + NCI2023 + Blum.
  The access-restricted NCARD cohort is NOT included: it is authorised for internal
  reporting only. Its optional loader was removed entirely for public release.

Panels: reused verbatim from merged_birc5_panels.json (step 12) so the FS-method and
published panels are the identical gene sets already benchmarked, plus the two
pathway4split panels from meso_pathway4split_pipeline.py.

Metrics per panel x cohort: C-index, AUC@18mo, HR per SD, p, and the number of panel genes
MISSING from that cohort's matrix (missing genes are imputed to rank 0.5 by feats(), so a
non-zero `miss` means the score is partly built on constant features -- read those rows with
caution rather than at face value).
Biological support per panel: DepMap mean gene effect + frac_dep, KEGG(MPM-relevant) / driver
overlap, and the fraction of genes that are known MPM drivers.

Endpoint OS, 18-mo landmark, CGB(n=300, lr=0.1, seed 42) on within-cohort ranks.
Output: pathway_full_benchmark.tsv, pathway_full_summary.tsv
"""
import json
import os
import warnings

import numpy as np
import openpyxl
import pandas as pd

warnings.filterwarnings("ignore")
from lifelines import CoxPHFitter  # noqa: E402
from scipy.stats import hypergeom  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB  # noqa: E402
from sksurv.metrics import concordance_index_censored  # noqa: E402
from sksurv.util import Surv  # noqa: E402

MP = "/UPSTREAM/ge/merged_panmpm/split"
XIAO = "/UPSTREAM/fs"
PROC = f"{XIAO}/mpm_biomarker_pipeline/data/processed"
FS2 = "/UPSTREAM/fs2/feature_selection"
DIR = os.path.dirname(os.path.abspath(__file__))
LMK, SEED = 18.0, 42
KEGG = "/UPSTREAM/MS/biomarkerRep/DrugAnchored/pathway/kegg_hsa.gmt"
DM = f"{XIAO}/depmap"
CANCER_KEGG = ("hsa05200", "hsa05202", "hsa04010", "hsa04151", "hsa04115", "hsa04110",
               "hsa04310", "hsa04350", "hsa04520", "hsa04068", "hsa04210", "hsa04512", "hsa04390")
DRIVERS = {"BAP1", "NF2", "CDKN2A", "CDKN2B", "MTAP", "TP53", "LATS1", "LATS2", "SETD2", "PBRM1",
           "SETDB1", "DDX3X", "TERT", "RB1", "PIK3CA", "ULK2", "SMARCB1", "TRAF7", "CUL1",
           "YAP1", "WWTR1", "SAV1", "MST1", "STK3", "TEAD1"}


def rank_vec(v):
    v = np.asarray(v, float)
    o = np.full(len(v), 0.5)
    k = ~np.isnan(v)
    if k.sum() < 3:
        return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1)
    return o


def feats(M, cols, genes):
    return np.column_stack([rank_vec(pd.to_numeric(M.loc[g, cols], errors="coerce").astype(float).values)
                            if g in M.index else np.full(len(cols), 0.5) for g in genes])


def metrics(score, t, e):
    t = np.asarray(t, float)
    e = np.asarray(e, int)
    C = concordance_index_censored(e.astype(bool), t, score)[0]
    y = np.where((e == 1) & (t <= LMK), 1, np.where(t > LMK, 0, np.nan))
    k = ~np.isnan(y)
    A = roc_auc_score(y[k].astype(int), score[k]) if len(set(y[k])) >= 2 else np.nan
    sz = (score - score.mean()) / (score.std() or 1)
    try:
        r = CoxPHFitter().fit(pd.DataFrame({"s": sz, "time": t, "event": e}),
                              "time", "event").summary.loc["s"]
        HR, p = float(r["exp(coef)"]), float(r["p"])
    except Exception:
        HR, p = np.nan, np.nan
    return round(C, 3), round(A, 3) if A == A else np.nan, round(HR, 2), p


def build_surv():
    rec = {}
    t = pd.read_csv(f"{XIAO}/meso_tcga/clinical_survival_merged.tsv", sep="\t")
    for _, r in t.iterrows():
        mo = pd.to_numeric(r["OS.time"], errors="coerce")
        if pd.notna(mo):
            rec[f"TCGA_{str(r['sample'])[:15]}"] = (mo / 30.44, int(pd.to_numeric(r["OS"], errors="coerce") == 1))
    wb = openpyxl.load_workbook(f"{XIAO}/meso_mesomics/TableS2-3_SamplesOverview.xlsx", read_only=True)
    rows = list(wb["S2 Sample overview"].iter_rows(values_only=True))
    h = [str(c) for c in rows[2]]
    ci = {c: i for i, c in enumerate(h)}
    for r in rows[3:]:
        sid = r[ci["ID_MESOMICS"]]
        mo = pd.to_numeric(pd.Series([r[ci["Survival.Time"]]]), errors="coerce")[0]
        if sid and pd.notna(mo):
            rec[f"MESOMICS_{sid}"] = (float(mo), int(str(r[ci["Survival.Censor"]]).lower() == "dead"))
    b = pd.read_csv(f"{PROC}/survival_bueno.tsv", sep="\t").dropna(subset=["months", "event"])
    for _, r in b.iterrows():
        rec[str(r["sample"])] = (float(r["months"]), int(r["event"]))
    s = pd.DataFrame(rec, index=["time", "event"]).T
    s["time"] = s["time"].clip(lower=0.03)
    return s


expr_tr = pd.read_csv(f"{MP}/expression_train.tsv", sep="\t", index_col=0)
expr_va = pd.read_csv(f"{MP}/expression_validation.tsv", sep="\t", index_col=0)
surv = build_surv()
TR = [s for s in expr_tr.columns if s in surv.index]
VA = [s for s in expr_va.columns if s in surv.index]
ttr = surv.loc[TR, "time"].values.astype(float)
etr = surv.loc[TR, "event"].values.astype(int)
ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
print(f"merged train {len(TR)} (ev {int(etr.sum())})")

# ---------------- external cohorts ----------------
EXT = {}
NCI23 = f"{XIAO}/meso_nci2023/supplementary_tables"
ce = pd.read_excel(f"{NCI23}/TableS3_gene_expression.xlsx", header=3)
ce = ce.drop(columns=["Ensembl_gene_ID"], errors="ignore")
ce = ce[~ce["common_gene_name"].astype(str).duplicated(keep="first")].set_index("common_gene_name")
ci = pd.read_csv(f"{FS2}/NCI/Table_S4_clic.csv")
ci.columns = [c.strip().lstrip("﻿") for c in ci.columns]
oscol = [c for c in ci.columns if "overall survival" in c.lower()][0]
evcol = [c for c in ci.columns if "live/dead" in c.lower()][0]
ci["time"] = pd.to_numeric(ci[oscol], errors="coerce") / 30.44
ci["event"] = pd.to_numeric(ci[evcol], errors="coerce")
ci = ci.dropna(subset=["time", "event"])
ci = ci[ci["time"] > 0]
ci["Patient_ID"] = ci["Patient_ID"].astype(str)
ss = [s for s in ci["Patient_ID"] if s in ce.columns]
ci = ci.set_index("Patient_ID").loc[ss]
EXT["NCI2023"] = (ce, ss, ci["time"].values, ci["event"].astype(int).values)

be = pd.read_csv(f"{PROC}/expression_blum_external.tsv.gz", sep="\t", index_col=0)
be = be[~be.index.duplicated(keep="first")]
bs = pd.read_csv(f"{PROC}/survival_blum_external.tsv", sep="\t").dropna(subset=["months", "event"])
bs = bs[bs["months"] > 0].set_index("sample")
ss = [s for s in bs.index if s in be.columns]
EXT["Blum"] = (be, ss, bs.loc[ss, "months"].values.astype(float), bs.loc[ss, "event"].astype(int).values)


for nm, (e, ss, t, ev) in EXT.items():
    print(f"  {nm}: n={len(ss)} events={int(np.sum(ev))} genes={e.shape[0]}")

# ---------------- panels ----------------
PANELS = json.load(open(f"{DIR}/merged_birc5_panels.json"))
for n in (20, 10):
    f = f"{DIR}/meso_pathway4split_panel{n}.tsv"
    if os.path.exists(f):
        PANELS[f"pathway4split-{n}"] = pd.read_csv(f)["gene"].tolist()
FSM = {"LASSO-Cox", "Univariate-Cox", "Random-Forest", "RFE", "FBED", "SES"}
FOCUS = {"BIRC5+CEP55", "BIRC5+CEP55+OXTR"}


def kind_of(k):
    if k.startswith("pathway4split"):
        return "pathway4split"
    if k in FSM:
        return "FS-method"
    return "focus" if k in FOCUS else "published"


# ---------------- biological support ----------------
def load_gmt(f):
    s = {}
    for ln in open(f):
        c = ln.rstrip("\n").split("\t")
        s[c[0]] = set(g for g in c[2:] if g and g != "NA")
    return s


kegg = load_gmt(KEGG)
universe = set(expr_tr.index)
cancer_genes = set().union(*[gs for nm, gs in kegg.items() if nm.split("_")[0] in CANCER_KEGG]) & universe
hdr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0)
idxc = hdr.columns[0]
col_of = {c.split(" (")[0]: c for c in hdr.columns[1:]}


def ora_support(genes):
    G = set(genes) & universe
    M, N = len(universe), len(G)
    rows = []
    for name, gs in kegg.items():
        s = gs & universe
        k = len(G & s)
        if k < 2:
            continue
        rows.append((name, hypergeom.sf(k - 1, M, len(s), N), G & s))
    enr = set()
    if rows:
        rows.sort(key=lambda x: x[1])
        mm = len(rows)
        q = np.minimum.accumulate([r[1] * mm / (i + 1) for i, r in enumerate(rows)][::-1])[::-1].clip(0, 1)
        for (nm, p, ov), qq in zip(rows, q):
            if qq < 0.10:
                enr |= ov
    return round(len(set(genes) & (enr | cancer_genes | DRIVERS)) / max(1, len(genes)), 3)


def depmap(genes):
    mp = [g for g in genes if g in col_of]
    if not mp:
        return 0, np.nan, np.nan
    cr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", usecols=[idxc] + [col_of[g] for g in mp], index_col=idxc)
    cr.columns = mp
    eff = cr.mean(0)
    return len(mp), round(float(eff.mean()), 3), round(float((eff < -0.5).mean()), 3)


COH = [("merged-heldout", expr_va, VA, surv.loc[VA, "time"].values.astype(float),
        surv.loc[VA, "event"].values.astype(int))]
for nm, (e, ss, t, ev) in EXT.items():
    COH.append((nm, e, ss, t, ev))
EXTNAMES = list(EXT.keys())

print("\ntraining + validating each panel on all cohorts ...")
long, bio = [], []
for name, panel in PANELS.items():
    if not panel:
        continue
    use = [g for g in panel if g in expr_tr.index and expr_tr.loc[g, TR].nunique() > 1]
    if not use:
        print(f"  {name}: no usable genes on train -- skipped")
        continue
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(expr_tr, TR, use), ytr)
    nmap, meff, fdep = depmap(use)
    bio.append(dict(panel=name, kind=kind_of(name), n_genes=len(use),
                    depmap_mapped=nmap, mean_effect=meff, frac_dep=fdep,
                    kegg_mpm_support=ora_support(use),
                    n_drivers=len(set(use) & DRIVERS),
                    drivers=",".join(sorted(set(use) & DRIVERS))))
    for cn, expr, ss, t, e in COH:
        C, A, HR, p = metrics(mdl.predict(feats(expr, ss, use)), t, e)
        long.append(dict(panel=name, kind=kind_of(name), cohort=cn, n=len(ss), events=int(np.sum(e)),
                         n_genes=len(use), miss=len([g for g in use if g not in set(expr.index)]),
                         C=C, AUC18=A, HR_perSD=HR, p=p))

L = pd.DataFrame(long)
B = pd.DataFrame(bio)
L.to_csv(f"{DIR}/pathway_full_benchmark.tsv", sep="\t", index=False)

# summary: mean over the truly-external cohorts only
piv = L.pivot_table(index=["panel", "kind"], columns="cohort", values="C").reset_index()
piv["mean_external_C"] = piv[EXTNAMES].mean(axis=1)
S = piv.merge(B[["panel", "frac_dep", "kegg_mpm_support", "n_drivers"]], on="panel")
S = S.sort_values("mean_external_C", ascending=False)
S.to_csv(f"{DIR}/pathway_full_summary.tsv", sep="\t", index=False)

pd.set_option("display.width", 200)
print("\n=== C-index by cohort (sorted by mean external C) ===")
print(S.to_string(index=False))
print("\n=== full metrics (C / AUC18 / HR per SD / p), external cohorts ===")
print(L[L.cohort.isin(EXTNAMES)].sort_values(["cohort", "C"], ascending=[True, False]).to_string(index=False))
print("\n=== biological / functional support ===")
print(B.sort_values("frac_dep", ascending=False).to_string(index=False))
bad = L[L.miss > 0]
if len(bad):
    print("\nWARNING -- panel genes absent from a cohort matrix (scored on imputed rank 0.5):")
    print(bad[["panel", "cohort", "n_genes", "miss"]].to_string(index=False))
print("\nsaved -> pathway_full_benchmark.tsv, pathway_full_summary.tsv")
