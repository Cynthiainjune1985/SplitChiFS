"""STEP 7 -- METABRIC under comparable endpoints (tighter external validation).

METABRIC OS is confounded: 43% of deaths are "Died of Other Causes" (non-breast)
and follow-up runs ~30 yr. This re-scores the SAME frozen model under endpoints
comparable to TCGA/SCAN-B:
  OS_full      : all-cause death, no cap (the step-06 number)
  OS_10yr      : all-cause death, administratively censored at 120 mo
  DSS          : disease-specific -- only "Died of Disease" counts; "Died of
                 Other Causes" censored at OS_MONTHS
  DSS_10yr     : disease-specific, censored at 120 mo
SCAN-B OS_10yr is shown too (it has no events >120 mo, so ~identical to OS).

Outputs: metabric_refined_metrics.tsv
"""
import os, pickle, gzip, warnings
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index
warnings.filterwarnings("ignore")

DIR = os.path.dirname(os.path.abspath(__file__))
EXT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "external_data")
M = pickle.load(open(f"{DIR}/model.pkl", "rb"))
mdl, panel, CUT = M["model"], M["panel"], M["cut_value"]

def rank_vec(v):
    v = np.asarray(v, float); out = np.full(len(v), 0.5); keep = ~np.isnan(v)
    if keep.sum() < 3: return out
    r = pd.Series(v[keep]).rank(method="average").values
    out[keep] = (r - 1.0) / (len(r) - 1.0); return out
def score(expr_by_sym, samples):
    cols = {g: (rank_vec(pd.to_numeric(expr_by_sym.loc[g, samples], errors="coerce").astype(float).values)
                if g in expr_by_sym.index else np.full(len(samples), 0.5)) for g in panel}
    F = pd.DataFrame(cols, index=samples)[panel]
    return mdl.predict(F.values)
def lm(t, e, T):
    y = np.full(len(t), np.nan); y = np.where((e == 1) & (t <= T), 1, y); y = np.where(t > T, 0, y); return y
def metrics(name, s, t, e):
    t = np.asarray(t, float); e = np.asarray(e, int)
    C = concordance_index(t, -s, e)
    sz = (s - s.mean()) / (s.std() or 1.0)
    rc = CoxPHFitter().fit(pd.DataFrame({"s": sz, "time": t, "event": e}), "time", "event").summary.loc["s"]
    hi = (s >= CUT).astype(int)
    kmp = logrank_test(t[hi == 1], t[hi == 0], e[hi == 1], e[hi == 0]).p_value if hi.sum() and (1 - hi).sum() else np.nan
    a60 = (lambda y, k: roc_auc_score(y[k].astype(int), s[k]) if len(set(y[~np.isnan(y)])) >= 2 else np.nan)(lm(t, e, 60), ~np.isnan(lm(t, e, 60)))
    print(f"  {name:<16} n={len(s)} ev={int(e.sum()):4d}  C={C:.3f}  HR/SD={float(rc['exp(coef)']):.2f}"
          f"[{float(rc['exp(coef) lower 95%']):.2f},{float(rc['exp(coef) upper 95%']):.2f}] p={float(rc['p']):.2g}"
          f"  AUC60={a60:.3f}  KM_p={kmp:.2g}")
    return dict(endpoint=name, n=len(s), events=int(e.sum()), C=round(C, 3),
                HR_perSD=round(float(rc["exp(coef)"]), 2), HR_perSD_lo=round(float(rc["exp(coef) lower 95%"]), 2),
                HR_perSD_hi=round(float(rc["exp(coef) upper 95%"]), 2), HR_perSD_p=float(rc["p"]),
                AUC60=round(a60, 3), KM_p=kmp)

# ---- METABRIC ----
cl = pd.read_csv(f"{EXT}/METABRIC/data_clinical_patient.txt", sep="\t", comment="#")
cl["t"] = pd.to_numeric(cl["OS_MONTHS"], errors="coerce")
cl["vs"] = cl["VITAL_STATUS"].astype(str).str.strip()
cl = cl.dropna(subset=["t"]); cl = cl[cl["t"] > 0]
cl = cl[cl["vs"].isin(["Living", "Died of Disease", "Died of Other Causes"])].set_index("PATIENT_ID")
ex = pd.read_csv(f"{EXT}/METABRIC/data_mrna_illumina_microarray.txt", sep="\t").drop(columns=["Entrez_Gene_Id"]).set_index("Hugo_Symbol")
ex = ex[~ex.index.duplicated(keep="first")]
samp = [s for s in cl.index if s in ex.columns]
cl = cl.loc[samp]; s_mb = score(ex, samp)
t = cl["t"].values
os_e = (cl["vs"] != "Living").astype(int).values
dss_e = (cl["vs"] == "Died of Disease").astype(int).values
def cap(t, e, T=120.0):
    e2 = np.where(t > T, 0, e); t2 = np.minimum(t, T); return t2, e2
t_os10, e_os10 = cap(t, os_e); t_dss10, e_dss10 = cap(t, dss_e)

print("METABRIC (frozen TCGA-BRCA 20-gene model), comparable endpoints:")
rows = [metrics("OS_full", s_mb, t, os_e),
        metrics("OS_10yr", s_mb, t_os10, e_os10),
        metrics("DSS", s_mb, t, dss_e),
        metrics("DSS_10yr", s_mb, t_dss10, e_dss10)]
for r in rows: r["cohort"] = "METABRIC"

# ---- SCAN-B OS_10yr (sanity: ~= OS) ----
def parse(path, key):
    titles = vals = None
    for line in gzip.open(path, "rt"):
        if line.startswith("!Sample_title"):
            titles = [x.strip().strip('"') for x in line.rstrip().split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            v = [x.strip().strip('"') for x in line.rstrip().split("\t")[1:]]
            if v and v[0].lower().startswith(key):
                vals = [x.split(":", 1)[1].strip() if ":" in x else "" for x in v]
    return titles, vals
meta = []
for p in ["GSE96058-GPL11154_series_matrix.txt.gz", "GSE96058-GPL18573_series_matrix.txt.gz"]:
    ti, dv = parse(f"{EXT}/SCAN_B_GSE96058/{p}", "overall survival days")
    _, ev = parse(f"{EXT}/SCAN_B_GSE96058/{p}", "overall survival event")
    meta.append(pd.DataFrame({"title": ti, "days": dv, "event": ev}))
sm = pd.concat(meta, ignore_index=True)
sm["t"] = pd.to_numeric(sm["days"], errors="coerce") / 30.4375
sm["e"] = pd.to_numeric(sm["event"], errors="coerce")
sm = sm.dropna(subset=["t", "e"]); sm = sm[sm["t"] > 0].drop_duplicates("title").set_index("title")
sex = pd.read_csv(f"{EXT}/SCAN_B_GSE96058/GSE96058_gene_expression.csv.gz", index_col=0)
sex = sex.loc[:, ~sex.columns.str.contains("repl")]; sex = sex[~sex.index.duplicated(keep="first")]
ssamp = [s for s in sm.index if s in sex.columns]; sm = sm.loc[ssamp]
s_sb = score(sex, ssamp)
t2, e2 = cap(sm["t"].values, sm["e"].values.astype(int))
print("\nSCAN-B (reference):")
r = metrics("OS_full", s_sb, sm["t"].values, sm["e"].values.astype(int)); r["cohort"] = "SCAN-B"; rows.append(r)
r = metrics("OS_10yr", s_sb, t2, e2); r["cohort"] = "SCAN-B"; rows.append(r)

out = pd.DataFrame(rows)[["cohort", "endpoint", "n", "events", "C", "HR_perSD", "HR_perSD_lo", "HR_perSD_hi", "HR_perSD_p", "AUC60", "KM_p"]]
out.to_csv(f"{DIR}/metabric_refined_metrics.tsv", sep="\t", index=False)
print("\n" + out.to_string(index=False))
print("\nsaved -> metabric_refined_metrics.tsv")
