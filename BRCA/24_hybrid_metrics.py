"""STEP 24 -- full metrics (C, AUC@60mo, HR/SD, Cox p, n, events) per cohort for
the hybrid 6+top14 gene panel, vs ours-20. Same CGB-on-rank pipeline as 11."""
import os, gzip, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
D = os.path.dirname(os.path.abspath(__file__)); EXT = f"{D}/external_data"; SEED = 42
ALIAS = {'NUF2':['CDCA1'],'NDC80':['KNTC2'],'ORC6':['ORC6L'],'AURKA':['STK15'],'CTSV':['CTSL2'],'CDK1':['CDC2']}
def resolve(g, av):
    if g in av: return g
    for a in ALIAS.get(g, []):
        if a in av: return a
    return None
def rank_vec(v):
    v = np.asarray(v, float); out = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return out
    out[k] = (pd.Series(v[k]).rank(method="average").values - 1.0) / (k.sum() - 1.0); return out
def cap10(t, e, T=120.0):
    t = np.asarray(t, float); e = np.asarray(e, int); return np.minimum(t, T), np.where(t > T, 0, e)
def feats(ex, samples, pan):
    av = set(ex.index); cols = {}
    for g in pan:
        r = resolve(g, av)
        cols[g] = rank_vec(pd.to_numeric(ex.loc[r, samples], errors="coerce").astype(float).values) if r else np.full(len(samples), 0.5)
    return pd.DataFrame(cols, index=samples)[pan].values
clin = pd.read_csv(f"{D}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{D}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"].case_submitter_id if s in clin.index]
tx = pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t"); tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx = tx[[c for c in tx.columns if c in clin.index]]
ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
cdr = pd.read_excel(f"{EXT}/TCGA-CDR-Liu2018.xlsx", sheet_name="TCGA-CDR"); cdr = cdr[cdr["type"] == "BRCA"].set_index("bcr_patient_barcode")
u = [c for c in UN if c in cdr.index and pd.notna(cdr.loc[c, "DSS.time"]) and cdr.loc[c, "DSS.time"] > 0]
ut, ue = cap10(cdr.loc[u, "DSS.time"].values / 30.4375, cdr.loc[u, "DSS"].values)
mb = pd.read_csv(f"{EXT}/METABRIC/data_clinical_patient.txt", sep="\t", comment="#")
mb["vs"] = mb.VITAL_STATUS.astype(str).str.strip(); mb["t0"] = pd.to_numeric(mb.OS_MONTHS, errors="coerce")
mb = mb.dropna(subset=["t0"]); mb = mb[(mb.t0 > 0) & mb.vs.isin(["Living", "Died of Disease", "Died of Other Causes"])].set_index("PATIENT_ID")
mbex = pd.read_csv(f"{EXT}/METABRIC/data_mrna_illumina_microarray.txt", sep="\t").drop(columns=["Entrez_Gene_Id"]).set_index("Hugo_Symbol")
mbex = mbex[~mbex.index.duplicated(keep="first")]; mbs = [s for s in mb.index if s in mbex.columns]; mb = mb.loc[mbs]
mt, me = cap10(mb.t0.values, (mb.vs == "Died of Disease").astype(int).values)
def parse(path, key):
    ti = vv = None
    for line in gzip.open(path, "rt"):
        if line.startswith("!Sample_title"): ti = [x.strip().strip('"') for x in line.rstrip().split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            v = [x.strip().strip('"') for x in line.rstrip().split("\t")[1:]]
            if v and v[0].lower().startswith(key): vv = [x.split(":", 1)[1].strip() if ":" in x else "" for x in v]
    return ti, vv
meta = []
for p in ["GSE96058-GPL11154_series_matrix.txt.gz", "GSE96058-GPL18573_series_matrix.txt.gz"]:
    ti, dv = parse(f"{EXT}/SCAN_B_GSE96058/{p}", "overall survival days"); _, ev = parse(f"{EXT}/SCAN_B_GSE96058/{p}", "overall survival event")
    meta.append(pd.DataFrame({"title": ti, "days": dv, "event": ev}))
sm = pd.concat(meta, ignore_index=True); sm["t"] = pd.to_numeric(sm.days, errors="coerce") / 30.4375; sm["e"] = pd.to_numeric(sm.event, errors="coerce")
sm = sm.dropna(subset=["t", "e"]); sm = sm[sm.t > 0].drop_duplicates("title").set_index("title")
sex = pd.read_csv(f"{EXT}/SCAN_B_GSE96058/GSE96058_gene_expression.csv.gz", index_col=0)
sex = sex.loc[:, ~sex.columns.str.contains("repl")]; sex = sex[~sex.index.duplicated(keep="first")]
sbs = [s for s in sm.index if s in sex.columns]; sm = sm.loc[sbs]; st, se = cap10(sm.t.values, sm.e.values.astype(int))
GSE = {}
for g in ["GSE42568", "GSE20685"]:
    cl = pd.read_csv(f"{EXT}/{g}/clinical_os.tsv", sep="\t", index_col=0)
    ge = pd.read_csv(f"{EXT}/{g}/expr_symbol.tsv", sep="\t", index_col=0); ge = ge[~ge.index.duplicated(keep="first")]
    ss = [x for x in cl.index if x in ge.columns]; cl = cl.loc[ss]; t, e = cap10(cl.time.values, cl.event.astype(int).values)
    GSE[g] = (ge, ss, t, e)
COHORTS = [("TCGA-unseen", tx, u, ut, ue, "DSS<=10y"), ("METABRIC", mbex, mbs, mt, me, "DSS<=10y"),
           ("SCAN-B", sex, sbs, st, se, "OS<=10y"), ("GSE42568", *GSE["GSE42568"], "OS<=10y"),
           ("GSE20685", *GSE["GSE20685"], "OS<=10y")]

def metrics(s, t, e):
    C = concordance_index(t, -s, e)
    y = np.where((e == 1) & (t <= 60), 1, np.where(t > 60, 0, np.nan)); k = ~np.isnan(y)
    A = roc_auc_score(y[k].astype(int), s[k]) if len(set(y[k])) >= 2 else np.nan
    sz = (s - s.mean()) / (s.std() or 1)
    try:
        r = CoxPHFitter().fit(pd.DataFrame({"s": sz, "time": t, "event": e}), "time", "event").summary.loc["s"]
        HR, p = float(r["exp(coef)"]), float(r["p"])
    except Exception: HR, p = np.nan, np.nan
    return C, A, HR, p

HALLMARK6 = ["CYP27A1", "ERRFI1", "NEFH", "PDP1", "SERPINA1", "TFPI2"]
o = pd.read_csv(f"{D}/final_panel.tsv", sep="\t")
ours_ranked = o.reindex(o.coef.abs().sort_values(ascending=False).index).gene.tolist()
hybrid = list(dict.fromkeys(HALLMARK6 + ours_ranked[:14]))
PANELS = {"hybrid-6+top14": hybrid, "ours-20": ours_ranked}
long = []
for name, panel in PANELS.items():
    use = [g for g in panel if g in tx.index and tx.loc[g, TR].nunique() > 1]
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, use), ytr)
    for cn, ex, samp, t, e, ep in COHORTS:
        C, A, HR, p = metrics(mdl.predict(feats(ex, samp, use)), t, e)
        long.append(dict(panel=name, cohort=cn, endpoint=ep, n=len(samp), events=int(np.sum(e)),
                         C=round(C, 3), AUC60=round(A, 3), HR_perSD=round(HR, 2), cox_p=p, sig=p < 0.05))
L = pd.DataFrame(long)
L.to_csv(f"{D}/hybrid_metrics_full.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print("=== hybrid-6+top14 : full metrics per cohort ===")
h = L[L.panel == "hybrid-6+top14"].copy(); h["cox_p"] = h["cox_p"].map(lambda x: f"{x:.1e}")
print(h[["cohort", "endpoint", "n", "events", "C", "AUC60", "HR_perSD", "cox_p", "sig"]].to_string(index=False))
ext = L[(L.panel == "hybrid-6+top14") & L.cohort.isin(["METABRIC", "SCAN-B", "GSE42568", "GSE20685"])]
print(f"\nmean over 4 external: C={ext.C.mean():.3f}  AUC60={ext.AUC60.mean():.3f}  HR/SD={ext.HR_perSD.mean():.2f}  "
      f"sig={int(ext.sig.sum())}/4")
print("\n=== ours-20 (reference), same metrics ===")
r = L[L.panel == "ours-20"].copy(); r["cox_p"] = r["cox_p"].map(lambda x: f"{x:.1e}")
print(r[["cohort", "n", "events", "C", "AUC60", "HR_perSD", "cox_p", "sig"]].to_string(index=False))
exto = L[(L.panel == "ours-20") & L.cohort.isin(["METABRIC", "SCAN-B", "GSE42568", "GSE20685"])]
print(f"\nmean over 4 external: C={exto.C.mean():.3f}  AUC60={exto.AUC60.mean():.3f}  HR/SD={exto.HR_perSD.mean():.2f}  sig={int(exto.sig.sum())}/4")
print("\nhybrid panel:", ", ".join(hybrid))
print("saved -> hybrid_metrics_full.tsv")
