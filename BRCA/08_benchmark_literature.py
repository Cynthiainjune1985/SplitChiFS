"""STEP 8 -- Benchmark our BRCA panel + selection method vs the literature.

Every signature is run through the IDENTICAL pipeline so differences reflect the
GENE SET / selection method, not the model:
  - train ComponentwiseGB on the TCGA-BRCA 80% TRAIN (within-cohort rank features)
  - validate on TCGA-BRCA unseen 20% (OS), METABRIC (DSS<=10yr), SCAN-B (OS)
Mean external C = mean(METABRIC, SCAN-B) -- the two truly independent cohorts.

Compared:
  ours-20            : epistatic-chi2 discovery + bootstrap + LASSO-Cox (this work)
  PAM50              : Parker 2009 (intrinsic-subtype centroids)
  Oncotype-16        : Paik 2004 (21-gene RS, 16 cancer genes)
  CCP/Prolaris-31    : Cuzick 2011 (cell-cycle proliferation)
  MKI67-only         : single proliferation marker (clinical baseline)
  UniCox-top20       : naive selection -- top-20 univariate-Cox genes (train)
  LASSO-1000         : naive selection -- elastic-net Cox on all top-1000-var genes
  random-20 (null)   : 50 random 20-gene panels (null distribution)

Outputs: literature_benchmark.tsv, literature_benchmark.txt
"""
import os, gzip, warnings
import numpy as np, pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
warnings.filterwarnings("ignore")

DIR = os.path.dirname(os.path.abspath(__file__))
EXT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "external_data")
SEED = 42

# ---------- literature signatures (current symbols; ALIAS adds old names) ----------
OURS = pd.read_csv(f"{DIR}/final_panel.tsv", sep="\t")["gene"].tolist()
PAM50 = ['ACTR3B','ANLN','BAG1','BCL2','BIRC5','BLVRA','CCNB1','CCNE1','CDC20','CDC6','NUF2','CENPF','CEP55',
         'CXXC5','EGFR','ERBB2','ESR1','EXO1','FGFR4','FOXA1','FOXC1','GPR160','GRB7','KIF2C','NDC80','KRT14',
         'KRT17','KRT5','MAPT','MDM2','MELK','MIA','MKI67','MLPH','MMP11','MYBL2','MYC','NAT1','ORC6','PGR',
         'PHGDH','PTTG1','RRM2','SFRP1','SLC39A6','TMEM45B','TYMS','UBE2C','UBE2T']
ONCOTYPE16 = ['MKI67','AURKA','BIRC5','CCNB1','MYBL2','MMP11','CTSV','GRB7','ERBB2','ESR1','PGR','BCL2',
              'SCUBE2','GSTM1','CD68','BAG1']
CCP31 = ['FOXM1','ASPM','TK1','PRC1','CDC20','BUB1B','PBK','DTL','CDKN3','RRM2','ASF1B','CEP55','CDK1','DLGAP5',
         'SKA1','RAD51','KIF11','BIRC5','RAD54L','CENPM','CDCA8','ORC6','MCM10','PTTG1','NUSAP1','CENPF',
         'KIF20A','CDCA3','PCLAF','TOP2A','TYMS']
ALIAS = {'NUF2':['CDCA1'],'NDC80':['KNTC2'],'ORC6':['ORC6L'],'AURKA':['STK15','AURORA2'],'CTSV':['CTSL2'],
         'CDK1':['CDC2'],'PCLAF':['KIAA0101'],'TK1':['TK'],'SLC39A6':['LIV1']}

def resolve(g, available):
    if g in available: return g
    for a in ALIAS.get(g, []):
        if a in available: return a
    return None

def rank_vec(v):
    v = np.asarray(v, float); out = np.full(len(v), 0.5); keep = ~np.isnan(v)
    if keep.sum() < 3: return out
    r = pd.Series(v[keep]).rank(method="average").values
    out[keep] = (r - 1.0) / (len(r) - 1.0); return out
from sklearn.metrics import roc_auc_score
def auc_at(t, e, s, T):
    y = np.full(len(t), np.nan); y = np.where((e == 1) & (t <= T), 1, y); y = np.where(t > T, 0, y)
    k = ~np.isnan(y); yy = y[k].astype(int)
    return roc_auc_score(yy, s[k]) if len(set(yy)) >= 2 else np.nan

# ---------- load cohorts (expression indexed by symbol) ----------
clin = pd.read_csv(f"{DIR}/blca_clinical.tsv", sep="\t", index_col=0)
split = pd.read_csv(f"{DIR}/split_ids.tsv", sep="\t")
TR = [s for s in split[split.split == "train"].case_submitter_id if s in clin.index]
TE = [s for s in split[split.split == "unseen"].case_submitter_id if s in clin.index]
tx = pd.read_csv(f"{DIR}/blca_log2tpm.tsv", sep="\t")
tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tcga_ex = tx[[c for c in tx.columns if c in clin.index]]

# METABRIC DSS<=10yr
mb_cl = pd.read_csv(f"{EXT}/METABRIC/data_clinical_patient.txt", sep="\t", comment="#")
mb_cl["t"] = pd.to_numeric(mb_cl["OS_MONTHS"], errors="coerce"); mb_cl["vs"] = mb_cl["VITAL_STATUS"].astype(str).str.strip()
mb_cl = mb_cl.dropna(subset=["t"]); mb_cl = mb_cl[(mb_cl.t > 0) & mb_cl.vs.isin(["Living","Died of Disease","Died of Other Causes"])].set_index("PATIENT_ID")
e = (mb_cl["vs"] == "Died of Disease").astype(int).values; t = mb_cl["t"].values
mb_cl["event"] = np.where(t > 120, 0, e); mb_cl["time"] = np.minimum(t, 120.0)
mb_ex = pd.read_csv(f"{EXT}/METABRIC/data_mrna_illumina_microarray.txt", sep="\t").drop(columns=["Entrez_Gene_Id"])
mb_ex = mb_ex[~mb_ex.Hugo_Symbol.duplicated(keep="first")].set_index("Hugo_Symbol")

# SCAN-B OS
def parse(path, key):
    ti = vals = None
    for line in gzip.open(path, "rt"):
        if line.startswith("!Sample_title"): ti = [x.strip().strip('"') for x in line.rstrip().split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            v = [x.strip().strip('"') for x in line.rstrip().split("\t")[1:]]
            if v and v[0].lower().startswith(key): vals = [x.split(":",1)[1].strip() if ":" in x else "" for x in v]
    return ti, vals
meta = []
for p in ["GSE96058-GPL11154_series_matrix.txt.gz", "GSE96058-GPL18573_series_matrix.txt.gz"]:
    ti, dv = parse(f"{EXT}/SCAN_B_GSE96058/{p}", "overall survival days"); _, ev = parse(f"{EXT}/SCAN_B_GSE96058/{p}", "overall survival event")
    meta.append(pd.DataFrame({"title": ti, "days": dv, "event": ev}))
sm = pd.concat(meta, ignore_index=True)
sm["time"] = pd.to_numeric(sm["days"], errors="coerce") / 30.4375; sm["event"] = pd.to_numeric(sm["event"], errors="coerce")
sm = sm.dropna(subset=["time","event"]); sm = sm[sm.time > 0].drop_duplicates("title").set_index("title")
sb_ex = pd.read_csv(f"{EXT}/SCAN_B_GSE96058/GSE96058_gene_expression.csv.gz", index_col=0)
sb_ex = sb_ex.loc[:, ~sb_ex.columns.str.contains("repl")]; sb_ex = sb_ex[~sb_ex.index.duplicated(keep="first")]

COHORTS = {"TCGA_unseen": (tcga_ex, clin.loc[TE]), "METABRIC_DSS10": (mb_ex, mb_cl), "SCAN_B": (sb_ex, sm)}

def feats(expr, samples, genes):
    avail = set(expr.index); cols = {}
    for g in genes:
        r = resolve(g, avail)
        cols[g] = rank_vec(pd.to_numeric(expr.loc[r, samples], errors="coerce").astype(float).values) if r else np.full(len(samples), 0.5)
    return pd.DataFrame(cols, index=samples)[genes]

def run(genes):
    Ftr = feats(tcga_ex, TR, genes)
    use = [g for g in genes if pd.Series(Ftr[g]).nunique() > 1]
    if len(use) < 1: return None
    Xtr = Ftr[use].values
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(
        Xtr, Surv.from_arrays(clin.loc[TR, "event"].astype(bool).values, clin.loc[TR, "time"].values.astype(float)))
    res = {"n_genes": len(use)}
    for cn, (ex, cl) in COHORTS.items():
        samp = [s for s in cl.index if s in ex.columns]
        s = mdl.predict(feats(ex, samp, genes)[use].values)
        tt = cl.loc[samp, "time"].values.astype(float); ee = cl.loc[samp, "event"].astype(int).values
        C = concordance_index(tt, -s, ee)
        sz = (s - s.mean()) / (s.std() or 1.0)
        try:
            rc = CoxPHFitter().fit(pd.DataFrame({"s": sz, "time": tt, "event": ee}), "time", "event").summary.loc["s"]
            HRsd, lo, hi, pv = (float(rc["exp(coef)"]), float(rc["exp(coef) lower 95%"]),
                                float(rc["exp(coef) upper 95%"]), float(rc["p"]))
        except Exception:
            HRsd = lo = hi = pv = np.nan
        res[cn] = dict(n=len(samp), ev=int(ee.sum()), C=C, HRsd=HRsd, HRlo=lo, HRhi=hi, p=pv,
                       AUC60=auc_at(tt, ee, s, 60))
    return res

# ---------- naive-selection ablations (train-only) ----------
M1000 = pd.read_csv(f"{DIR}/blca_train_matrix.tsv", sep="\t", index_col=0)
allg = [c[4:] for c in M1000.columns if c.startswith("EXP_")]
# univariate Cox screen on train tertile features
uni = []
for g in allg:
    x = M1000[f"EXP_{g}"].astype(float).values
    if len(set(x)) < 2: continue
    try:
        p = CoxPHFitter().fit(pd.DataFrame({"x": x, "time": M1000.time.values, "event": M1000.event.astype(int).values}), "time", "event").summary.loc["x", "p"]
        uni.append((g, p))
    except Exception: pass
UNICOX20 = [g for g, _ in sorted(uni, key=lambda z: z[1])[:20]]
# elastic-net Cox on all top-1000 via Coxnet (stable for p>>n); pick lambda ~20 genes
from sksurv.linear_model import CoxnetSurvivalAnalysis
XL = M1000[[f"EXP_{g}" for g in allg]].astype(float).values
yL = Surv.from_arrays(M1000.event.astype(bool).values, M1000.time.values.astype(float))
cn = CoxnetSurvivalAnalysis(l1_ratio=0.9, alpha_min_ratio=0.01, max_iter=100000).fit(XL, yL)
coef_path = cn.coef_                      # genes x n_alphas
nnz = (np.abs(coef_path) > 1e-8).sum(axis=0)
j = int(np.argmin(np.abs(nnz - 20)))      # alpha giving closest to 20 nonzero
LASSO1000 = [allg[i] for i in np.where(np.abs(coef_path[:, j]) > 1e-8)[0]]
print(f"naive selections -> UniCox-top20: {len(UNICOX20)} genes; LASSO-1000: {len(LASSO1000)} genes")

NAMED = [("ours-20", OURS), ("PAM50", PAM50), ("Oncotype-16", ONCOTYPE16), ("CCP/Prolaris-31", CCP31),
         ("MKI67-only", ["MKI67"]), ("UniCox-top20", UNICOX20), ("LASSO-1000", LASSO1000)]

rows = []
for name, genes in NAMED:
    r = run(genes)
    if r is None: continue
    extC = np.mean([r["METABRIC_DSS10"]["C"], r["SCAN_B"]["C"]])
    extA = np.mean([r["METABRIC_DSS10"]["AUC60"], r["SCAN_B"]["AUC60"]])
    extH = np.mean([r["METABRIC_DSS10"]["HRsd"], r["SCAN_B"]["HRsd"]])
    rows.append(dict(panel=name, n_genes=r["n_genes"],
                     C_TCGA=round(r["TCGA_unseen"]["C"], 3), C_METABRIC=round(r["METABRIC_DSS10"]["C"], 3),
                     C_SCANB=round(r["SCAN_B"]["C"], 3), mean_ext_C=round(extC, 3),
                     AUC60_TCGA=round(r["TCGA_unseen"]["AUC60"], 3), AUC60_METABRIC=round(r["METABRIC_DSS10"]["AUC60"], 3),
                     AUC60_SCANB=round(r["SCAN_B"]["AUC60"], 3), mean_ext_AUC60=round(extA, 3),
                     HRsd_TCGA=round(r["TCGA_unseen"]["HRsd"], 2), HRsd_METABRIC=round(r["METABRIC_DSS10"]["HRsd"], 2),
                     HRsd_SCANB=round(r["SCAN_B"]["HRsd"], 2), mean_ext_HRsd=round(extH, 2),
                     p_TCGA=r["TCGA_unseen"]["p"], p_METABRIC=r["METABRIC_DSS10"]["p"], p_SCANB=r["SCAN_B"]["p"]))
    print(f"  {name:<16} genes={r['n_genes']:>3} | C ext={extC:.3f} | AUC60 ext={extA:.3f} | HR/SD ext={extH:.2f}"
          f"  (TCGA C={r['TCGA_unseen']['C']:.3f} AUC={r['TCGA_unseen']['AUC60']:.3f} HR={r['TCGA_unseen']['HRsd']:.2f})")

# ---------- random-20 null ----------
rng = np.random.default_rng(SEED)
expressed = [g for g in tcga_ex.index if isinstance(g, str)]
null_ext = []
for i in range(50):
    rg = list(rng.choice(expressed, size=20, replace=False))
    r = run(rg)
    if r: null_ext.append(np.mean([r["METABRIC_DSS10"]["C"], r["SCAN_B"]["C"]]))
null_ext = np.array(null_ext)
ours_ext = [r for r in rows if r["panel"] == "ours-20"][0]["mean_ext_C"]
pct = float((null_ext < ours_ext).mean() * 100)
print(f"\nrandom-20 null (n={len(null_ext)}): mean_ext C = {null_ext.mean():.3f} +/- {null_ext.std():.3f} "
      f"[{null_ext.min():.3f},{null_ext.max():.3f}];  ours={ours_ext:.3f} -> {pct:.0f}th percentile")

out = pd.DataFrame(rows).sort_values("mean_ext_C", ascending=False)
out.to_csv(f"{DIR}/literature_benchmark.tsv", sep="\t", index=False)

cT = ["C_TCGA", "C_METABRIC", "C_SCANB", "mean_ext_C"]
cA = ["AUC60_TCGA", "AUC60_METABRIC", "AUC60_SCANB", "mean_ext_AUC60"]
cH = ["HRsd_TCGA", "HRsd_METABRIC", "HRsd_SCANB", "mean_ext_HRsd"]
tbl_C = out[["panel", "n_genes"] + cT].to_string(index=False)
tbl_A = out.sort_values("mean_ext_AUC60", ascending=False)[["panel", "n_genes"] + cA].to_string(index=False)
tbl_H = out.sort_values("mean_ext_HRsd", ascending=False)[["panel", "n_genes"] + cH].to_string(index=False)
with open(f"{DIR}/literature_benchmark.txt", "w") as f:
    f.write("BRCA benchmark: ours vs literature, identical CGB pipeline\n")
    f.write("Eval: TCGA_unseen=OS(20% holdout)  METABRIC=DSS<=10yr  SCAN-B=OS ; mean_ext=mean(METABRIC,SCAN-B)\n")
    f.write("AUC60 = time-dependent ROC AUC at 60 months ; HRsd = Cox HR per +1 SD of risk score\n\n")
    f.write("=== Concordance (C-index) ===\n" + tbl_C + "\n\n")
    f.write("=== Time-dependent AUC @60mo ===\n" + tbl_A + "\n\n")
    f.write("=== Hazard ratio per SD ===\n" + tbl_H + "\n\n")
    f.write(f"random-20 null (50 draws): mean_ext C = {null_ext.mean():.3f} +/- {null_ext.std():.3f} "
            f"[{null_ext.min():.3f},{null_ext.max():.3f}]\n")
    f.write(f"ours-20 mean_ext C = {ours_ext:.3f}  ->  beats {pct:.0f}% of random 20-gene panels\n")
print("\n=== C-index ===\n" + tbl_C)
print("\n=== AUC@60mo ===\n" + tbl_A)
print("\n=== HR per SD ===\n" + tbl_H)
print("\nsaved -> literature_benchmark.tsv, literature_benchmark.txt")
