"""STEP 19 -- LASSO-Cox distillation WITHIN the 20 selected pathways.

Distill the 1,163 genes spanned by the 20 discovery pathways (17) down to a
compact, pathway-anchored panel by penalised Cox (the 04 idea, scaled up):
elastic-net Coxnet path on TRAIN, 5-fold CV C-index picks the alpha, active
coefficients define the panel. Every surviving gene carries a named KEGG program.
Then validate prognostic C vs ours-20 through the identical CGB-on-rank pipeline.

Outputs: pathwaygene_lasso_panel.tsv, pathwaygene_lasso_benchmark.tsv
"""
import os, gzip, warnings
import numpy as np, pandas as pd
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.linear_model import CoxnetSurvivalAnalysis
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
from sklearn.model_selection import KFold
warnings.filterwarnings("ignore")
D = os.path.dirname(os.path.abspath(__file__)); EXT = f"{D}/external_data"; SEED = 42
GMT = "/UPSTREAM/MS/biomarkerRep/DrugAnchored/pathway/kegg_hsa.gmt"
np.random.seed(SEED)

# ---- train clin + 1,163-gene tertile design ----
clin = pd.read_csv(f"{D}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{D}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"].case_submitter_id if s in clin.index]
ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))

sets = {}
for ln in open(GMT):
    c = ln.rstrip("\n").split("\t"); sets[c[0]] = set(g for g in c[2:] if g and g != "NA")
paths = [l.strip() for l in open(f"{D}/pathway_4split_sets.txt").read().split("=== SOFT UNION")[1].splitlines() if l.strip().startswith("hsa")]
path_of = {}                                              # gene -> its (first) pathway program
for p in paths:
    for g in sets[p]:
        path_of.setdefault(g, p.split("_", 1)[1])

full = pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t", usecols=["gene_name"] + TR)
full = full.dropna(subset=["gene_name"]).groupby("gene_name").mean(numeric_only=True)
measured = set(full.index)
uni = sorted(set().union(*[sets[p] & measured for p in paths]))
def tertile_row(v):
    r = pd.Series(v).rank(method="first"); return pd.qcut(r, 3, labels=[0, 1, 2]).astype(int).values
Xdf = pd.DataFrame({g: tertile_row(full.loc[g, TR].values) for g in uni}, index=TR).astype(float)
keep = [g for g in uni if Xdf[g].nunique() > 1]; Xdf = Xdf[keep]
Xz = ((Xdf - Xdf.mean()) / Xdf.std().replace(0, 1.0)).values
print(f"pathways={len(paths)}  universe genes={len(uni)}  informative on train={len(keep)}  n_train={len(TR)}")

# ---- Coxnet path + 5-fold CV-C to pick alpha ----
net = CoxnetSurvivalAnalysis(l1_ratio=0.9, n_alphas=100, alpha_min_ratio=0.01, max_iter=100000).fit(Xz, ytr)
alphas = net.alphas_
nact = (np.abs(net.coef_) > 1e-8).sum(0)                  # active genes per alpha
cand = [i for i in range(len(alphas)) if 6 <= nact[i] <= 40]
kf = KFold(n_splits=5, shuffle=True, random_state=SEED)
rows = []
for i in cand:
    a = float(alphas[i]); cvs = []
    for tri, tei in kf.split(Xz):
        try:
            mc = CoxnetSurvivalAnalysis(l1_ratio=0.9, alphas=[a], max_iter=100000).fit(Xz[tri], ytr[tri])
            r = mc.predict(Xz[tei])
            cvs.append(concordance_index(ttr[tei], -r, etr[tei]))
        except Exception:
            cvs.append(np.nan)
    rows.append((i, a, int(nact[i]), float(np.nanmean(cvs))))
sw = pd.DataFrame(rows, columns=["idx", "alpha", "n_active", "cv_C"]).sort_values("cv_C", ascending=False)
print("\n--- alpha sweep (top by CV-C) ---"); print(sw.head(8).to_string(index=False))
best = sw.iloc[0]; a_best = float(best.alpha)

final = CoxnetSurvivalAnalysis(l1_ratio=0.9, alphas=[a_best], max_iter=100000).fit(Xz, ytr)
coef = pd.Series(final.coef_[:, 0], index=keep)
panel = coef[coef.abs() > 1e-8].reindex(coef.abs().sort_values(ascending=False).index).dropna()
panel = panel[panel.abs() > 1e-8]
print(f"\nPATHWAY-GENE LASSO PANEL (n={len(panel)}, CV-C={best.cv_C:.3f}, alpha={a_best:.4g}):")
for g in panel.index:
    print(f"  {g:<14} coef={panel[g]:+.4f}  [{path_of.get(g,'?')[:34]}]")
pd.DataFrame({"gene": panel.index, "coef": panel.values,
              "pathway": [path_of.get(g, "?") for g in panel.index]}).to_csv(f"{D}/pathwaygene_lasso_panel.tsv", sep="\t", index=False)

# =================== VALIDATION (identical CGB-on-rank pipeline) ===================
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
tx = pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t"); tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx = tx[[c for c in tx.columns if c in clin.index]]
def feats(ex, samples, pan):
    av = set(ex.index); cols = {}
    for g in pan:
        r = resolve(g, av)
        cols[g] = rank_vec(pd.to_numeric(ex.loc[r, samples], errors="coerce").astype(float).values) if r else np.full(len(samples), 0.5)
    return pd.DataFrame(cols, index=samples)[pan].values
cdr = pd.read_excel(f"{EXT}/TCGA-CDR-Liu2018.xlsx", sheet_name="TCGA-CDR")
cdr = cdr[cdr["type"] == "BRCA"].set_index("bcr_patient_barcode")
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
COHORTS = [("TCGA-unseen", tx, u, ut, ue), ("METABRIC", mbex, mbs, mt, me), ("SCAN-B", sex, sbs, st, se),
           ("GSE42568", *GSE["GSE42568"]), ("GSE20685", *GSE["GSE20685"])]
def run_panel(pan):
    use = [g for g in pan if g in tx.index and tx.loc[g, TR].nunique() > 1]
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, use), ytr)
    return {name: round(concordance_index(t, -mdl.predict(feats(ex, samp, use)), e), 3) for name, ex, samp, t, e in COHORTS}, len(use)

ours20 = pd.read_csv(f"{D}/final_panel.tsv", sep="\t").gene.tolist()
CAND = {"pathway-gene-LASSO": list(panel.index), "ours-20": ours20}
print("\n=== prognostic validation (external cohorts, C-index) ===")
res_rows = []
for name, pan in CAND.items():
    res, nu = run_panel(pan); ext = [res[c] for c in ["METABRIC", "SCAN-B", "GSE42568", "GSE20685"]]
    res_rows.append(dict(panel=name, n_genes=nu, **res, mean_ext=round(float(np.mean(ext)), 3)))
    print(f"  {name:<20} genes={nu:<3} mean_ext_C={np.mean(ext):.3f}")
out = pd.DataFrame(res_rows)[["panel", "n_genes", "TCGA-unseen", "METABRIC", "SCAN-B", "GSE42568", "GSE20685", "mean_ext"]]
out.to_csv(f"{D}/pathwaygene_lasso_benchmark.tsv", sep="\t", index=False)
print("\n" + out.to_string(index=False))
print("\nsaved -> pathwaygene_lasso_panel.tsv, pathwaygene_lasso_benchmark.tsv")
