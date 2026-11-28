"""STEP 27 -- relax the support/dependency bar and select a PROGNOSTIC panel from
the 18-pathway genes by 5-fold cross-validation IN TRAINING.

The strict supported+enriched panel (26) maxed DepMap/KEGG (frac_dep 1.0, support
1.0) but was the least prognostic (ext C 0.556) -- it was chosen purely by
dependency strength, never for prognosis. Here we:
  1. RELAX the pool: 18-pathway genes that are a moderate dependency (eff<-0.3) OR
     a KEGG-cancer/driver member (lets prognostic-but-not-essential genes in).
  2. SELECT for prognosis by LASSO-Cox with 5-fold TRAIN CV picking the alpha.
  3. Score every panel by 5-fold TRAIN CV C-index (CGB-on-rank), plus its DepMap
     frac_dep + KEGG support, plus external C for context.
Output: relaxed_cv_panel.tsv, relaxed_cv_benchmark.tsv
"""
import os, gzip, json, warnings
import numpy as np, pandas as pd
from scipy.stats import hypergeom
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.linear_model import CoxnetSurvivalAnalysis
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
from sklearn.model_selection import KFold
warnings.filterwarnings("ignore")
D = os.path.dirname(os.path.abspath(__file__)); EXT = f"{D}/external_data"; SEED = 42
DM = "/UPSTREAM/fs/depmap"
HALL = "/home/ubuntu/.cache/gseapy/Enrichr.MSigDB_Hallmark_2020.gmt"
KEGG = "/UPSTREAM/MS/biomarkerRep/DrugAnchored/pathway/kegg_hsa.gmt"
CANCER_KEGG = ("hsa05200","hsa05202","hsa04010","hsa04151","hsa04115","hsa04110","hsa04310","hsa04350","hsa04520","hsa04068","hsa04210","hsa05224")
DRIVERS = {"TP53","PIK3CA","GATA3","MAP3K1","CDH1","PTEN","ERBB2","ESR1","MYC","CCND1","RB1","BRCA1","BRCA2","AKT1","FOXA1","MAP2K4","NCOR1","KMT2C","ARID1A","NF1","RUNX1","CBFB","TBX3","PIK3R1","CDKN1B","MKI67","AURKA","PGR","BCL2"}
SEL_PATHS = ["Adipogenesis","Allograft Rejection","Apical Junction","Apical Surface","Bile Acid Metabolism",
             "Cholesterol Homeostasis","Coagulation","DNA Repair","Estrogen Response Late","G2-M Checkpoint",
             "Glycolysis","Myc Targets V1","Oxidative Phosphorylation","Reactive Oxygen Species Pathway",
             "Spermatogenesis","UV Response Up","mTORC1 Signaling","p53 Pathway"]
DEP_RELAX = -0.3
np.random.seed(SEED)

def load_gmt(f):
    s = {}
    for ln in open(f):
        c = ln.rstrip("\n").split("\t"); s[c[0]] = set(g for g in c[2:] if g and g != "NA")
    return s
hall = load_gmt(HALL); kegg = load_gmt(KEGG)
uni = sorted(set().union(*[hall[p] for p in SEL_PATHS]))
cancer_genes = set().union(*[gs for nm, gs in kegg.items() if nm.split("_")[0] in CANCER_KEGG])
supported_set = cancer_genes | DRIVERS

# ---- CRISPR effect ----
hdr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0); idx = hdr.columns[0]
col_of = {c.split(" (")[0]: c for c in hdr.columns[1:]}
need = [g for g in uni if g in col_of]
crispr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", usecols=[idx] + [col_of[g] for g in need], index_col=idx)
crispr.columns = [c.split(" (")[0] for c in crispr.columns]
m = pd.read_csv(f"{DM}/Model.csv"); mid = [c for c in m.columns if c in ("ModelID", "depmap_id")][0]; m = m.set_index(mid)
breast = m.index[m["OncotreeLineage"] == "Breast"]
eff_pan = crispr.mean(0)

# ---- train survival + expression ----
clin = pd.read_csv(f"{D}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{D}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"].case_submitter_id if s in clin.index]
ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
full = pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t", usecols=["gene_name"] + TR)
full = full.dropna(subset=["gene_name"]).groupby("gene_name").mean(numeric_only=True)
measured = set(full.index)

# ---- RELAXED pool ----
pool = [g for g in need if (eff_pan[g] < DEP_RELAX or g in supported_set) and g in measured]
print(f"18-pathway genes CRISPR-mapped={len(need)}  RELAXED pool (eff<{DEP_RELAX} OR KEGG-supported)={len(pool)}")

def tertile_row(v):
    r = pd.Series(v).rank(method="first"); return pd.qcut(r, 3, labels=[0, 1, 2]).astype(int).values
Xdf = pd.DataFrame({g: tertile_row(full.loc[g, TR].values) for g in pool}, index=TR).astype(float)
keep = [g for g in pool if Xdf[g].nunique() > 1]; Xdf = Xdf[keep]
Xz = ((Xdf - Xdf.mean()) / Xdf.std().replace(0, 1.0)).values

# ---- LASSO-Cox, alpha by 5-fold TRAIN CV ----
net = CoxnetSurvivalAnalysis(l1_ratio=0.9, n_alphas=100, alpha_min_ratio=0.01, max_iter=100000).fit(Xz, ytr)
alphas = net.alphas_; nact = (np.abs(net.coef_) > 1e-8).sum(0)
cand = [i for i in range(len(alphas)) if 8 <= nact[i] <= 30]; kf = KFold(5, shuffle=True, random_state=SEED)
rows = []
for i in cand:
    a = float(alphas[i]); cvs = []
    for tri, tei in kf.split(Xz):
        try:
            mc = CoxnetSurvivalAnalysis(l1_ratio=0.9, alphas=[a], max_iter=100000).fit(Xz[tri], ytr[tri])
            cvs.append(concordance_index(ttr[tei], -mc.predict(Xz[tei]), etr[tei]))
        except Exception: cvs.append(np.nan)
    rows.append((a, int(nact[i]), float(np.nanmean(cvs))))
sw = pd.DataFrame(rows, columns=["alpha", "n_active", "cv_C"]).sort_values("cv_C", ascending=False)
print("\n--- LASSO alpha sweep (5-fold train CV-C) ---"); print(sw.head(6).to_string(index=False))
a_best = float(sw.iloc[0].alpha)
final = CoxnetSurvivalAnalysis(l1_ratio=0.9, alphas=[a_best], max_iter=100000).fit(Xz, ytr)
coef = pd.Series(final.coef_[:, 0], index=keep); relaxed_panel = list(coef[coef.abs() > 1e-8].index)
print(f"\nRELAXED-CV panel (n={len(relaxed_panel)}): {', '.join(relaxed_panel)}")
pd.DataFrame({"gene": relaxed_panel, "coef": coef[relaxed_panel].values,
             "eff_pan": [round(float(eff_pan.get(g, np.nan)), 2) for g in relaxed_panel],
             "kegg_supported": [g in supported_set for g in relaxed_panel]}).to_csv(f"{D}/relaxed_cv_panel.tsv", sep="\t", index=False)

# ---- functional profile helpers ----
universe = set(x for x in pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t", usecols=["gene_name"]).gene_name.astype(str) if x and x != "nan")
cg_u = cancer_genes & universe
def dep_frac(genes):
    per = crispr[[g for g in genes if g in crispr.columns]].mean(0).dropna()
    return round(float((per < -0.5).mean()), 3), (len(per))
def ora_support(genes):
    G = set(genes) & universe; M = len(universe); N = len(G); rows = []
    for name, gs in kegg.items():
        s = gs & universe; k = len(G & s)
        if k < 2: continue
        rows.append((name, hypergeom.sf(k - 1, M, len(s), N), G & s))
    enr = set()
    if rows:
        rows.sort(key=lambda x: x[1]); mm = len(rows)
        q = np.minimum.accumulate([r[1] * mm / (i + 1) for i, r in enumerate(rows)][::-1])[::-1].clip(0, 1)
        for (nm, p, ov), qq in zip(rows, q):
            if qq < 0.10: enr |= ov
    supported = set(genes) & (enr | cg_u | DRIVERS)
    return round(len(supported) / max(1, len(genes)), 3)

# ---- 5-fold TRAIN CV C-index (CGB-on-rank) ----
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
def train_cv_c(panel, nsplits=5):
    use = [g for g in panel if g in tx.index and tx.loc[g, TR].nunique() > 1]
    X = feats(tx, TR, use); cvs = []
    for tri, tei in KFold(nsplits, shuffle=True, random_state=SEED).split(X):
        y_tr = Surv.from_arrays(etr[tri].astype(bool), np.clip(ttr[tri], 1e-3, None))
        mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(X[tri], y_tr)
        cvs.append(concordance_index(ttr[tei], -mdl.predict(X[tei]), etr[tei]))
    return float(np.mean(cvs)), len(use)

# ---- external cohorts (context) ----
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
COHORTS = [("METABRIC", mbex, mbs, mt, me), ("SCAN-B", sex, sbs, st, se), ("GSE42568", *GSE["GSE42568"]), ("GSE20685", *GSE["GSE20685"])]
def ext_c(panel):
    use = [g for g in panel if g in tx.index and tx.loc[g, TR].nunique() > 1]
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, use), ytr)
    return round(float(np.mean([concordance_index(t, -mdl.predict(feats(ex, samp, use)), e) for _, ex, samp, t, e in COHORTS])), 3)

strict = pd.read_csv(f"{D}/supported_enriched_panel.tsv", sep="\t").gene.tolist()
ours20 = json.load(open(f"{D}/featsel_panels.json"))["ours-20"]
PANELS = {"strict supported+enriched": strict, "relaxed-CV (this)": relaxed_panel, "ours-20": ours20}
print("\n=== panels: 5-fold TRAIN CV-C  |  DepMap frac_dep  |  KEGG support  |  external C ===")
res = []
for name, pan in PANELS.items():
    cvc, nu = train_cv_c(pan); fd, _ = dep_frac(pan); sup = ora_support(pan); ec = ext_c(pan)
    res.append(dict(panel=name, n_genes=nu, train_CV_C=round(cvc, 3), frac_dep=fd, kegg_support=sup, external_C=ec))
    print(f"  {name:<26} n={nu:<3} trainCV_C={cvc:.3f}  frac_dep={fd:<5} support={sup:<5} extC={ec}")
out = pd.DataFrame(res); out.to_csv(f"{D}/relaxed_cv_benchmark.tsv", sep="\t", index=False)
print("\n" + out.to_string(index=False))
print("\nsaved -> relaxed_cv_panel.tsv, relaxed_cv_benchmark.tsv")
