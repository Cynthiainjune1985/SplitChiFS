"""STEP 28 -- select a KEGG-supported prognostic panel by 4-SPLIT EPISTATIC chi2
(reproducibility across the 4 folds) instead of LASSO train-CV.

Same RELAXED pool as 27 (18-Hallmark-pathway genes that are a moderate dependency
OR KEGG-cancer/driver). 27 selected by LASSO+5-fold train-CV -> train 0.614 but
external only 0.559 (overfit). Hypothesis: the 4-split intersection (a feature must
be top-ranked in ALL 4 independent quarters) is a transfer filter, so it should
close the train->external gap. Select 1-way (df=2) + 2-way epistatic (df=8),
soft P<0.05 -> panel. Report train-CV-C, external C, DepMap frac_dep, KEGG support.
Output: axis4split_panel.tsv, axis4split_benchmark.tsv
"""
import os, gzip, json, itertools, warnings
import numpy as np, pandas as pd
from scipy.stats import chi2 as chi2dist, hypergeom
from lifelines.utils import concordance_index
from sksurv.util import Surv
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
DEP_RELAX = -0.3; SOFT_P = 0.05; TOPK_1WAY = 400; TOPK_2WAY = 300
np.random.seed(SEED)

def load_gmt(f):
    s = {}
    for ln in open(f):
        c = ln.rstrip("\n").split("\t"); s[c[0]] = set(g for g in c[2:] if g and g != "NA")
    return s
hall = load_gmt(HALL); kegg = load_gmt(KEGG)
uni18 = sorted(set().union(*[hall[p] for p in SEL_PATHS]))
cancer_genes = set().union(*[gs for nm, gs in kegg.items() if nm.split("_")[0] in CANCER_KEGG])
supported_set = cancer_genes | DRIVERS

# ---- folds / phenotype / train expression ----
sa = pd.read_csv(f"{D}/sample_assignments.tsv", sep="\t").set_index("case_submitter_id")
train_ids = sa.index[sa.split == "train"].tolist()
lm = sa[sa.discovery_fold.isin(list("ABCD"))]
lm_ids = lm.index.tolist(); y = (lm.landmark_label == "poor").astype(int).values; fold = lm.discovery_fold.values
clin = pd.read_csv(f"{D}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{D}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"].case_submitter_id if s in clin.index]
ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
full = pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t", usecols=["gene_name"] + train_ids)
full = full.dropna(subset=["gene_name"]).groupby("gene_name").mean(numeric_only=True)
measured = set(full.index)

# ---- AXIS-BALANCED pool: ER + proliferation + immune + EMT (guarantees ER axis) ----
AXIS = {
    "ER": ["Estrogen Response Early", "Estrogen Response Late"],
    "proliferation": ["G2-M Checkpoint", "Myc Targets V1", "E2F Targets"],
    "immune": ["Allograft Rejection", "Inflammatory Response", "Interferon Gamma Response"],
    "EMT": ["Epithelial Mesenchymal Transition"],
}
axis_of = {}
for ax, plist in AXIS.items():
    for p in plist:
        for g in hall.get(p, set()): axis_of.setdefault(g, ax)
uni_axis = sorted(set(axis_of) & measured)
hdr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0); idxc = hdr.columns[0]
col_of = {c.split(" (")[0]: c for c in hdr.columns[1:]}
need = [g for g in uni_axis if g in col_of]
crispr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", usecols=[idxc] + [col_of[g] for g in need], index_col=idxc)
crispr.columns = [c.split(" (")[0] for c in crispr.columns]
m = pd.read_csv(f"{DM}/Model.csv"); mid = [c for c in m.columns if c in ("ModelID", "depmap_id")][0]; m = m.set_index(mid)
breast = m.index[m["OncotreeLineage"] == "Breast"]; eff_pan = crispr.mean(0)
pool = uni_axis
print(f"AXIS-BALANCED pool = {len(pool)} genes | axis counts: " +
      str({ax: sum(1 for g in pool if axis_of.get(g) == ax) for ax in AXIS}))

# ---- tertile on train, take landmark cols ----
def tertile_row(v):
    r = pd.Series(v).rank(method="first"); return pd.qcut(r, 3, labels=[0, 1, 2]).astype(int).values
tert = pd.DataFrame({g: tertile_row(full.loc[g, train_ids].values) for g in pool}, index=train_ids).astype(np.int8)
F = tert.loc[lm_ids].values.T                                 # genes x 260
gnames = np.array(pool); Nf = F.shape[0]

def chi2_1way(Fm, yv):
    pcf = yv.mean(); eps = 1e-12; chi = np.zeros(Fm.shape[0])
    for k in range(3):
        Ik = (Fm == k); Ct = Ik.sum(1); Cc = (Ik * yv).sum(1); Cd = Ct - Cc
        Ec = Ct * pcf; Ed = Ct * (1 - pcf)
        chi += (Cc - Ec) ** 2 / (Ec + eps) + (Cd - Ed) ** 2 / (Ed + eps)
    return chi
def chi2_2way(pairs, Fm, yv):
    ys = yv.astype(bool); pcf = ys.mean(); eps = 1e-12; C = 9; out = np.empty(len(pairs))
    case = np.where(ys)[0]; ctrl = np.where(~ys)[0]; B = max(1, 2_000_000 // C)
    for s in range(0, len(pairs), B):
        Pb = pairs[s:s+B]; b = len(Pb)
        codes = Fm[Pb[:, 0]].astype(np.int64) + Fm[Pb[:, 1]].astype(np.int64) * 3
        offs = np.arange(b) * C
        def counts(rows):
            flat = (codes[:, rows] + offs[:, None]).ravel(); return np.bincount(flat, minlength=b*C).reshape(b, C).astype(float)
        cc = counts(case); cd = counts(ctrl); tot = cc + cd; Ec = tot*pcf; Ed = tot*(1-pcf)
        out[s:s+b] = np.where(tot > 0, (cc-Ec)**2/(Ec+eps)+(cd-Ed)**2/(Ed+eps), 0).sum(1)
    return out
quarters = {q: np.where(fold == q)[0] for q in "ABCD"}
s1 = {q: set(np.argsort(-chi2_1way(F[:, quarters[q]], y[quarters[q]]))[:TOPK_1WAY].tolist()) for q in "ABCD"}
ov1 = sorted(set.intersection(*s1.values())); cf1 = chi2_1way(F, y); p1 = chi2dist.sf(cf1[ov1], df=2)
soft1 = [gnames[ov1[i]] for i in range(len(ov1)) if p1[i] < SOFT_P]
allpairs = np.array(list(itertools.combinations(range(Nf), 2)), dtype=np.int32)
s2 = {q: set(allpairs[np.argsort(-chi2_2way(allpairs, F[:, quarters[q]], y[quarters[q]]))[:TOPK_2WAY]].ravel().tolist()) for q in "ABCD"}
ov2 = sorted(set.intersection(*s2.values()))
surv = np.array([pr for pr in allpairs if pr[0] in ov2 and pr[1] in ov2], dtype=np.int32)
soft2 = []
if len(surv):
    cf2 = chi2_2way(surv, F, y); p2 = chi2dist.sf(cf2, df=8)
    soft2 = sorted(set(g for k in np.where(p2 < SOFT_P)[0] for g in (gnames[surv[k][0]], gnames[surv[k][1]])))
panel = sorted(set(soft1) | set(soft2))
print(f"1-way soft={len(soft1)}  2-way soft genes={len(soft2)}  ->  AXIS-4SPLIT panel n={len(panel)}")
print("panel:", ", ".join(panel))
print("panel axes: " + str({ax: [g for g in panel if axis_of.get(g) == ax] for ax in AXIS}))
pd.Series(panel).to_csv(f"{D}/axis4split_panel.tsv", index=False, header=["gene"])

# ---- functional profile ----
universe = set(x for x in pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t", usecols=["gene_name"]).gene_name.astype(str) if x and x != "nan")
cg_u = cancer_genes & universe
def dep_frac(genes):
    per = crispr[[g for g in genes if g in crispr.columns]].mean(0).dropna()
    return round(float((per < -0.5).mean()), 3) if len(per) else np.nan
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
    return round(len(set(genes) & (enr | cg_u | DRIVERS)) / max(1, len(genes)), 3)

# ---- validation: external + train-CV ----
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
def train_cv_c(pan):
    use = [g for g in pan if g in tx.index and tx.loc[g, TR].nunique() > 1]
    X = feats(tx, TR, use); cvs = []
    for tri, tei in KFold(5, shuffle=True, random_state=SEED).split(X):
        yt = Surv.from_arrays(etr[tri].astype(bool), np.clip(ttr[tri], 1e-3, None))
        mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(X[tri], yt)
        cvs.append(concordance_index(ttr[tei], -mdl.predict(X[tei]), etr[tei]))
    return round(float(np.mean(cvs)), 3), len(use)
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
def ext_c(pan):
    use = [g for g in pan if g in tx.index and tx.loc[g, TR].nunique() > 1]
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, use), ytr)
    return round(float(np.mean([concordance_index(t, -mdl.predict(feats(ex, samp, use)), e) for _, ex, samp, t, e in COHORTS])), 3)

kegg4 = pd.read_csv(f"{D}/kegg4split_panel.tsv", sep="\t").gene.tolist()
PAN = json.load(open(f"{D}/featsel_panels.json"))
ours20 = PAN["ours-20"]; onco = PAN.get("Oncotype-16", [])
PANELS = {"axis-4split (this)": panel, "kegg-4split (28)": kegg4, "Oncotype-16": onco, "ours-20": ours20}
print("\n=== axis-balanced 4-split vs kegg-4split vs Oncotype vs ours-20 ===")
res = []
for name, pan in PANELS.items():
    cvc, nu = train_cv_c(pan); ec = ext_c(pan); fd = dep_frac(pan); sup = ora_support(pan)
    gap = round(cvc - ec, 3)
    res.append(dict(panel=name, n=nu, train_CV_C=cvc, external_C=ec, gap=gap, frac_dep=fd, kegg_support=sup))
    print(f"  {name:<22} n={nu:<3} trainCV={cvc}  extC={ec}  gap={gap}  frac_dep={fd}  support={sup}")
out = pd.DataFrame(res); out.to_csv(f"{D}/axis4split_benchmark.tsv", sep="\t", index=False)
print("\n" + out.to_string(index=False))
print("\nsaved -> axis4split_panel.tsv, axis4split_benchmark.tsv")
