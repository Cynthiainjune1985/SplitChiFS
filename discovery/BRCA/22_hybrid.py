"""STEP 22 -- HYBRID: 18 Hallmark pathway activity scores + ours-20 genes as joint
CGB features. Pathways give the interpretable backbone (proliferation/estrogen/
DNA-repair/immune); the genes add back ours-20's idiosyncratic signal. Compare vs
ours-20 (0.655) and hallmark-pathscore (0.624). ComponentwiseGB self-selects among
the combined features, so throwing both feature types in is safe.
"""
import os, gzip, warnings
import numpy as np, pandas as pd
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
warnings.filterwarnings("ignore")
D = os.path.dirname(os.path.abspath(__file__)); EXT = f"{D}/external_data"; SEED = 42
GMT = "/home/ubuntu/.cache/gseapy/Enrichr.MSigDB_Hallmark_2020.gmt"
np.random.seed(SEED)
# 18 Hallmark pathways selected by the 4-split pathway scan (step 21)
SEL_PATHS = ["Adipogenesis","Allograft Rejection","Apical Junction","Apical Surface","Bile Acid Metabolism",
             "Cholesterol Homeostasis","Coagulation","DNA Repair","Estrogen Response Late","G2-M Checkpoint",
             "Glycolysis","Myc Targets V1","Oxidative Phosphorylation","Reactive Oxygen Species Pathway",
             "Spermatogenesis","UV Response Up","mTORC1 Signaling","p53 Pathway"]
sets = {}
for ln in open(GMT):
    c = ln.rstrip("\n").split("\t"); sets[c[0]] = set(g for g in c[2:] if g and g != "NA")

# ---- train survival ----
clin = pd.read_csv(f"{D}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{D}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"].case_submitter_id if s in clin.index]
ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
ours20 = pd.read_csv(f"{D}/final_panel.tsv", sep="\t")
ours20_genes = ours20.gene.tolist()
top8 = ours20.reindex(ours20.coef.abs().sort_values(ascending=False).index).gene.head(8).tolist()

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
def gene_feats(ex, samples, pan):
    av = set(ex.index); cols = {}
    for g in pan:
        r = resolve(g, av)
        cols[g] = rank_vec(pd.to_numeric(ex.loc[r, samples], errors="coerce").astype(float).values) if r else np.full(len(samples), 0.5)
    return pd.DataFrame(cols, index=samples)
def path_feats(ex, samples, plist):
    exn = ex[samples].apply(pd.to_numeric, errors="coerce")
    zz = exn.sub(exn.mean(1), axis=0).div(exn.std(1).replace(0, np.nan), axis=0)
    cols = {}
    for p in plist:
        mem = [g for g in sets[p] if g in ex.index]
        cols["PW_" + p] = zz.loc[mem].mean(0).values if mem else np.full(len(samples), 0.0)
    return pd.DataFrame(cols, index=samples).fillna(0.0)
def build(ex, samples, genes, paths):
    parts = []
    if genes: parts.append(gene_feats(ex, samples, genes))
    if paths: parts.append(path_feats(ex, samples, paths))
    return pd.concat(parts, axis=1).values

tx = pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t"); tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx = tx[[c for c in tx.columns if c in clin.index]]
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
COHORTS = [("TCGA-unseen", tx, u, ut, ue), ("METABRIC", mbex, mbs, mt, me), ("SCAN-B", sex, sbs, st, se),
           ("GSE42568", *GSE["GSE42568"]), ("GSE20685", *GSE["GSE20685"])]

def run(genes, paths):
    g = [x for x in genes if x in tx.index and tx.loc[x, TR].nunique() > 1]
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(build(tx, TR, g, paths), ytr)
    return {name: round(concordance_index(t, -mdl.predict(build(ex, samp, g, paths)), e), 3) for name, ex, samp, t, e in COHORTS}

CONFIGS = {
    "ours-20 (genes only)":        (ours20_genes, []),
    "hallmark-pathscore (18)":     ([], SEL_PATHS),
    "HYBRID 18pw + ours-20":       (ours20_genes, SEL_PATHS),
    "HYBRID 18pw + ours-top8":     (top8, SEL_PATHS),
}
print("=== hybrid validation (external cohorts, C-index) ===")
rows = []
for name, (g, p) in CONFIGS.items():
    res = run(g, p); ext = [res[c] for c in ["METABRIC", "SCAN-B", "GSE42568", "GSE20685"]]
    rows.append(dict(panel=name, n_feat=len(g) + len(p), **res, mean_ext=round(float(np.mean(ext)), 3)))
    print(f"  {name:<28} feats={len(g)+len(p):<3} mean_ext_C={np.mean(ext):.3f}")
out = pd.DataFrame(rows)[["panel", "n_feat", "TCGA-unseen", "METABRIC", "SCAN-B", "GSE42568", "GSE20685", "mean_ext"]]
out.to_csv(f"{D}/hybrid_benchmark.tsv", sep="\t", index=False)
print("\n" + out.to_string(index=False))
print("\nsaved -> hybrid_benchmark.tsv")
