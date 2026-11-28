"""STEP 26 -- a gene panel that scores HIGH on BOTH DepMap dependency and KEGG
enrichment, drawn from the 18 enriched Hallmark pathways (step 21).

Idea: the 18 Hallmark pathways (G2-M, Myc, DNA-repair, mTORC1, p53, glycolysis...)
contain the proliferation/essential/driver genes that light up DepMap + KEGG. So
select, from the union of those 18 pathways' genes, the ~20 that are simultaneously
(a) CRISPR dependencies (pan mean effect < -0.5) and (b) KEGG-cancer-pathway or
driver members. Then characterise (DepMap frac_dep, KEGG support) and validate C.
Output: supported_enriched_panel.tsv, supported_enriched_benchmark.tsv
"""
import os, gzip, json, warnings
import numpy as np, pandas as pd
from scipy.stats import hypergeom
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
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
np.random.seed(SEED)

def load_gmt(f):
    s = {}
    for ln in open(f):
        c = ln.rstrip("\n").split("\t"); s[c[0]] = set(g for g in c[2:] if g and g != "NA")
    return s
hall = load_gmt(HALL); kegg = load_gmt(KEGG)
uni = sorted(set().union(*[hall[p] for p in SEL_PATHS]))          # ~2330 genes from the 18 pathways
cancer_sets = [gs for nm, gs in kegg.items() if nm.split("_")[0] in CANCER_KEGG]
cancer_genes = set().union(*cancer_sets) if cancer_sets else set()
supported_set = cancer_genes | DRIVERS                            # "KEGG-cancer or driver"

# ---- CRISPR mean effect for the union genes ----
hdr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0); idx = hdr.columns[0]
col_of = {c.split(" (")[0]: c for c in hdr.columns[1:]}
need = [g for g in uni if g in col_of]
crispr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", usecols=[idx] + [col_of[g] for g in need], index_col=idx)
crispr.columns = [c.split(" (")[0] for c in crispr.columns]
m = pd.read_csv(f"{DM}/Model.csv"); mid = [c for c in m.columns if c in ("ModelID", "depmap_id")][0]; m = m.set_index(mid)
breast = m.index[m["OncotreeLineage"] == "Breast"]
eff_pan = crispr.mean(0); eff_br = crispr.reindex(breast).mean(0)

# ---- score & select: dependency AND KEGG-cancer/driver ----
info = pd.DataFrame({"gene": need, "eff_pan": eff_pan.reindex(need).values, "eff_breast": eff_br.reindex(need).values})
info["dependency"] = info.eff_pan < -0.5
info["kegg_supported"] = info.gene.isin(supported_set)
tier1 = info[info.dependency & info.kegg_supported].sort_values("eff_pan")        # both: strongest dependency first
tier2 = info[info.dependency & ~info.kegg_supported].sort_values("eff_pan")       # dependency only
panel_df = pd.concat([tier1, tier2]).head(20)
panel = panel_df.gene.tolist()
print(f"18-pathway universe genes={len(uni)} (CRISPR-mapped {len(need)})")
print(f"  dependency & KEGG-supported (tier1): {len(tier1)} | dependency only (tier2): {len(tier2)}")
print(f"\nSUPPORTED+ENRICHED panel (n={len(panel)}):")
for _, r in panel_df.iterrows():
    tag = "dep+KEGG" if r.kegg_supported else "dep"
    print(f"  {r.gene:<10} eff_pan={r.eff_pan:+.2f}  [{tag}]")
panel_df.to_csv(f"{D}/supported_enriched_panel.tsv", sep="\t", index=False)

# ---- characterise: DepMap frac_dep + KEGG support (same as 25) ----
def dep_frac(genes, ids):
    per = crispr.reindex(ids)[[g for g in genes if g in crispr.columns]].mean(0).dropna()
    return round(float((per < -0.5).mean()), 3), round(float(per.mean()), 3)
universe = set(x for x in pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t", usecols=["gene_name"]).gene_name.astype(str) if x and x != "nan")
cg_u = cancer_genes & universe
def ora_support(genes):
    G = set(genes) & universe; M = len(universe); N = len(G)
    rows = []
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
        nenr = int((q < 0.10).sum())
    else: nenr = 0
    supported = set(genes) & (enr | cg_u | DRIVERS)
    return round(len(supported) / max(1, len(genes)), 3), nenr

fd_pan, me_pan = dep_frac(panel, crispr.index); fd_br, _ = dep_frac(panel, breast)
sup, nenr = ora_support(panel)
ndrv = len(set(panel) & DRIVERS)
print(f"\n=== functional profile of the panel ===")
print(f"  DepMap frac_dep (pan)={fd_pan}  (breast)={fd_br}  mean_effect={me_pan}")
print(f"  KEGG biological_support={sup}  n_enriched={nenr}  drivers={ndrv} ({','.join(sorted(set(panel)&DRIVERS))})")

# ---- validate prognostic C vs ours-20, Oncotype, PAM50 ----
clin = pd.read_csv(f"{D}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{D}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"].case_submitter_id if s in clin.index]
ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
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
def run_panel(pan):
    use = [g for g in pan if g in tx.index and tx.loc[g, TR].nunique() > 1]
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, use), ytr)
    return {name: round(concordance_index(t, -mdl.predict(feats(ex, samp, use)), e), 3) for name, ex, samp, t, e in COHORTS}, len(use)
PAN = json.load(open(f"{D}/featsel_panels.json"))
CAND = {"supported+enriched": panel, "ours-20": PAN["ours-20"], "Oncotype-16": PAN.get("Oncotype-16", []), "PAM50": PAN.get("PAM50", [])}
print("\n=== prognostic validation (external cohorts, C-index) ===")
rows = []
for name, pan in CAND.items():
    if not pan: continue
    res, nu = run_panel(pan); ext = [res[c] for c in ["METABRIC", "SCAN-B", "GSE42568", "GSE20685"]]
    fdp, _ = dep_frac(pan, crispr.index) if all(g in col_of for g in pan[:1]) else (np.nan, np.nan)
    rows.append(dict(panel=name, n_genes=nu, mean_ext_C=round(float(np.mean(ext)), 3), **res))
    print(f"  {name:<20} genes={nu:<3} mean_ext_C={np.mean(ext):.3f}")
out = pd.DataFrame(rows)[["panel", "n_genes", "mean_ext_C", "TCGA-unseen", "METABRIC", "SCAN-B", "GSE42568", "GSE20685"]]
out.to_csv(f"{D}/supported_enriched_benchmark.tsv", sep="\t", index=False)
print("\n" + out.to_string(index=False))
print(f"\nPANEL functional: DepMap frac_dep={fd_pan}  KEGG support={sup}  drivers={ndrv}")
print("saved -> supported_enriched_panel.tsv, supported_enriched_benchmark.tsv")
