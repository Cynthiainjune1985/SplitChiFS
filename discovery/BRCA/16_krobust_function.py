"""STEP 16 -- is the k-ROBUST panel more functionally connected than flat ours-20?

Compares gene sets on DepMap + KEGG:
  * ours-20        -- the deployed LASSO-distilled panel (featsel_panels.json)
  * k-robust-12    -- genes in the cross-4-split overlap at ANY order k=2..5
                      (fair gene-ranked metric, T=24 pooled), from kway_overlap.tsv
  * k-robust-core  -- the subset reproducing at >=2 interaction orders
  * soft-union     -- the 02 discovery soft union (context)

Metrics per panel:
  DepMap  : mapped, mean Chronos effect (pan + breast), frac dependency (<-0.5).
  Co-dep-to-drivers (guilt-by-association): for each panel gene, the max |Pearson|
            of its pan-cancer CRISPR gene-effect profile against a curated BRCA
            driver set. Panel score = mean over mapped genes. Calibrated with a
            random-same-size-panel null (empirical p). This asks: even if a gene
            isn't itself a dependency, is it functionally COUPLED to driver biology?
  KEGG    : ORA biological-support (fraction of genes in an enriched / cancer-
            pathway / driver set), reusing 14's method + driver membership.
Outputs: krobust_function.tsv (per panel), krobust_codep_genes.tsv (per gene).
"""
import os, json, warnings, itertools
import numpy as np, pandas as pd
from scipy.stats import hypergeom
warnings.filterwarnings("ignore")
DIR = os.path.dirname(os.path.abspath(__file__))
DM = "/UPSTREAM/fs/depmap"
GMT = "/UPSTREAM/MS/biomarkerRep/DrugAnchored/pathway/kegg_hsa.gmt"
DRIVERS = {"TP53","PIK3CA","GATA3","MAP3K1","CDH1","PTEN","ERBB2","ESR1","MYC","CCND1","RB1",
           "BRCA1","BRCA2","AKT1","FOXA1","MAP2K4","NCOR1","KMT2C","ARID1A","NF1","RUNX1",
           "CBFB","TBX3","PIK3R1","CDKN1B","MKI67","AURKA","PGR","BCL2"}
CANCER_KEGG = ("hsa05200","hsa05202","hsa04010","hsa04151","hsa04115","hsa04110","hsa04310",
               "hsa04350","hsa04520","hsa04068","hsa04210","hsa05224")
N_NULL = 2000
SEED = 42

# ---- build panels ----
PAN = json.load(open(f"{DIR}/featsel_panels.json"))
ours20 = list(dict.fromkeys(PAN["ours-20"]))

d = pd.read_csv(f"{DIR}/kway_overlap.tsv", sep="\t")
strip = lambda s: [g.replace("EXP_", "") for g in str(s).split(",") if g and g != "nan"]
from collections import Counter
cnt = Counter()
for k in (2, 3, 4, 5):
    row = d[(d.k == k) & (d.topT_genes == 24)].iloc[0]
    cnt.update(strip(row.overlap_genes))
krobust12 = sorted(cnt)
krobust_core = sorted(g for g, n in cnt.items() if n >= 2)

# soft union from 02 (optional context)
soft = []
sl = f"{DIR}/.signature_lists.py"
if os.path.exists(sl):
    ns = {}; exec(open(sl).read(), ns); soft = ns.get("SOFT_UNION", [])

PANELS = {"ours-20": ours20, "k-robust-12": krobust12, "k-robust-core": krobust_core,
          "soft-union": soft}
print({k: len(v) for k, v in PANELS.items()})
print("k-robust-12  :", ", ".join(krobust12))
print("k-robust-core:", ", ".join(krobust_core))

panel_genes = set(g for v in PANELS.values() for g in v)

# ---- load CRISPR: panel + drivers + a random background (for a legit null) ----
hdr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0); idx = hdr.columns[0]
col_of = {c.split(" (")[0]: c for c in hdr.columns[1:]}
_rng0 = np.random.default_rng(SEED)
all_symbols = list(col_of.keys())
need = (panel_genes | DRIVERS) & set(all_symbols)
bg = set(_rng0.choice([g for g in all_symbols if g not in need], size=min(3000, len(all_symbols)), replace=False))
load = sorted(need | bg)
cols = [idx] + [col_of[g] for g in load]
crispr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", usecols=cols, index_col=idx)
crispr.columns = [c.split(" (")[0] for c in crispr.columns]
m = pd.read_csv(f"{DM}/Model.csv"); mid = [c for c in m.columns if c in ("ModelID", "depmap_id")][0]
m = m.set_index(mid); breast = m.index[m["OncotreeLineage"] == "Breast"]
measured = set(crispr.columns)
drivers_measured = [g for g in DRIVERS if g in measured]
print(f"CRISPR: {len(measured)} genes loaded ({len(need)} needed + background) | drivers={len(drivers_measured)} | breast lines={crispr.reindex(breast).dropna(how='all').shape[0]}")

# ---- vectorised co-dependency: per-gene max |corr| to any driver (pan-cancer) ----
X = crispr.dropna(how="all")
Xf = X.fillna(X.mean())                                    # mean-impute unscreened lines
Z = (Xf - Xf.mean()) / Xf.std().replace(0, np.nan)         # z-score columns
Zv = Z.values; nline = Zv.shape[0]
gcol = {g: i for i, g in enumerate(Z.columns)}
dr_idx = [gcol[g] for g in drivers_measured]
Zdr = Zv[:, dr_idx]                                        # lines x drivers
corr_all = (Zv.T @ Zdr) / nline                            # genes x drivers  (Pearson, standardized)
# zero-out self-correlation where a gene IS a driver
for g in drivers_measured:
    corr_all[gcol[g], drivers_measured.index(g)] = 0.0
maxcorr = np.nanmax(np.abs(corr_all), axis=1)              # per gene: max |corr| to any driver
GENE_CD = {g: float(maxcorr[gcol[g]]) for g in Z.columns}

def codep_to_drivers(genes):
    per = [(g, None, round(GENE_CD[g], 3)) for g in genes if g in GENE_CD and g not in DRIVERS]
    # attach the best driver partner name
    per2 = []
    for g, _, r in per:
        j = int(np.nanargmax(np.abs(corr_all[gcol[g]])))
        per2.append((g, drivers_measured[j], r))
    if not per2: return np.nan, []
    return float(np.mean([p[2] for p in per2])), per2

def dep_summary(genes, ids):
    ce = crispr.reindex(ids)[[g for g in genes if g in measured]]
    per = ce.mean(0).dropna()
    return (len(per), round(float(per.mean()), 3) if len(per) else np.nan,
            round(float((per < -0.5).mean()), 3) if len(per) else np.nan)

# ---- KEGG ORA (reuse 14) ----
def load_kegg():
    s = {}
    for ln in open(GMT):
        c = ln.rstrip("\n").split("\t"); s[c[0]] = set(g for g in c[2:] if g and g != "NA")
    return s
sets = load_kegg()
tx = pd.read_csv(f"{DIR}/blca_log2tpm.tsv", sep="\t", usecols=["gene_name"])
universe = set(x for x in tx.gene_name.astype(str) if x and x != "nan")
cancer_sets = [gs for nm, gs in sets.items() if nm.split("_")[0] in CANCER_KEGG]
cancer_genes = (set().union(*cancer_sets) if cancer_sets else set()) & universe
def kegg_support(genes):
    G = set(genes) & universe; M = len(universe); N = len(G)
    if N == 0: return 0.0, 0, ""
    rows = []
    for name, gs in sets.items():
        s = gs & universe; k = len(G & s)
        if k < 2: continue
        rows.append((name, hypergeom.sf(k - 1, M, len(s), N), G & s))
    enr = set()
    if rows:
        rows.sort(key=lambda r: r[1]); mm = len(rows)
        q = np.minimum.accumulate([r[1] * mm / (i + 1) for i, r in enumerate(rows)][::-1])[::-1].clip(0, 1)
        for (name, p, ov), qq in zip(rows, q):
            if qq < 0.10: enr |= ov
    drv = set(genes) & DRIVERS
    supported = set(genes) & (enr | cancer_genes | DRIVERS)
    return round(len(supported) / max(1, len(genes)), 3), len(drv), ",".join(sorted(drv))

# ---- null for co-dep-to-drivers (vectorised over precomputed per-gene scores) ----
rng = np.random.default_rng(SEED)
pool = np.array([g for g in measured if g not in DRIVERS])
pool_scores = np.array([GENE_CD[g] for g in pool])
def null_codep(size):
    if size <= 0: return np.array([])
    idxs = np.array([rng.choice(len(pool), size=size, replace=False) for _ in range(N_NULL)])
    return pool_scores[idxs].mean(axis=1)

rows = []; gene_rows = []
for name, genes in PANELS.items():
    if not genes: continue
    mp, me_pan, fd_pan = dep_summary(genes, crispr.index)
    _, me_br, fd_br = dep_summary(genes, breast)
    cd, per = codep_to_drivers(genes)
    nsize = len([g for g in genes if g in measured and g not in DRIVERS])
    null = null_codep(nsize) if nsize else np.array([])
    p_cd = float((null >= cd).mean()) if (len(null) and not np.isnan(cd)) else np.nan
    ks, ndrv, drv = kegg_support(genes)
    rows.append(dict(panel=name, n=len(genes), mapped=mp,
                     mean_effect_pan=me_pan, frac_dep_pan=fd_pan, frac_dep_breast=fd_br,
                     codep_to_drivers=round(cd, 3) if not np.isnan(cd) else np.nan,
                     codep_null_mean=round(float(null.mean()), 3) if len(null) else np.nan,
                     codep_p=round(p_cd, 4) if not np.isnan(p_cd) else np.nan,
                     kegg_support=ks, drivers=drv))
    for g, part, r in sorted(per, key=lambda x: -x[2]):
        gene_rows.append(dict(panel=name, gene=g, top_driver_partner=part, abs_corr=r))

T = pd.DataFrame(rows)
T.to_csv(f"{DIR}/krobust_function.tsv", sep="\t", index=False)
pd.DataFrame(gene_rows).to_csv(f"{DIR}/krobust_codep_genes.tsv", sep="\t", index=False)
pd.set_option("display.width", 240)
print("\n=== functional connectivity: k-robust vs flat ours-20 ===")
print(T.to_string(index=False))
print("\ncodep_to_drivers = mean over panel genes of max|corr| of CRISPR profile to any BRCA driver")
print("codep_p = fraction of random same-size panels with >= that score (empirical, lower = more coupled than chance)")
print("\nsaved -> krobust_function.tsv, krobust_codep_genes.tsv")
