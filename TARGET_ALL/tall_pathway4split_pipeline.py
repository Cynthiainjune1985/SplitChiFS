"""TARGET-ALL-P2 (pediatric B-ALL) data-driven pathway->gene 4-split pipeline -- reproducible.

The B-ALL analogue of Rep/LGG/tall_pathway4split_pipeline.py. Two-stage 4-split epistatic chi2:
Hallmark PATHWAY scan -> selected pathways -> gene scan on their genes -> panel,
then external validation. Everything regenerated here (pathways NOT hardcoded),
seed 42. Whatever gene(s) survive the B-ALL data are reported (not assumed).

  STAGE A -- Hallmark pathway 4-split (activity = mean-z of member genes, z on TRAIN;
    tertile; 60-mo landmark + A/B/C/D discovery folds from sample_assignments;
    1-way chi2 df=2 top-35%/fold + 2-way epistatic df=8 top-5% pairs/fold, intersect
    all 4 folds, soft P<0.05) -> SELECTED PATHWAYS.
  STAGE B -- gene 4-split on the union of those pathways' measured genes (no filter;
    1-way top-400/fold + 2-way top-300 pairs/fold, intersect 4 folds, soft P<0.05) -> PANEL.
  STAGE C -- DepMap frac_dep + KEGG(B-lymphoid) support; deploy CGB-on-rank (n=300, lr=0.1)
    on TRAIN, OS C-index on the locked UNSEEN 20% and the MP2PRT-ALL external cohort.

Cohort note: this is B-ALL ONLY (lineage inferred from markers -- see Rep/ALL/00b_lineage.py).
The 60-mo landmark matches Rep/ALL; LGG used 36-mo.

Inputs (provided in this folder): tall_log2tpm.tsv, sample_assignments.tsv,
tall_clinical.tsv, split_ids.tsv, external/mp2prt/.
Gene sets: MSigDB-Hallmark (repo copy) + KEGG (biomarkerRep). DepMap: xiao/depmap.
Outputs: tall_pathway4split_panel{N}.tsv, tall_pathway4split_report{N}.txt (N=panel size).
Env: python
"""
import os, warnings
import numpy as np, pandas as pd
from scipy.stats import chi2 as chi2dist, hypergeom
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
warnings.filterwarnings("ignore")

D = os.path.dirname(os.path.abspath(__file__)); SEED = 42
_LOCAL_HALL = f"{D}/hallmark_msigdb2020.gmt"              # repo copy (robust to gseapy-cache clearing)
HALL = _LOCAL_HALL if os.path.exists(_LOCAL_HALL) else "/home/ubuntu/.cache/gseapy/Enrichr.MSigDB_Hallmark_2020.gmt"
KEGG = "/UPSTREAM/MS/biomarkerRep/DrugAnchored/pathway/kegg_hsa.gmt"
DM = "/UPSTREAM/fs/depmap"
CANCER_KEGG = ("hsa05200","hsa05202","hsa04010","hsa04151","hsa04115","hsa04110","hsa04068","hsa04210",
               "hsa04630","hsa04640","hsa04662","hsa04064")  # +JAK-STAT / haematopoietic lineage / BCR / NF-kB
DRIVERS = {"IKZF1","PAX5","EBF1","CDKN2A","CDKN2B","ETV6","RUNX1","TP53","CRLF2","JAK1","JAK2","JAK3",
           "IL7R","FLT3","NRAS","KRAS","PTPN11","CREBBP","NT5C2","TCF3","PBX1","KMT2A","ABL1","BCR",
           "ZNF384","DUX4","MEF2D","SH2B3","BTG1","RAG1","RAG2","VPREB1","MYC","NOTCH1","EPOR","TSLP"}
MIN_GENES_PW = 10; SOFT_P = 0.05
PW_K1_FRAC = 0.35; PW_K2_FRAC = 0.05
GENE_K1 = 400; GENE_K2 = 300
MAX_PANEL = int(os.environ.get("TALL_MAXPANEL", "20"))   # cap the gene panel; keep the N most significant if more pass soft-P
TAG = "" if MAX_PANEL == 20 else f"_{MAX_PANEL}"          # size-tagged outputs when not the default 20
EXTERNAL = ["MP2PRT-ALL"]
np.random.seed(SEED)
report = []
def log(s): print(s); report.append(s)

def load_gmt(f):
    s = {}
    for ln in open(f):
        c = ln.rstrip("\n").split("\t"); s[c[0]] = set(g for g in c[2:] if g and g != "NA")
    return s
hall = load_gmt(HALL); kegg = load_gmt(KEGG)

# ---------- shared: folds, phenotype, train expression ----------
sa = pd.read_csv(f"{D}/sample_assignments.tsv", sep="\t").set_index("case")
train_ids = sa.index[sa.split == "train"].tolist()
lm = sa[sa.discovery_fold.isin(list("ABCD"))]
lm_ids = lm.index.tolist(); y = (lm.landmark_label == "poor").astype(int).values; fold = lm.discovery_fold.values
full = pd.read_csv(f"{D}/tall_log2tpm.tsv", sep="\t", usecols=["gene_name"] + train_ids)
full = full.dropna(subset=["gene_name"]).groupby("gene_name").mean(numeric_only=True)
measured = set(full.index)
mu = full.mean(1); sd = full.std(1).replace(0, np.nan)
Z = full.sub(mu, axis=0).div(sd, axis=0)
quarters = {q: np.where(fold == q)[0] for q in "ABCD"}
log(f"train={len(train_ids)}  landmark-discovery={len(lm_ids)}  poor={int(y.sum())} good={int((y==0).sum())}  folds={[int((fold==q).sum()) for q in 'ABCD']}")

def tertile_row(v):
    r = pd.Series(v).rank(method="first"); return pd.qcut(r, 3, labels=[0, 1, 2]).astype(int).values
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
def four_split_select(F, names, k1, k2, max_panel=None):
    Nf = F.shape[0]; pval = {}
    s1 = {q: set(np.argsort(-chi2_1way(F[:, quarters[q]], y[quarters[q]]))[:k1].tolist()) for q in "ABCD"}
    ov1 = sorted(set.intersection(*s1.values())); cf1 = chi2_1way(F, y); p1 = chi2dist.sf(cf1[ov1], df=2)
    soft1 = []
    for i in range(len(ov1)):
        if p1[i] < SOFT_P:
            g = names[ov1[i]]; soft1.append(g); pval[g] = min(pval.get(g, 1.0), float(p1[i]))
    iu, ju = np.triu_indices(Nf, 1); allpairs = np.column_stack([iu, ju]).astype(np.int32)
    s2 = {q: set(allpairs[np.argsort(-chi2_2way(allpairs, F[:, quarters[q]], y[quarters[q]]))[:k2]].ravel().tolist()) for q in "ABCD"}
    ov2 = sorted(set.intersection(*s2.values()))
    surv = np.array([pr for pr in allpairs if pr[0] in ov2 and pr[1] in ov2], dtype=np.int32)
    soft2 = []
    if len(surv):
        cf2 = chi2_2way(surv, F, y); p2 = chi2dist.sf(cf2, df=8)
        for kk in np.where(p2 < SOFT_P)[0]:
            for g in (names[surv[kk][0]], names[surv[kk][1]]):
                soft2.append(g); pval[g] = min(pval.get(g, 1.0), float(p2[kk]))
    soft2 = sorted(set(soft2))
    panel = sorted(set(soft1) | set(soft2)); eff_cut = SOFT_P
    if max_panel and len(panel) > max_panel:                 # uplift the cutoff: keep the most significant
        ranked = sorted(panel, key=lambda g: pval[g])
        eff_cut = pval[ranked[max_panel - 1]]; panel = sorted(ranked[:max_panel])
    return panel, soft1, soft2, eff_cut

# ================= STAGE A: Hallmark pathway 4-split =================
act = {}
for name, genes in hall.items():
    mem = [g for g in genes if g in measured]
    if len(mem) >= MIN_GENES_PW: act[name] = Z.loc[mem].mean(0)
PW = pd.DataFrame(act).T
Fpw = np.vstack([tertile_row(PW.loc[p, lm_ids].values) for p in PW.index]).astype(np.int8)
pnames = np.array(PW.index); Np = Fpw.shape[0]
K1 = max(6, int(PW_K1_FRAC * Np)); K2 = max(30, int(PW_K2_FRAC * (Np * (Np - 1) // 2)))
sel_paths, ps1, ps2, _ = four_split_select(Fpw, pnames, K1, K2)
log(f"\nSTAGE A  Hallmark pathways scanned={Np}  1-way soft={len(ps1)}  2-way soft={len(ps2)}  ->  SELECTED PATHWAYS={len(sel_paths)}")
for p in sel_paths: log(f"    {p}")

# ================= STAGE B: gene 4-split on those pathways' genes =================
pool = sorted(set().union(*[hall[p] & measured for p in sel_paths])) if sel_paths else []
Fg = np.vstack([tertile_row(full.loc[g, train_ids].values) for g in pool])[:, [train_ids.index(s) for s in lm_ids]].astype(np.int8)
gnames = np.array(pool)
panel, gs1, gs2, eff_cut = four_split_select(Fg, gnames, GENE_K1, GENE_K2, max_panel=MAX_PANEL)
log(f"\nSTAGE B  pool genes={len(pool)}  1-way soft={len(gs1)}  2-way soft={len(gs2)}  (soft-union {len(set(gs1)|set(gs2))})  ->  PANEL n={len(panel)} (eff soft-P cutoff={eff_cut:.2e}): {', '.join(panel)}")
pd.Series(panel, name="gene").to_csv(f"{D}/tall_pathway4split_panel{MAX_PANEL}.tsv", index=False)

# ================= STAGE C: functional + external validation =================
universe = measured
cancer_genes = set().union(*[gs for nm, gs in kegg.items() if nm.split("_")[0] in CANCER_KEGG]) & universe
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
    return round(len(set(genes) & (enr | cancer_genes | DRIVERS)) / max(1, len(genes)), 3)
hdr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0); idxc = hdr.columns[0]
col_of = {c.split(" (")[0]: c for c in hdr.columns[1:]}
mp = [g for g in panel if g in col_of]
if mp:
    cr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", usecols=[idxc] + [col_of[g] for g in mp], index_col=idxc); cr.columns = mp
    eff = cr.mean(0); fd = round(float((eff < -0.5).mean()), 3); me = round(float(eff.mean()), 3)
else:
    fd, me = np.nan, np.nan
log(f"\nSTAGE C  functional: mapped={len(mp)}/{len(panel)}  mean_effect={me}  frac_dep={fd}  KEGG(B-lymphoid)_support={ora_support(panel) if panel else np.nan}")

# external cohorts (OS endpoint, uniform format)
def rank_vec(v):
    v = np.asarray(v, float); out = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return out
    out[k] = (pd.Series(v[k]).rank(method="average").values - 1.0) / (k.sum() - 1.0); return out
def feats(E, s, g):
    av = set(E.index)
    return np.column_stack([rank_vec(pd.to_numeric(E.loc[x, s], errors="coerce").astype(float).values) if x in av else np.full(len(s), 0.5) for x in g])
clin = pd.read_csv(f"{D}/tall_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{D}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"].case if s in clin.index]
tx = pd.read_csv(f"{D}/tall_log2tpm.tsv", sep="\t"); tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
tx = tx[[c for c in tx.columns if c in clin.index]]
ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
COHORTS = [("TARGET-unseen", tx, UN, clin.loc[UN, "time"].values, clin.loc[UN, "event"].astype(int).values)]
# MP2PRT-ALL: same GDC STAR pipeline, so no cross-platform probe mapping is needed.
# The shipped matrix is a gene subset (top-1000 train-variance u published signatures);
# the full matrix is regenerated by Rep/ALL/00_download.sh + 00a_assemble.py.
import json
MP = f"{D}/external/mp2prt"
_full = f"{MP}/expr_tpm_log2.tsv"
if os.path.exists(_full):
    ge = pd.read_csv(_full, sep="\t", index_col=0); ge.index = ge.pop("gene_name").values
else:
    ge = pd.read_csv(f"{MP}/expr_bench_log2.tsv", sep="\t", index_col=0)
_f2c = json.load(open(f"{MP}/file2case.json"))
ge.columns = [_f2c.get(c, c) for c in ge.columns]
ge = ge.loc[:, ~ge.columns.duplicated(keep="first")]; ge = ge[~ge.index.duplicated(keep="first")]
_cl = pd.read_csv(f"{MP}/clinical.tsv", sep="\t")
_cl = _cl[_cl["os_mo"].notna() & (_cl["os_mo"] > 0)]
_cl = _cl[_cl["dx"].astype(str).str.contains("precursor B|B ALL|B-cell", case=False, na=False)]
_cl = _cl.rename(columns={"os_mo": "time"})[["case", "time", "event"]].drop_duplicates("case").set_index("case")
ss = [x for x in _cl.index if x in ge.columns]
COHORTS.append(("MP2PRT-ALL", ge, ss, _cl.loc[ss, "time"].values, _cl.loc[ss, "event"].astype(int).values))
log(f"external MP2PRT-ALL: n={len(ss)} events={int(_cl.loc[ss,'event'].sum())}")
use = [g for g in panel if g in tx.index and tx.loc[g, TR].nunique() > 1]
if use:
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx, TR, use), ytr)
    percoh = {name: round(concordance_index(np.asarray(t, float), -mdl.predict(feats(ex, samp, use)), np.asarray(e, int)), 3) for name, ex, samp, t, e in COHORTS}
    ext = [percoh[c] for c in EXTERNAL]
    log(f"\nSTAGE C  external C-index per cohort: {percoh}")
    log(f"STAGE C  external cohort mean = {round(float(np.mean(ext)), 3)}")
else:
    log("\nSTAGE C  panel empty or not measured on train -> no validation")

open(f"{D}/tall_pathway4split_report{MAX_PANEL}.txt", "w").write("\n".join(report) + "\n")
log(f"\nsaved -> tall_pathway4split_panel{MAX_PANEL}.tsv, tall_pathway4split_report{MAX_PANEL}.txt")
