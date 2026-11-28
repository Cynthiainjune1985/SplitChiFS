"""ALL (TARGET B-ALL) data-driven pathway->gene 4-split pipeline (B-cell acute lymphoblastic leukaemia) -- reproducible.

LUSC analogue of Rep/LUAD / Rep/KIRC / Rep/DLBC / Rep/CESC pathway4split pipelines.
Two-stage 4-split epistatic chi2: Hallmark PATHWAY scan -> selected pathways -> gene scan on
their genes -> panel, then external validation. Pathways are re-derived here (NOT hardcoded),
seed 42. Whatever gene(s) survive the LUSC data are reported (not assumed).

  STAGE A -- Hallmark pathway 4-split. Activity = mean z-score of a pathway's measured genes
    (z fit on TRAIN only) -> tertile -> 36-mo landmark + four stratified quarters rebuilt with
    the SAME logic/seed as 02_4split_discovery.py (LUSC has no sample_assignments.tsv,
    so the folds are reconstructed from tall_train_matrix.tsv);
    1-way chi2 (df=2, top-35%/fold) + 2-way epistatic chi2 (df=8, top-5% pairs/fold),
    intersect all 4 folds, soft P<0.05.
  STAGE B -- gene 4-split on the union of the selected pathways' measured genes (no filter;
    1-way top-400/fold + 2-way top-300 pairs/fold, intersect 4 folds, soft P<0.05) -> PANEL.
    Cap ALL_MAXPANEL (default 20): if more pass, the cutoff is UPLIFTED -- rank by full-train
    chi2 P and keep the N most significant.
  STAGE C -- DepMap CRISPR frac_dep (pan + Lung lineage) + KEGG(lung, +NSCLC hsa05223) support;
    deploy CGB-on-rank (n=300, lr=0.1) trained on the TARGET-ALL train fold; OS C-index on the
    held-out 20% + GSE30219_SQC (Affy GPL570, n=61) + GSE37745_SQC (Affy GPL570, n=66) + GSE73403 (Agilent GPL6480, n=69).

Training cohort is **TARGET-ALL** (394 train / 100 held-out, seed 42). The manuscript reports LUSC
as null/weak (Table 1, external C 0.572) but its training data was not recovered, so this is an
independent rebuild on a Xena-derived matrix that reproduces the verdict, not the numbers (README).

DISTINCT panels -- do not conflate:
  * ours-5           = gene-level 4-split, NO pathway step (final_panel.tsv)
  * pathway-4split-N = THIS pipeline (Hallmark pathway scan -> gene scan)

Inputs: tall_log2tpm.tsv, tall_clinical.tsv, tall_train_matrix.tsv, split_ids.tsv,
external_data/{GSE30219_SQC,GSE37745_SQC,GSE73403}/{expr_symbol.tsv,clinical_os.tsv},
repo-local hallmark_msigdb2020.gmt, KEGG gmt, DepMap.
Outputs: all_pathway4split_panel{N}.tsv, all_pathway4split_report{N}.txt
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
DD = D; EXTD = f"{D}/external_data"
_LOCAL_HALL = f"{D}/../LUSC/hallmark_msigdb2020.gmt"
HALL = _LOCAL_HALL if os.path.exists(_LOCAL_HALL) else "/home/ubuntu/.cache/gseapy/Enrichr.MSigDB_Hallmark_2020.gmt"
KEGG = "/UPSTREAM/MS/biomarkerRep/DrugAnchored/pathway/kegg_hsa.gmt"
DM = "/UPSTREAM/fs/depmap"
CANCER_KEGG = ("hsa05200","hsa05202","hsa04010","hsa04151","hsa04115","hsa04110","hsa04310",
               "hsa04350","hsa04520","hsa04068","hsa04210","hsa05223","hsa04151")  # +NSCLC
# LUSC significantly-mutated / recurrently-altered genes (TCGA LUSC, Nature 2012 + PanCanAtlas)
DRIVERS = {"ETV6","RUNX1","PAX5","IKZF1","CDKN2A","CRLF2","JAK2","NRAS","KRAS","FLT3",
           "TP53","CREBBP","NT5C2","EBF1","BTG1","ERG","TCF3","PBX1"}
LANDMARK = 36.0; MIN_GENES_PW = 10; SOFT_P = 0.05
PW_K1_FRAC = 0.35; PW_K2_FRAC = 0.05
GENE_K1 = 400; GENE_K2 = 300
MAX_PANEL = int(os.environ.get("ALL_MAXPANEL", "20"))
EXTNAMES = ["MP2PRT"]
np.random.seed(SEED)
report = []
def log(s): print(s); report.append(s)

def load_gmt(f):
    s = {}
    for ln in open(f):
        c = ln.rstrip("\n").split("\t"); s[c[0]] = set(g for g in c[2:] if g and g != "NA")
    return s
hall = load_gmt(HALL); kegg = load_gmt(KEGG)

# ---------- folds: rebuild exactly as discovery_ours/02 does ----------
M = pd.read_csv(f"{DD}/tall_train_matrix.tsv", sep="\t", index_col=0)
train_ids = M.index.tolist()
def landmark(t, e, T=LANDMARK):
    y = np.full(len(t), np.nan); y = np.where((e == 1) & (t <= T), 1, y); y = np.where(t > T, 0, y); return y
y_lm = landmark(M["time"].values, M["event"].values)
mask = ~np.isnan(y_lm); tr_lm_idx = np.where(mask)[0]
y = y_lm[mask].astype(int)
lm_ids = [train_ids[i] for i in tr_lm_idx]
rng = np.random.default_rng(SEED)
ipos = np.where(y == 1)[0]; ineg = np.where(y == 0)[0]
rng.shuffle(ipos); rng.shuffle(ineg)
def split4(a):
    n = len(a); q = n // 4; return a[:q], a[q:2*q], a[2*q:3*q], a[3*q:]
ipA, ipB, ipC, ipD = split4(ipos); inA, inB, inC, inD = split4(ineg)
fold = np.empty(len(y), dtype=object)
for lab, arr in zip("ABCD", [np.concatenate([ipA, inA]), np.concatenate([ipB, inB]),
                             np.concatenate([ipC, inC]), np.concatenate([ipD, inD])]):
    fold[arr] = lab
quarters = {q: np.where(fold == q)[0] for q in "ABCD"}
log(f"train={len(train_ids)}  landmark-discovery={len(lm_ids)}  poor={int(y.sum())} good={int((y==0).sum())}  folds={[len(quarters[q]) for q in 'ABCD']}")

# ---------- train expression ----------
full = pd.read_csv(f"{DD}/tall_log2tpm.tsv", sep="\t", usecols=["gene_name"] + train_ids)
full = full.dropna(subset=["gene_name"]).groupby("gene_name").mean(numeric_only=True)
measured = set(full.index)
mu = full.mean(1); sd = full.std(1).replace(0, np.nan)
Z = full.sub(mu, axis=0).div(sd, axis=0)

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
    if max_panel and len(panel) > max_panel:
        ranked = sorted(panel, key=lambda g: pval[g])
        eff_cut = pval[ranked[max_panel - 1]]; panel = sorted(ranked[:max_panel])
    return panel, soft1, soft2, eff_cut

# ================= STAGE A =================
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

# ================= STAGE B =================
pool = sorted(set().union(*[hall[p] & measured for p in sel_paths])) if sel_paths else []
Fg = np.vstack([tertile_row(full.loc[g, train_ids].values) for g in pool])[:, [train_ids.index(s) for s in lm_ids]].astype(np.int8)
gnames = np.array(pool)
panel, gs1, gs2, eff_cut = four_split_select(Fg, gnames, GENE_K1, GENE_K2, max_panel=MAX_PANEL)
log(f"\nSTAGE B  pool genes={len(pool)}  1-way soft={len(gs1)}  2-way soft={len(gs2)}  (soft-union {len(set(gs1)|set(gs2))})"
    f"  ->  PANEL n={len(panel)} (eff soft-P cutoff={eff_cut:.2e}): {', '.join(panel)}")
pd.Series(panel, name="gene").to_csv(f"{D}/all_pathway4split_panel{MAX_PANEL}.tsv", index=False)

# ================= STAGE C =================
universe = measured
cancer_genes = set().union(*[gs for nm, gs in kegg.items() if nm.split("_")[0] in CANCER_KEGG]) & universe
def ora_support(genes):
    G = set(genes) & universe; Mn = len(universe); N = len(G); rows = []
    for name, gs in kegg.items():
        s = gs & universe; k = len(G & s)
        if k < 2: continue
        rows.append((name, hypergeom.sf(k - 1, Mn, len(s), N), G & s))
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
    mdl_info = pd.read_csv(f"{DM}/Model.csv"); mid = [c for c in mdl_info.columns if c in ("ModelID", "depmap_id")][0]
    mdl_info = mdl_info.set_index(mid); lymph = mdl_info.index[mdl_info["OncotreeLineage"] == "Lymphoid"]
    eff = cr.mean(0); effl = cr.reindex(lymph).mean(0)
    fd = round(float((eff < -0.5).mean()), 3); me = round(float(eff.mean()), 3)
    fdl = round(float((effl < -0.5).mean()), 3)
else:
    fd = me = fdl = np.nan
log(f"\nSTAGE C  functional: mapped={len(mp)}/{len(panel)}  mean_effect_pan={me}  frac_dep_pan={fd}  "
    f"frac_dep_lymphoid={fdl}  KEGG(lung)_support={ora_support(panel) if panel else np.nan}")

def rank_vec(v):
    v = np.asarray(v, float); o = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1); return o
def feats(E, s, g):
    av = set(E.index)
    return np.column_stack([rank_vec(pd.to_numeric(E.loc[x, s], errors="coerce").astype(float).values) if x in av else np.full(len(s), 0.5) for x in g])
clin = pd.read_csv(f"{DD}/tall_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{DD}/split_ids.tsv", sep="\t")
UN = [s for s in sp[sp.split == "unseen"].iloc[:, 0] if s in clin.index]
tx_all = pd.read_csv(f"{DD}/tall_log2tpm.tsv", sep="\t")
tx_all = tx_all[~tx_all.gene_name.duplicated(keep="first")].set_index("gene_name")
tx_all = tx_all[[c for c in tx_all.columns if c in clin.index]]
ttr = clin.loc[train_ids, "time"].values.astype(float); etr = clin.loc[train_ids, "event"].astype(int).values
ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
COH = [("UNSEEN", tx_all, UN, clin.loc[UN, "time"].values, clin.loc[UN, "event"].astype(int).values)]
# MP2PRT: expression columns are file UUIDs; file2case.json maps them to case ids
import json as _json
_mp = f"{D}/external/mp2prt"
if os.path.exists(f"{_mp}/expr_bench_log2.tsv"):
    e = pd.read_csv(f"{_mp}/expr_bench_log2.tsv", sep="\t", index_col=0)
    e = e[~e.index.duplicated(keep="first")]
    f2c = _json.load(open(f"{_mp}/file2case.json"))
    e.columns = [f2c.get(c, c) for c in e.columns]
    e = e.loc[:, ~pd.Index(e.columns).duplicated(keep="first")]
    cl = pd.read_csv(f"{_mp}/clinical.tsv", sep="\t")
    cl = cl.assign(time=pd.to_numeric(cl["os_days"], errors="coerce") / 30.4375,
                   event=pd.to_numeric(cl["event"], errors="coerce")).dropna(subset=["time", "event"])
    cl = cl[cl.time > 0].drop_duplicates("case").set_index("case")
    ss = [x for x in cl.index if x in e.columns]
    if len(ss) >= 10:
        COH.append(("MP2PRT", e, ss, cl.loc[ss, "time"].values.astype(float),
                    cl.loc[ss, "event"].astype(int).values))
    else:
        log(f"  [skip] MP2PRT: only {len(ss)} matched samples")
use = [g for g in panel if g in tx_all.index and tx_all.loc[g, train_ids].nunique() > 1]
if use:
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(tx_all, train_ids, use), ytr)
    percoh = {nm: round(concordance_index(np.asarray(t, float), -mdl.predict(feats(ex, ss, use)), np.asarray(e, int)), 3)
              for nm, ex, ss, t, e in COH}
    ext = [percoh[c] for c in EXTNAMES if c in percoh]
    log(f"\nSTAGE C  genes used={len(use)}/{len(panel)}  C-index per cohort: {percoh}")
    log(f"STAGE C  mean over {len(ext)} external cohorts = {round(float(np.mean(ext)), 3)}")
else:
    log("\nSTAGE C  panel empty / not measured on train -> no validation")

open(f"{D}/all_pathway4split_report{MAX_PANEL}.txt", "w").write("\n".join(report) + "\n")
log(f"\nsaved -> all_pathway4split_panel{MAX_PANEL}.tsv, all_pathway4split_report{MAX_PANEL}.txt")
