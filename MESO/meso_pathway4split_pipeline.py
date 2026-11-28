"""Merged pan-MPM (TCGA + MESOMICS + Bueno) data-driven pathway->gene 4-split -- reproducible.

The mesothelioma analogue of Rep/LGG/lgg_pathway4split_pipeline.py, run on the MERGED
pan-MPM cohort's TRAINING section only. Two-stage 4-split epistatic chi2:
Hallmark PATHWAY scan -> selected pathways -> gene scan on their genes -> panel,
then validation on the untouched held-out set. Nothing hardcoded; seed 42.

  STAGE A -- Hallmark pathway 4-split (activity = mean-z of member genes, z on TRAIN;
    tertile; 18-mo landmark + A/B/C/D discovery folds; 1-way chi2 df=2 top-35%/fold +
    2-way epistatic df=8 top-5% pairs/fold, intersect all 4 folds, soft P<0.05).
  STAGE B -- gene 4-split on the union of those pathways' measured genes
    (1-way top-400/fold + 2-way top-300 pairs/fold, intersect 4 folds, soft P<0.05) -> PANEL.
  STAGE C -- DepMap frac_dep + KEGG support; CGB-on-rank (n=300, lr=0.1) fit on TRAIN,
    OS C-index on the untouched held-out set (and per contributing cohort).

Cohort: /UPSTREAM/ge/merged_panmpm/split -- 150 train / 173 held-out, 3481 genes,
already z-scaled with TRAIN-fit parameters (so the held-out set never influenced scaling).
Survival is rebuilt from the three primary sources exactly as Rep/MESO/12_merged_birc5_cep55.py
does (TCGA clinical_survival_merged, MESOMICS TableS2-3 xlsx, Bueno processed store).
Landmark 18 mo -- the endpoint used throughout Rep/MESO.

The chi2 / four-split selection code is a byte-identical port of the LGG script; only the
data loading, landmark, disease-specific KEGG maps / driver list, and validation set differ.

Outputs: meso_pathway4split_panel{N}.tsv, meso_pathway4split_report{N}.txt (N=panel size).
Env: python
"""
import os, warnings
import numpy as np, pandas as pd, openpyxl
from scipy.stats import chi2 as chi2dist, hypergeom
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
warnings.filterwarnings("ignore")

D = os.path.dirname(os.path.abspath(__file__)); SEED = 42; LANDMARK = 18.0
MP = "/UPSTREAM/ge/merged_panmpm/split"; XIAO = "/UPSTREAM/fs"
PROC = f"{XIAO}/mpm_biomarker_pipeline/data/processed"
_LOCAL_HALL = f"{D}/hallmark_msigdb2020.gmt"
HALL = _LOCAL_HALL if os.path.exists(_LOCAL_HALL) else "/home/ubuntu/.cache/gseapy/Enrichr.MSigDB_Hallmark_2020.gmt"
KEGG = "/UPSTREAM/MS/biomarkerRep/DrugAnchored/pathway/kegg_hsa.gmt"
DM = "/UPSTREAM/fs/depmap"
# mesothelioma-relevant KEGG maps (no dedicated MPM map exists in this GMT)
CANCER_KEGG = ("hsa05200","hsa05202","hsa04010","hsa04151","hsa04115","hsa04110",
               "hsa04310","hsa04350","hsa04520","hsa04068","hsa04210","hsa04512","hsa04390")
# recurrently altered genes in malignant pleural mesothelioma (BAP1/NF2/Hippo axis)
DRIVERS = {"BAP1","NF2","CDKN2A","CDKN2B","MTAP","TP53","LATS1","LATS2","SETD2","PBRM1",
           "SETDB1","DDX3X","TERT","RB1","PIK3CA","ULK2","SMARCB1","TRAF7","CUL1",
           "YAP1","WWTR1","SAV1","MST1","STK3","TEAD1"}
MIN_GENES_PW = 10; SOFT_P = 0.05
PW_K1_FRAC = 0.35; PW_K2_FRAC = 0.05
GENE_K1 = 400; GENE_K2 = 300
MAX_PANEL = int(os.environ.get("MESO_MAXPANEL", "20"))
TAG = "" if MAX_PANEL == 20 else f"_{MAX_PANEL}"
np.random.seed(SEED)
report = []
def log(s): print(s); report.append(s)

def load_gmt(f):
    s = {}
    for ln in open(f):
        c = ln.rstrip("\n").split("\t"); s[c[0]] = set(g for g in c[2:] if g and g != "NA")
    return s
hall = load_gmt(HALL); kegg = load_gmt(KEGG)

# ---------- survival for the merged samples (identical to 12_merged_birc5_cep55.py) ----------
def build_surv():
    rec = {}
    t = pd.read_csv(f"{XIAO}/meso_tcga/clinical_survival_merged.tsv", sep="\t")
    for _, r in t.iterrows():
        mo = pd.to_numeric(r["OS.time"], errors="coerce")
        if pd.notna(mo): rec[f"TCGA_{str(r['sample'])[:15]}"] = (mo / 30.44, int(pd.to_numeric(r["OS"], errors="coerce") == 1))
    wb = openpyxl.load_workbook(f"{XIAO}/meso_mesomics/TableS2-3_SamplesOverview.xlsx", read_only=True)
    rows = list(wb["S2 Sample overview"].iter_rows(values_only=True)); h = [str(c) for c in rows[2]]; ci = {c: i for i, c in enumerate(h)}
    for r in rows[3:]:
        sid = r[ci["ID_MESOMICS"]]; mo = pd.to_numeric(pd.Series([r[ci["Survival.Time"]]]), errors="coerce")[0]
        if sid and pd.notna(mo): rec[f"MESOMICS_{sid}"] = (float(mo), int(str(r[ci["Survival.Censor"]]).lower() == "dead"))
    b = pd.read_csv(f"{PROC}/survival_bueno.tsv", sep="\t").dropna(subset=["months", "event"])
    for _, r in b.iterrows(): rec[str(r["sample"])] = (float(r["months"]), int(r["event"]))
    s = pd.DataFrame(rec, index=["time", "event"]).T; s["time"] = s["time"].clip(lower=0.03); return s

expr_tr = pd.read_csv(f"{MP}/expression_train.tsv", sep="\t", index_col=0)
expr_va = pd.read_csv(f"{MP}/expression_validation.tsv", sep="\t", index_col=0)
surv = build_surv()
train_ids = [s for s in expr_tr.columns if s in surv.index]
VA = [s for s in expr_va.columns if s in surv.index]
ttr = surv.loc[train_ids, "time"].values.astype(float); etr = surv.loc[train_ids, "event"].values.astype(int)

# ---------- landmark + the four A/B/C/D discovery folds (same rule as 02_4split_discovery.py) ----------
y_lm = np.where((etr == 1) & (ttr <= LANDMARK), 1, np.where(ttr > LANDMARK, 0, np.nan))
mask = ~np.isnan(y_lm)
lm_ids = [train_ids[i] for i in np.where(mask)[0]]
y = y_lm[mask].astype(int)
rng = np.random.default_rng(SEED)
ipos = np.where(y == 1)[0]; ineg = np.where(y == 0)[0]
rng.shuffle(ipos); rng.shuffle(ineg)
def split4(a):
    n = len(a); q = n // 4; return a[:q], a[q:2*q], a[2*q:3*q], a[3*q:]
ipA, ipB, ipC, ipD = split4(ipos); inA, inB, inC, inD = split4(ineg)
fold = np.empty(len(y), dtype=object)
for q, idx in zip("ABCD", [np.concatenate([ipA, inA]), np.concatenate([ipB, inB]),
                           np.concatenate([ipC, inC]), np.concatenate([ipD, inD])]):
    fold[idx] = q

full = expr_tr[train_ids].dropna(how="all")
full = full.groupby(full.index).mean(numeric_only=True)
measured = set(full.index)
mu = full.mean(1); sd = full.std(1).replace(0, np.nan)
Z = full.sub(mu, axis=0).div(sd, axis=0)
quarters = {q: np.where(fold == q)[0] for q in "ABCD"}
log(f"merged train={len(train_ids)}  held-out={len(VA)}  genes={len(measured)}")
log(f"landmark({LANDMARK:.0f}mo) discovery={len(lm_ids)}  poor={int(y.sum())} good={int((y==0).sum())}  folds={[int((fold==q).sum()) for q in 'ABCD']}")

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
pd.Series(panel, name="gene").to_csv(f"{D}/meso_pathway4split_panel{MAX_PANEL}.tsv", index=False)

# ================= STAGE C: functional + held-out validation =================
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
log(f"\nSTAGE C  functional: mapped={len(mp)}/{len(panel)}  mean_effect={me}  frac_dep={fd}  KEGG(MPM)_support={ora_support(panel) if panel else np.nan}")

def rank_vec(v):
    v = np.asarray(v, float); out = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return out
    out[k] = (pd.Series(v[k]).rank(method="average").values - 1.0) / (k.sum() - 1.0); return out
def feats(E, s, g):
    av = set(E.index)
    return np.column_stack([rank_vec(pd.to_numeric(E.loc[x, s], errors="coerce").astype(float).values) if x in av else np.full(len(s), 0.5) for x in g])

use = [g for g in panel if g in full.index and full.loc[g, train_ids].nunique() > 1]
missing_va = [g for g in use if g not in expr_va.index]
if missing_va:
    log(f"WARNING  {len(missing_va)}/{len(use)} panel genes absent from the held-out matrix "
        f"(would be imputed to rank 0.5): {missing_va}")
if use:
    ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(feats(full, train_ids, use), ytr)
    tva = surv.loc[VA, "time"].values.astype(float); eva = surv.loc[VA, "event"].values.astype(int)
    sva = mdl.predict(feats(expr_va, VA, use))
    Cva = concordance_index(tva, -sva, eva)
    log(f"\nSTAGE C  held-out (n={len(VA)}, ev={int(eva.sum())}) C-index = {round(Cva,3)}")
    percoh = {}
    for coh in ("TCGA", "MESOMICS", "BUENO"):
        idx = [i for i, s in enumerate(VA) if s.startswith(coh)]
        if len(idx) > 10 and eva[idx].sum() > 3:
            percoh[coh] = round(concordance_index(tva[idx], -sva[idx], eva[idx]), 3)
    log(f"STAGE C  per contributing cohort (held-out only): {percoh}")
    Ctr = concordance_index(ttr, -mdl.predict(feats(full, train_ids, use)), etr)
    log(f"STAGE C  train resubstitution C-index = {round(Ctr,3)}")
else:
    log("\nSTAGE C  panel empty or not measured on train -> no validation")

open(f"{D}/meso_pathway4split_report{MAX_PANEL}.txt", "w").write("\n".join(report) + "\n")
log(f"\nsaved -> meso_pathway4split_panel{MAX_PANEL}.tsv, meso_pathway4split_report{MAX_PANEL}.txt")
