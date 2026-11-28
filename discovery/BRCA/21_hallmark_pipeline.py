"""STEP 21 -- Hallmark version of the pathway pipeline (17->19 in one).

KEGG capped every pathway-anchored panel at C~0.544 because KEGG is metabolism/
signaling-heavy and thin on the modules that drive BRCA prognosis. MSigDB Hallmark
covers them (E2F/G2M/Myc proliferation, EMT, Estrogen, immune, hypoxia). This reruns
the whole flow on Hallmark:

  A. Pathway 4-split: Hallmark activity (mean-z, z fit on TRAIN) -> tertile -> same
     60-mo landmark + A/B/C/D folds -> 1-way (df=2) + 2-way (df=8) chi2 -> soft union.
  B. Funnel: union member genes of the selected Hallmark pathways.
  C. Distill: LASSO-Cox (Coxnet path + 5-fold CV-C) -> compact panel.
  D. Validate C vs ours-20 through the identical CGB-on-rank external pipeline.
Also reports a PATHWAY-SCORE model (selected Hallmark activities as CGB features,
scored on each external cohort) as a pure-pathway comparison.
"""
import os, gzip, itertools, warnings
import numpy as np, pandas as pd
from scipy.stats import chi2 as chi2dist
from lifelines.utils import concordance_index
from sksurv.util import Surv
from sksurv.linear_model import CoxnetSurvivalAnalysis
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB
from sklearn.model_selection import KFold
warnings.filterwarnings("ignore")
D = os.path.dirname(os.path.abspath(__file__)); EXT = f"{D}/external_data"; SEED = 42
GMT = "/home/ubuntu/.cache/gseapy/Enrichr.MSigDB_Hallmark_2020.gmt"
MIN_GENES = 10; SOFT_P = 0.05
np.random.seed(SEED)

# ---- folds / phenotype ----
sa = pd.read_csv(f"{D}/sample_assignments.tsv", sep="\t").set_index("case_submitter_id")
train_ids = sa.index[sa.split == "train"].tolist()
lm = sa[sa.discovery_fold.isin(list("ABCD"))]
lm_ids = lm.index.tolist(); y = (lm.landmark_label == "poor").astype(int).values; fold = lm.discovery_fold.values

sets = {}
for ln in open(GMT):
    c = ln.rstrip("\n").split("\t"); sets[c[0]] = set(g for g in c[2:] if g and g != "NA")
full = pd.read_csv(f"{D}/blca_log2tpm.tsv", sep="\t", usecols=["gene_name"] + train_ids)
full = full.dropna(subset=["gene_name"]).groupby("gene_name").mean(numeric_only=True)
measured = set(full.index)
mu = full.mean(1); sd = full.std(1).replace(0, np.nan)
Z = full.sub(mu, axis=0).div(sd, axis=0)                      # z on train

# ---- A. Hallmark pathway 4-split ----
act = {}
for name, genes in sets.items():
    mem = [g for g in genes if g in measured]
    if len(mem) >= MIN_GENES: act[name] = Z.loc[mem].mean(0)
PW = pd.DataFrame(act).T                                       # pathways x train
def tertile_row(v):
    r = pd.Series(v).rank(method="first"); return pd.qcut(r, 3, labels=[0, 1, 2]).astype(int).values
F = np.vstack([tertile_row(PW.loc[p, lm_ids].values) for p in PW.index]).astype(np.int8)
pnames = np.array(PW.index); Np = F.shape[0]
print(f"Hallmark pathways as features: {Np}")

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
K1 = max(6, int(0.35 * Np))
s1 = {q: set(np.argsort(-chi2_1way(F[:, quarters[q]], y[quarters[q]]))[:K1].tolist()) for q in "ABCD"}
ov1 = sorted(set.intersection(*s1.values())); cf1 = chi2_1way(F, y); p1 = chi2dist.sf(cf1[ov1], df=2)
soft1 = [pnames[ov1[i]] for i in range(len(ov1)) if p1[i] < SOFT_P]
allpairs = np.array(list(itertools.combinations(range(Np), 2)), dtype=np.int32)
K2 = max(30, int(0.05 * len(allpairs)))
s2 = {q: set(allpairs[np.argsort(-chi2_2way(allpairs, F[:, quarters[q]], y[quarters[q]]))[:K2]].ravel().tolist()) for q in "ABCD"}
ov2 = sorted(set.intersection(*s2.values()))
surv = np.array([pr for pr in allpairs if pr[0] in ov2 and pr[1] in ov2], dtype=np.int32)
soft2 = []
if len(surv):
    cf2 = chi2_2way(surv, F, y); p2 = chi2dist.sf(cf2, df=8)
    soft2 = sorted(set(g for k in np.where(p2 < SOFT_P)[0] for g in (pnames[surv[k][0]], pnames[surv[k][1]])))
sel_paths = sorted(set(soft1) | set(soft2))
print(f"1-way soft={len(soft1)}  2-way soft pathways={len(soft2)}  ->  selected Hallmark pathways={len(sel_paths)}")
for p in sel_paths: print("   ", p)

uni = sorted(set().union(*[sets[p] & measured for p in sel_paths])) if sel_paths else []
print(f"union member genes of selected pathways: {len(uni)}")

# ---- C. LASSO-Cox distill on the funnel genes ----
clin = pd.read_csv(f"{D}/blca_clinical.tsv", sep="\t", index_col=0)
sp = pd.read_csv(f"{D}/split_ids.tsv", sep="\t")
TR = [s for s in sp[sp.split == "train"].case_submitter_id if s in clin.index]
UN = [s for s in sp[sp.split == "unseen"].case_submitter_id if s in clin.index]
ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))
Xdf = pd.DataFrame({g: tertile_row(full.loc[g, TR].values) for g in uni}, index=TR).astype(float)
keep = [g for g in uni if Xdf[g].nunique() > 1]; Xdf = Xdf[keep]
Xz = ((Xdf - Xdf.mean()) / Xdf.std().replace(0, 1.0)).values
net = CoxnetSurvivalAnalysis(l1_ratio=0.9, n_alphas=100, alpha_min_ratio=0.01, max_iter=100000).fit(Xz, ytr)
alphas = net.alphas_; nact = (np.abs(net.coef_) > 1e-8).sum(0)
cand = [i for i in range(len(alphas)) if 6 <= nact[i] <= 40]; kf = KFold(5, shuffle=True, random_state=SEED)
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
a_best = float(sw.iloc[0].alpha)
final = CoxnetSurvivalAnalysis(l1_ratio=0.9, alphas=[a_best], max_iter=100000).fit(Xz, ytr)
coef = pd.Series(final.coef_[:, 0], index=keep); panel = list(coef[coef.abs() > 1e-8].index)
path_of = {}
for p in sel_paths:
    for g in sets[p]: path_of.setdefault(g, p)
print(f"\nHALLMARK-LASSO panel (n={len(panel)}, CV-C={sw.iloc[0].cv_C:.3f}):")
for g in panel: print(f"   {g:<12} [{path_of.get(g,'?')}]")
pd.DataFrame({"gene": panel, "coef": coef[panel].values, "pathway": [path_of.get(g, "?") for g in panel]}).to_csv(f"{D}/hallmark_panel.tsv", sep="\t", index=False)

# ---- D. validation (identical CGB-on-rank) ----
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

# pathway-SCORE model: selected Hallmark activities as features, scored per cohort
def path_scores(ex, samples, plist):
    exn = ex[samples].apply(pd.to_numeric, errors="coerce")
    zz = exn.sub(exn.mean(1), axis=0).div(exn.std(1).replace(0, np.nan), axis=0)
    cols = {}
    for p in plist:
        mem = [g for g in sets[p] if g in ex.index]
        cols[p] = zz.loc[mem].mean(0).values if mem else np.full(len(samples), 0.0)
    return pd.DataFrame(cols, index=samples).fillna(0.0).values
def run_pathscore(plist):
    mdl = CGB(n_estimators=300, learning_rate=0.1, random_state=SEED).fit(path_scores(tx, TR, plist), ytr)
    return {name: round(concordance_index(t, -mdl.predict(path_scores(ex, samp, plist)), e), 3) for name, ex, samp, t, e in COHORTS}

ours20 = pd.read_csv(f"{D}/final_panel.tsv", sep="\t").gene.tolist()
print("\n=== prognostic validation (external cohorts, C-index) ===")
res_rows = []
for name, pan in {"hallmark-LASSO": panel, "ours-20": ours20}.items():
    res, nu = run_panel(pan); ext = [res[c] for c in ["METABRIC", "SCAN-B", "GSE42568", "GSE20685"]]
    res_rows.append(dict(panel=name, n_genes=nu, **res, mean_ext=round(float(np.mean(ext)), 3)))
    print(f"  {name:<18} genes={nu:<3} mean_ext_C={np.mean(ext):.3f}")
if sel_paths:
    res = run_pathscore(sel_paths); ext = [res[c] for c in ["METABRIC", "SCAN-B", "GSE42568", "GSE20685"]]
    res_rows.append(dict(panel="hallmark-pathscore", n_genes=len(sel_paths), **res, mean_ext=round(float(np.mean(ext)), 3)))
    print(f"  {'hallmark-pathscore':<18} paths={len(sel_paths):<2} mean_ext_C={np.mean(ext):.3f}")
out = pd.DataFrame(res_rows)[["panel", "n_genes", "TCGA-unseen", "METABRIC", "SCAN-B", "GSE42568", "GSE20685", "mean_ext"]]
out.to_csv(f"{D}/hallmark_benchmark.tsv", sep="\t", index=False)
print("\n" + out.to_string(index=False))
print("\nsaved -> hallmark_panel.tsv, hallmark_benchmark.tsv")
