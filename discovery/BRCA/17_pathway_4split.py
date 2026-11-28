"""STEP 17 -- pathway-LEVEL 4-split epistatic chi2 discovery (TRAIN ONLY).

Instead of selecting genes, select PATHWAYS. Pipeline mirrors 02 exactly but the
features are KEGG pathway activity scores rather than gene tertiles:

  * TRAIN people only. Per-gene z-scores fit on TRAIN (no leakage).
  * Pathway activity = mean z-score of a pathway's measured member genes -> one
    score per pathway per sample (~250-300 pathway features).
  * Tertile each pathway score (rank -> 3 bins 0/1/2), on the landmark-train set.
  * SAME 60-mo landmark, SAME four A/B/C/D discovery folds (from sample_assignments).
  * 1-WAY: chi2 (df=2) per quarter, top-K/quarter, intersect 4 ways.
  * 2-WAY (epistatic): chi2 (df=8) on pathway pairs per quarter, top-300/quarter,
    unique pathways intersected 4 ways.
  * Combined full-train chi2 for survivors, soft filter raw P<0.05.
  * SOFT UNION = soft-1way pathways U pathways in soft-significant 2-way pairs.

Outputs: pathway_4split_sets.txt, pathway_chi2.tsv, pathway_scores_train.tsv
"""
import os, itertools, warnings
import numpy as np, pandas as pd
from scipy.stats import chi2 as chi2dist
warnings.filterwarnings("ignore")

DIR = os.path.dirname(os.path.abspath(__file__))
GMT = "/UPSTREAM/MS/biomarkerRep/DrugAnchored/pathway/kegg_hsa.gmt"
MIN_GENES = 10          # keep pathways with >= this many measured member genes
SOFT_P = 0.05
FRAC_1WAY = 0.40        # top-K/quarter for 1-way = 40% of features (mirrors 02's 400/1000)
TOPK_2WAY = 300         # top pathway-pairs per quarter (same as 02)

# ---- assignments: split, landmark, discovery folds ----
sa = pd.read_csv(f"{DIR}/sample_assignments.tsv", sep="\t").set_index("case_submitter_id")
train_ids = sa.index[sa.split == "train"].tolist()
lm = sa[sa.discovery_fold.isin(["A", "B", "C", "D"])].copy()   # 260 landmark-labelled, foldable
lm_ids = lm.index.tolist()
y = (lm.landmark_label == "poor").astype(int).values           # poor=1 (case), good=0
fold = lm.discovery_fold.values
print(f"train={len(train_ids)}  landmark-discovery={len(lm_ids)}  poor={int(y.sum())} good={int((y==0).sum())}")

# ---- expression: read gene_name + train sample columns only ----
hdr = pd.read_csv(f"{DIR}/blca_log2tpm.tsv", sep="\t", nrows=0).columns.tolist()
keep_cols = ["gene_name"] + [s for s in train_ids if s in hdr]
expr = pd.read_csv(f"{DIR}/blca_log2tpm.tsv", sep="\t", usecols=keep_cols)
expr = expr.dropna(subset=["gene_name"]).groupby("gene_name").mean(numeric_only=True)   # genes x train
print(f"expression: {expr.shape[0]} genes x {expr.shape[1]} train samples")

# ---- per-gene z-score fit on TRAIN ----
mu = expr.mean(1); sd = expr.std(1).replace(0, np.nan)
Z = expr.sub(mu, axis=0).div(sd, axis=0)                        # genes x train, z-scored on train
measured = set(Z.index)

# ---- KEGG pathway activity = mean z of member genes ----
def load_kegg():
    s = {}
    for ln in open(GMT):
        c = ln.rstrip("\n").split("\t"); s[c[0]] = set(g for g in c[2:] if g and g != "NA")
    return s
sets = load_kegg()
rows = {}
for name, genes in sets.items():
    mem = [g for g in genes if g in measured]
    if len(mem) >= MIN_GENES:
        rows[name] = Z.loc[mem].mean(0)                         # activity per train sample
PW = pd.DataFrame(rows).T                                       # pathways x train samples
print(f"pathways kept (>= {MIN_GENES} measured genes): {PW.shape[0]}")

# ---- tertile each pathway on the landmark-discovery samples ----
PWlm = PW[lm_ids]                                               # pathways x 260
def tertile(v):
    r = pd.Series(v).rank(method="first")
    return pd.qcut(r, 3, labels=[0, 1, 2]).astype(int).values
F = np.vstack([tertile(PWlm.loc[p].values) for p in PWlm.index]).astype(np.int8)  # pathways x 260
pnames = np.array(PWlm.index)
Nfeat = F.shape[0]
pd.DataFrame(F, index=pnames, columns=lm_ids).to_csv(f"{DIR}/pathway_scores_train.tsv", sep="\t")

# ---- chi2 helpers (numpy) ----
def chi2_1way(Fm, yv):                                          # Fm: feat x n in {0,1,2}
    pcf = yv.mean(); eps = 1e-12; chi = np.zeros(Fm.shape[0])
    for k in range(3):
        Ik = (Fm == k)
        Ct = Ik.sum(1); Cc = (Ik * yv).sum(1); Cd = Ct - Cc
        Ec = Ct * pcf; Ed = Ct * (1 - pcf)
        chi += (Cc - Ec) ** 2 / (Ec + eps) + (Cd - Ed) ** 2 / (Ed + eps)
    return chi

def chi2_2way(pairs, Fm, yv):                                   # pairs: (P,2) idx; df=8
    ys = yv.astype(bool); pcf = ys.mean(); eps = 1e-12; C = 9
    pow3 = np.array([1, 3]); out = np.empty(len(pairs))
    case = np.where(ys)[0]; ctrl = np.where(~ys)[0]
    B = max(1, 2_000_000 // C)
    for s in range(0, len(pairs), B):
        Pb = pairs[s:s+B]; b = len(Pb)
        codes = (Fm[Pb[:, 0]].astype(np.int64) * 1 + Fm[Pb[:, 1]].astype(np.int64) * 3)  # b x n
        offs = np.arange(b) * C
        def counts(rows):
            flat = (codes[:, rows] + offs[:, None]).ravel()
            return np.bincount(flat, minlength=b*C).reshape(b, C).astype(float)
        cc = counts(case); cd = counts(ctrl); tot = cc + cd
        Ec = tot*pcf; Ed = tot*(1-pcf)
        out[s:s+b] = np.where(tot > 0, (cc-Ec)**2/(Ec+eps)+(cd-Ed)**2/(Ed+eps), 0).sum(1)
    return out

# ---- 1-way 4-split ----
quarters = {q: np.where(fold == q)[0] for q in "ABCD"}
K1 = max(5, int(FRAC_1WAY * Nfeat))
s = {}
for q in "ABCD":
    chi = chi2_1way(F[:, quarters[q]], y[quarters[q]])
    s[q] = set(np.argsort(-chi)[:K1].tolist())
ov1 = sorted(s["A"] & s["B"] & s["C"] & s["D"])
chi_full1 = chi2_1way(F, y)
p1 = chi2dist.sf(chi_full1[ov1], df=2)
order = np.argsort(p1)
one = [(pnames[ov1[i]], float(chi_full1[ov1[i]]), float(p1[i])) for i in order]
soft1 = [p for p, c, pv in one if pv < SOFT_P]
print(f"\n1-WAY: top-{K1}/quarter | overlap-survived={len(one)} | soft(P<{SOFT_P})={len(soft1)}")

# ---- 2-way 4-split ----
allpairs = np.array(list(itertools.combinations(range(Nfeat), 2)), dtype=np.int32)
sp = {}
for q in "ABCD":
    chi = chi2_2way(allpairs, F[:, quarters[q]], y[quarters[q]])
    top = allpairs[np.argsort(-chi)[:min(TOPK_2WAY, len(allpairs))]]
    sp[q] = set(top.ravel().tolist())
ov2 = sorted(sp["A"] & sp["B"] & sp["C"] & sp["D"])
# combined full-train chi2 for pairs among survivors
surv_pairs = np.array([pr for pr in allpairs if pr[0] in ov2 and pr[1] in ov2], dtype=np.int32)
soft2_pairs = []
if len(surv_pairs):
    chi_full2 = chi2_2way(surv_pairs, F, y); p2 = chi2dist.sf(chi_full2, df=8)
    for k in np.argsort(p2):
        pr = surv_pairs[k]
        if p2[k] < SOFT_P:
            soft2_pairs.append((pnames[pr[0]], pnames[pr[1]], float(chi_full2[k]), float(p2[k])))
soft2 = sorted(set(x for a, b, c, pv in soft2_pairs for x in (a, b)))
print(f"2-WAY: top-{TOPK_2WAY}/quarter | overlap unique pathways={len(ov2)} | soft pairs={len(soft2_pairs)} -> soft pathways={len(soft2)}")

soft_union = sorted(set(soft1) | set(soft2))
print(f"\nSOFT UNION pathways (n={len(soft_union)}):")
for p in soft_union: print("  ", p)

# ---- outputs ----
with open(f"{DIR}/pathway_4split_sets.txt", "w") as f:
    f.write(f"TCGA-BRCA PATHWAY-LEVEL 4-SPLIT DISCOVERY (train only, KEGG mean-z, 60mo landmark)\n")
    f.write(f"pathways={Nfeat}  landmark n={len(lm_ids)} (poor={int(y.sum())}, good={int((y==0).sum())})\n\n")
    f.write(f"=== 1-WAY overlap-survived (n={len(one)}), sorted by raw P (df=2) ===\n")
    for r, (p, c, pv) in enumerate(one):
        f.write(f"{r+1:>3} {p:<45} chi2={c:7.2f}  P={pv:.3e}  {'*' if pv<SOFT_P else ''}\n")
    f.write(f"\n=== 2-WAY soft pairs (P<{SOFT_P}, df=8) ===\n")
    for a, b, c, pv in soft2_pairs:
        f.write(f"  {a}  x  {b}   chi2={c:.2f}  P={pv:.3e}\n")
    f.write(f"\n=== SOFT UNION ({len(soft_union)}) ===\n" + "\n".join(soft_union) + "\n")
rows = [{"feature": p, "kind": "1-way", "chi2": c, "raw_P": pv, "soft": pv < SOFT_P} for p, c, pv in one]
rows += [{"feature": f"{a} x {b}", "kind": "2-way", "chi2": c, "raw_P": pv, "soft": True} for a, b, c, pv in soft2_pairs]
pd.DataFrame(rows).to_csv(f"{DIR}/pathway_chi2.tsv", sep="\t", index=False)
print("\nsaved -> pathway_4split_sets.txt, pathway_chi2.tsv, pathway_scores_train.tsv")
