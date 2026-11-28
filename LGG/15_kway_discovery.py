"""STEP 15 -- k-way (2/3/4/5-way) four-split chi2 discovery, generalising 02.

Generalises the manuscript's 1-way/2-way epistatic chi2 to arbitrary interaction
order k. For tertile (3-state) genotypes a k-way joint category lives in [0, 3**k),
so the phenotype-association chi2 has df = 3**k - 1 (2-way=8, 3-way=26, 4-way=80,
5-way=242). Same four stratified quarters + seed 42 as 02.

Because C(n_features, k) explodes, the k-way scan runs over a REDUCED UNIVERSE:
the top-M genes by 1-way chi2 on the full landmark-train set (plus candidate_pool
genes, so nothing the method already surfaced is dropped). This makes k=2..5
comparable on the SAME universe. (The unrestricted 2-way lives in 02.)

Per k and per quarter: chi2 for every k-tuple in the universe, keep top-N tuples.
  * GENE OVERLAP  = genes appearing in the top-N tuples of ALL FOUR quarters.
  * TUPLE OVERLAP = k-tuples in the top-N of ALL FOUR quarters (stricter).
Full-train chi2 + nominal p (df=3**k-1) reported for surviving tuples. The
"survive all 4 splits" rule is a non-parametric stringency filter that does NOT
rely on the (sparse, unreliable at high k) asymptotic p-value.

Outputs: kway_overlap.tsv (summary per k), kway_survivors.tsv (surviving genes /
tuples per k with chi2/p).
"""
import os, warnings, itertools
import numpy as np, pandas as pd
from scipy.stats import chi2 as chi2dist
warnings.filterwarnings("ignore")

DIR = os.path.dirname(os.path.abspath(__file__))
LANDMARK = 36.0   # LGG landmark (matches LGG 02_4split_discovery.py)
TOPN_PER_Q = 300          # top k-tuples kept per quarter (matches 02's 2-way)
M_UNIVERSE = 45           # reduced universe = top-M genes by 1-way chi2 (+ candidate_pool)
KRANGE = [2, 3, 4, 5]
SEED = 42

def landmark(t, e, T=LANDMARK):
    y = np.full(len(t), np.nan); y = np.where((e == 1) & (t <= T), 1, y); y = np.where(t > T, 0, y); return y

# ---- load TRAIN matrix, landmark, 4 quarters (identical setup to 02) ----
M = pd.read_csv(f"{DIR}/blca_train_matrix.tsv", sep="\t", index_col=0)
clin = M[["time", "event"]].copy()
feat_all = M.drop(columns=["time", "event"]).astype(int)
y_lm = landmark(clin.time.values, clin.event.values)
mask = ~np.isnan(y_lm)
tr_lm_idx = np.where(mask)[0]
y = y_lm[mask].astype(int)
print(f"Landmark train: n={len(tr_lm_idx)}  poor={int(y.sum())}  good={int((1 - y).sum())}")

rng = np.random.default_rng(SEED)
ipos = np.where(y == 1)[0]; ineg = np.where(y == 0)[0]
rng.shuffle(ipos); rng.shuffle(ineg)
def split4(a):
    n = len(a); q = n // 4; return a[:q], a[q:2*q], a[2*q:3*q], a[3*q:]
ipA, ipB, ipC, ipD = split4(ipos); inA, inB, inC, inD = split4(ineg)
QUARTERS = [np.concatenate([ip, ineg_]) for ip, ineg_ in
            [(ipA, inA), (ipB, inB), (ipC, inC), (ipD, inD)]]
print("quarter sizes:", [len(q) for q in QUARTERS])

# MAF filter (same as 02)
F = feat_all.iloc[tr_lm_idx].values.astype(np.int8)
keep = np.array([(F[:, j] > 0).sum() >= max(3, int(0.05 * len(F))) and
                 (F[:, j] > 0).sum() <= len(F) - 3 for j in range(F.shape[1])])
F = F[:, keep]; feat_names = np.array(feat_all.columns[keep].tolist())
print(f"After MAF filter: {F.shape[1]} features")

# ---- 1-way chi2 (df=2) on full landmark-train -> reduced universe ----
def chi2_1way(Fm, yv):
    # Fm: (n_features, n_samples) in {0,1,2}
    pcf = yv.mean(); eps = 1e-12; chi = np.zeros(Fm.shape[0])
    for k in range(3):
        Ik = (Fm == k)
        Ct = Ik.sum(1); Cc = (Ik * yv).sum(1); Cd = Ct - Cc
        Ec = Ct * pcf; Ed = Ct * (1 - pcf)
        chi += (Cc - Ec) ** 2 / (Ec + eps) + (Cd - Ed) ** 2 / (Ed + eps)
    return chi

chi_full = chi2_1way(F.T, y)
top1 = set(np.argsort(-chi_full)[:M_UNIVERSE].tolist())
# add candidate_pool genes if present
try:
    cp = pd.read_csv(f"{DIR}/candidate_pool.tsv", sep="\t")
    cp_genes = set(cp["gene"].astype(str))
    name_to_idx = {n: i for i, n in enumerate(feat_names)}
    for g in cp_genes:
        if g in name_to_idx: top1.add(name_to_idx[g])
except Exception as e:
    print("candidate_pool not merged:", e)
uni = sorted(top1)
G = F[:, uni].astype(np.int8)          # (n_landmark, U) genotypes in {0,1,2}
uni_names = feat_names[uni]
U = len(uni)
print(f"Reduced universe: U={U} genes (top-{M_UNIVERSE} 1-way + candidate_pool)\n")

# ---- vectorised k-way chi2 over a set of tuples, given sample subset ----
def kway_chi2(tuples, samp_idx):
    """tuples: (T,k) int gene indices into the universe. samp_idx: sample rows.
    Returns chi2 (T,) for phenotype association, df=3**k-1."""
    k = tuples.shape[1]; C = 3 ** k
    Gs = G[samp_idx]                    # (n, U)
    ys = y[samp_idx].astype(bool)
    n = len(samp_idx); pcf = ys.mean(); eps = 1e-12
    pow3 = (3 ** np.arange(k)).astype(np.int64)
    out = np.empty(len(tuples))
    B = max(1, 20_000_000 // C)         # tuple batch so B*C stays bounded
    case_rows = np.where(ys)[0]; ctrl_rows = np.where(~ys)[0]
    for s in range(0, len(tuples), B):
        Tb = tuples[s:s + B]; b = len(Tb)
        codes = (Gs[:, Tb].astype(np.int64) * pow3).sum(2)   # (n, b) joint category
        # per-tuple contingency via offset bincount
        offs = np.arange(b) * C
        def counts(rows):
            flat = (codes[rows] + offs).ravel()
            return np.bincount(flat, minlength=b * C).reshape(b, C).astype(np.float64)
        cc = counts(case_rows); cd = counts(ctrl_rows)
        tot = cc + cd; Ec = tot * pcf; Ed = tot * (1 - pcf)
        chi = np.where(tot > 0, (cc - Ec) ** 2 / (Ec + eps) + (cd - Ed) ** 2 / (Ed + eps), 0.0).sum(1)
        out[s:s + b] = chi
    return out

# ---- run k=2..5 with a MULTIPLICITY-FAIR cross-order metric ----
# Problem with a fixed top-N-tuples cutoff: each gene sits in C(U-1,k-1) tuples,
# so higher k gives a gene exponentially more chances to appear -> gene overlap
# inflates with k for purely combinatorial reasons, not biology.
#
# Fair fix: rank GENES, not tuples. Per quarter, score each gene by the best
# (max) k-way chi2 of any tuple containing it, take the top-T genes, then
# intersect the top-T gene sets across all 4 splits. T (a gene budget) is held
# constant across k, so "does higher order pick a MORE reproducible subset of the
# same T-gene budget?" is a fair question. Reduces to 1-way when k=1.
TGRID = [8, 12, 16, 20, 24]
summary = []
all_idx = np.arange(len(tr_lm_idx))
for k in KRANGE:
    tuples = np.array(list(itertools.combinations(range(U), k)), dtype=np.int32)
    df_k = 3 ** k - 1
    q_gene_rank = []                      # per quarter: genes sorted by max-containing chi2 (desc)
    for q in QUARTERS:
        chi = kway_chi2(tuples, q)
        gscore = np.full(U, -np.inf)
        for j in range(k):                # gene's score = max chi2 over tuples containing it
            np.maximum.at(gscore, tuples[:, j], chi)
        q_gene_rank.append(np.argsort(-gscore))
    for T in TGRID:
        per_q = [set(rank[:T].tolist()) for rank in q_gene_rank]
        ov = sorted(set.intersection(*per_q))
        summary.append(dict(k=k, df=df_k, n_tuples=len(tuples), topT_genes=T,
                            exp_count_per_cell=round(len(tr_lm_idx) / (3 ** k), 3),
                            n_overlap=len(ov), reproducibility=round(len(ov) / T, 3),
                            overlap_genes=",".join(uni_names[ov])))
    sel = {r["topT_genes"]: r for r in summary if r["k"] == k}
    print(f"k={k}  df={df_k:>3}  exp/cell={len(tr_lm_idx)/(3**k):5.2f}  |  "
          + "  ".join(f"T{t}={sel[t]['n_overlap']}/{t}" for t in TGRID)
          + f"  | @T20: {sel[20]['overlap_genes'] or '(none)'}")

S = pd.DataFrame(summary)
S.to_csv(f"{DIR}/kway_overlap.tsv", sep="\t", index=False)
print("\nreproducibility = fraction of each quarter's top-T genes shared by ALL 4 splits")
print("(fair across k: T-gene budget held constant, gene-ranked not tuple-ranked)")
print("\nsaved -> kway_overlap.tsv")
