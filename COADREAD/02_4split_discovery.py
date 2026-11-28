"""STEP 2 -- four-split, 1-way/2-way epistatic chi2 discovery (TRAIN ONLY).

Faithful port of the manuscript's discovery framework
(redo_feature_selection/MESOMICS_cleanrun_discovery_48/01_4split_discovery.py),
adapted to a single cohort:

  * Input is ALREADY the 256 train cases (blca_train_matrix.tsv). There is NO
    second internal split here -- the unseen 20% is not present in this file, so
    discovery uses only training data.
  * 12-month landmark binarization on the train cases.
  * Stratified 4-quarter partition of the landmark train set.
  * MAF filter on tertile features.
  * 1-WAY: GPU chi2 (df=2) per quarter, top-400/quarter, intersect 4 ways.
  * 2-WAY (epistatic): GPU chi2 (df=8) on gene pairs per quarter, top-300/quarter,
    unique genes intersected 4 ways.
  * Combined (full train) chi2 for each survivor, soft filter raw P<0.05.
  * SOFT UNION = soft-1way genes  U  genes in soft-significant 2-way pairs.

Outputs:
  feature_sets.txt, combined_chi2.tsv, .signature_lists.py
"""
import os, warnings
import numpy as np, pandas as pd, torch
from scipy.stats import chi2 as chi2dist
warnings.filterwarnings("ignore")

DIR = os.path.dirname(os.path.abspath(__file__))
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"
LANDMARK = 36.0
TOPK_PER_Q_1WAY = 400
TOPK_PER_Q_2WAY = 300
SOFT_P = 0.05
SEED = 42

def annot(name):
    return name[4:] if name.startswith("EXP_") else name
def landmark(t, e, T=LANDMARK):
    y = np.full(len(t), np.nan); y = np.where((e == 1) & (t <= T), 1, y); y = np.where(t > T, 0, y); return y

# ---- load TRAIN matrix (already train-only) ----
M = pd.read_csv(f"{DIR}/blca_train_matrix.tsv", sep="\t", index_col=0)
clin = M[["time", "event"]].copy()
feat_all = M.drop(columns=["time", "event"]).astype(int)
print(f"TRAIN matrix: n_samples={len(M)}  n_features={feat_all.shape[1]}  events={int(clin.event.sum())}")

# 12-mo landmark on ALL train cases (no further holdout)
y_lm = landmark(clin.time.values, clin.event.values)
mask = ~np.isnan(y_lm)
tr_lm_idx = np.where(mask)[0]
y_tr_lm = y_lm[mask].astype(int)
print(f"Landmark train: n={len(tr_lm_idx)}  poor={int(y_tr_lm.sum())}  good={int((1 - y_tr_lm).sum())}")

# stratified 4-quarter partition
rng = np.random.default_rng(SEED)
ipos2 = np.where(y_tr_lm == 1)[0]; ineg2 = np.where(y_tr_lm == 0)[0]
rng.shuffle(ipos2); rng.shuffle(ineg2)
def split4(arr):
    n = len(arr); q = n // 4; return arr[:q], arr[q:2*q], arr[2*q:3*q], arr[3*q:]
ipA, ipB, ipC, ipD = split4(ipos2); inA, inB, inC, inD = split4(ineg2)
hA = np.concatenate([ipA, inA]); hB = np.concatenate([ipB, inB])
hC = np.concatenate([ipC, inC]); hD = np.concatenate([ipD, inD])
print(f"quarter sizes: A={len(hA)} B={len(hB)} C={len(hC)} D={len(hD)}")

# MAF filter on landmark-train tertile features
F = feat_all.iloc[tr_lm_idx].values.astype(np.int8)
keep = np.array([(F[:, j] > 0).sum() >= max(3, int(0.05 * len(F))) and
                 (F[:, j] > 0).sum() <= len(F) - 3 for j in range(F.shape[1])])
F = F[:, keep]; feat_names = feat_all.columns[keep].tolist(); F_T = F.T
print(f"After MAF filter: {F.shape[1]} features\n")

# ====== 1-way ======
def chi2_1way(Fm, y):
    Nfeat, Nsam = Fm.shape; pcf = int(y.sum()) / Nsam
    F_t = torch.from_numpy(Fm).to(DEVICE).float()
    y_t = torch.from_numpy(y.astype(np.float32)).to(DEVICE)
    chi = torch.zeros(Nfeat, device=DEVICE)
    for k in range(3):
        Ik = (F_t == k).float()
        Ct = Ik.sum(dim=1); Cc = Ik @ y_t; Cd = Ct - Cc
        Ec = Ct * pcf; Ed = Ct * (1 - pcf); eps = 1e-12
        chi += (Cc - Ec) ** 2 / (Ec + eps) + (Cd - Ed) ** 2 / (Ed + eps)
    return chi.cpu().numpy()

print("--- 1-way 4-split scan ---")
chiA = chi2_1way(F_T[:, hA].astype(np.int8), y_tr_lm[hA])
chiB = chi2_1way(F_T[:, hB].astype(np.int8), y_tr_lm[hB])
chiC = chi2_1way(F_T[:, hC].astype(np.int8), y_tr_lm[hC])
chiD = chi2_1way(F_T[:, hD].astype(np.int8), y_tr_lm[hD])
chi_full = chi2_1way(F_T.astype(np.int8), y_tr_lm)
sA = set(np.argsort(-chiA)[:TOPK_PER_Q_1WAY].tolist())
sB = set(np.argsort(-chiB)[:TOPK_PER_Q_1WAY].tolist())
sC = set(np.argsort(-chiC)[:TOPK_PER_Q_1WAY].tolist())
sD = set(np.argsort(-chiD)[:TOPK_PER_Q_1WAY].tolist())
ov_1way = sorted(sA & sB & sC & sD)
chi_ov = chi_full[ov_1way]; p_ov = chi2dist.sf(chi_ov, df=2)
order = np.argsort(p_ov)
F_1WAY = [feat_names[ov_1way[i]] for i in order]
P_1WAY = p_ov[order]; CHI_1WAY = chi_ov[order]
print(f"  Overlap-survived 1-way: n={len(F_1WAY)}")

# ====== 2-way (epistatic) ======
def build_M(geno, ph):
    N_snp, N_sam = geno.shape
    g_t = torch.from_numpy(geno).to(DEVICE)
    I0 = (g_t == 0).to(torch.uint8); I1 = (g_t == 1).to(torch.uint8); I2 = (g_t == 2).to(torch.uint8)
    Mt = torch.stack([I0, I1, I2], dim=2).permute(1, 0, 2).reshape(N_sam, 3 * N_snp).contiguous().float()
    yc = torch.from_numpy(ph.astype(np.float32)).to(DEVICE); yt = torch.ones(N_sam, device=DEVICE)
    pcf = float(ph.sum()) / float(len(ph))
    return Mt.view(N_sam, N_snp, 3), yc, yt, pcf, N_sam
def topN_2way(Mv, yc, yt, pcf, Nsam, K, topN):
    M_local = Mv.reshape(Nsam, 3 * K).contiguous(); nP = K * (K - 1) // 2; topN_eff = min(topN, nP)
    top_chi = torch.full((topN_eff,), -1.0, device=DEVICE); top_idx = torch.zeros((topN_eff, 2), device=DEVICE, dtype=torch.int32)
    BATCH = 256; done = 0; ii = torch.arange(K, device=DEVICE)
    while done < K:
        end = min(done + BATCH, K); B = end - done; bi = ii[done:end]; Ii = Mv[:, bi, :]
        Vc = Ii * yc.view(Nsam, 1, 1); Va = Ii * yt.view(Nsam, 1, 1)
        Cc = (Vc.permute(1, 2, 0).reshape(B * 3, Nsam) @ M_local).view(B, 3, K, 3)
        Ct = (Va.permute(1, 2, 0).reshape(B * 3, Nsam) @ M_local).view(B, 3, K, 3); Cd = Ct - Cc
        Cc = Cc.permute(0, 1, 3, 2).reshape(B, 9, K); Cd = Cd.permute(0, 1, 3, 2).reshape(B, 9, K)
        R = Cc + Cd; Ec = R * pcf; Et = R * (1 - pcf); eps = 1e-12
        chi = ((Cc - Ec) ** 2 / (Ec + eps) + (Cd - Et) ** 2 / (Et + eps)).sum(dim=1)
        valid = torch.arange(K, device=DEVICE).view(1, K) > bi.view(B, 1)
        chi = torch.where(valid, chi, torch.full_like(chi, -1.0))
        cand = torch.cat([top_chi, chi.view(-1)])
        idx_rows = torch.stack([bi.view(B, 1).expand(B, K), torch.arange(K, device=DEVICE).view(1, K).expand(B, K)],
                               dim=2).view(-1, 2).to(torch.int32)
        ci = torch.cat([top_idx, idx_rows], dim=0); top_chi, sel = torch.topk(cand, topN_eff); top_idx = ci[sel]; done = end
    return top_idx.cpu().numpy(), top_chi.cpu().numpy()
def all_pairs_chi2(Mv, yc, yt, pcf, Nsam, snp_idx):
    K = len(snp_idx)
    idx = torch.as_tensor(snp_idx, dtype=torch.long, device=DEVICE)
    sub = Mv.index_select(1, idx); M_local = sub.reshape(Nsam, 3 * K).contiguous()
    BATCH = 256; done = 0; ii = torch.arange(K, device=DEVICE)
    all_chi = []; all_i = []; all_j = []
    while done < K:
        end = min(done + BATCH, K); B = end - done; bi = ii[done:end]; Ii = sub[:, bi, :]
        Vc = Ii * yc.view(Nsam, 1, 1); Va = Ii * yt.view(Nsam, 1, 1)
        Cc = (Vc.permute(1, 2, 0).reshape(B * 3, Nsam) @ M_local).view(B, 3, K, 3)
        Ct = (Va.permute(1, 2, 0).reshape(B * 3, Nsam) @ M_local).view(B, 3, K, 3); Cd = Ct - Cc
        Cc = Cc.permute(0, 1, 3, 2).reshape(B, 9, K); Cd = Cd.permute(0, 1, 3, 2).reshape(B, 9, K)
        R = Cc + Cd; Ec = R * pcf; Et = R * (1 - pcf); eps = 1e-12
        chi = ((Cc - Ec) ** 2 / (Ec + eps) + (Cd - Et) ** 2 / (Et + eps)).sum(dim=1)
        valid = torch.arange(K, device=DEVICE).view(1, K) > bi.view(B, 1)
        br, jr = torch.nonzero(valid, as_tuple=True)
        if br.numel():
            all_chi.append(chi[br, jr].cpu().numpy())
            all_i.append(bi[br].cpu().numpy().astype(np.int32))
            all_j.append(jr.cpu().numpy().astype(np.int32))
        done = end
    return (np.concatenate(all_chi), np.column_stack([np.concatenate(all_i), np.concatenate(all_j)]))

print("\n--- 2-way (epistatic) 4-split scan ---")
Mv_A, yc_A, yt_A, pcf_A, N_A = build_M(F_T[:, hA].astype(np.int8), y_tr_lm[hA])
Mv_B, yc_B, yt_B, pcf_B, N_B = build_M(F_T[:, hB].astype(np.int8), y_tr_lm[hB])
Mv_C, yc_C, yt_C, pcf_C, N_C = build_M(F_T[:, hC].astype(np.int8), y_tr_lm[hC])
Mv_D, yc_D, yt_D, pcf_D, N_D = build_M(F_T[:, hD].astype(np.int8), y_tr_lm[hD])
Mv_full, yc_full, yt_full, pcf_full, N_full = build_M(F_T.astype(np.int8), y_tr_lm)
K = F_T.shape[0]
qA, _ = topN_2way(Mv_A, yc_A, yt_A, pcf_A, N_A, K, TOPK_PER_Q_2WAY)
qB, _ = topN_2way(Mv_B, yc_B, yt_B, pcf_B, N_B, K, TOPK_PER_Q_2WAY)
qC, _ = topN_2way(Mv_C, yc_C, yt_C, pcf_C, N_C, K, TOPK_PER_Q_2WAY)
qD, _ = topN_2way(Mv_D, yc_D, yt_D, pcf_D, N_D, K, TOPK_PER_Q_2WAY)
sA = set(); sB = set(); sC = set(); sD = set()
for r in qA: sA.update(r.tolist())
for r in qB: sB.update(r.tolist())
for r in qC: sC.update(r.tolist())
for r in qD: sD.update(r.tolist())
ov_2way = sorted(sA & sB & sC & sD)
F_2WAY = [feat_names[i] for i in ov_2way]
print(f"  Overlap-survived 2-way unique genes: n={len(F_2WAY)}")

chi_a, idx_a = all_pairs_chi2(Mv_full, yc_full, yt_full, pcf_full, N_full, ov_2way)
p_a = chi2dist.sf(chi_a, df=8)
pair_order = np.argsort(p_a)
pairs_sorted = []
for k in pair_order:
    i, j = int(idx_a[k, 0]), int(idx_a[k, 1])
    pairs_sorted.append((F_2WAY[i], F_2WAY[j], float(chi_a[k]), float(p_a[k])))

# ====== soft significance ======
soft_1way_genes = []; soft_1way_chi = []; soft_1way_p = []
for f, c, p in zip(F_1WAY, CHI_1WAY, P_1WAY):
    if p < SOFT_P:
        soft_1way_genes.append(annot(f)); soft_1way_chi.append(float(c)); soft_1way_p.append(float(p))
soft_2way_pairs = [(g1, g2, c, p) for g1, g2, c, p in pairs_sorted if p < SOFT_P]
soft_2way_set = set()
for g1, g2, _, _ in soft_2way_pairs:
    soft_2way_set.add(annot(g1)); soft_2way_set.add(annot(g2))
soft_2way_genes = sorted(soft_2way_set)
soft_union = sorted(set(soft_1way_genes + soft_2way_genes))
full_set = sorted(set([annot(g) for g in F_1WAY] + [annot(g) for g in F_2WAY]))
print(f"  Soft 1-way (P<{SOFT_P}): {len(soft_1way_genes)}")
print(f"  Soft 2-way pairs (P<{SOFT_P}): {len(soft_2way_pairs)}  -> unique genes: {len(soft_2way_genes)}")
print(f"  SOFT UNION: {len(soft_union)}   FULL set: {len(full_set)}")

# ====== outputs ======
with open(f"{DIR}/feature_sets.txt", "w") as f:
    f.write("TCGA-BLCA 4-SPLIT EPISTATIC DISCOVERY (train only)\n")
    f.write(f"train n={len(M)}, landmark n={len(tr_lm_idx)} (poor={int(y_tr_lm.sum())}, good={int((1-y_tr_lm).sum())})\n\n")
    f.write(f"=== 1-WAY OVERLAP-SURVIVED (n={len(F_1WAY)}), sorted by raw P (df=2) ===\n")
    f.write(f"{'Rank':>4} {'Gene':<18} {'chi2':>7} {'raw_P':>12} {'soft':>5}\n")
    for r, (g, c, p) in enumerate(zip(F_1WAY, CHI_1WAY, P_1WAY)):
        f.write(f"{r+1:>4} {annot(g):<18} {c:>7.2f} {p:>12.3e} {'*' if p<SOFT_P else ' ':>5}\n")
    f.write(f"\n  -> {len(soft_1way_genes)}/{len(F_1WAY)} pass raw P<{SOFT_P}\n\n")
    f.write(f"=== 2-WAY (epistatic) OVERLAP-SURVIVED unique genes (n={len(F_2WAY)}) ===\n")
    f.write(f"{'Rank':>4} {'Gene1':<16} x {'Gene2':<16} {'chi2':>7} {'raw_P':>12} {'soft':>5}\n")
    for r, (g1, g2, c, p) in enumerate(pairs_sorted):
        f.write(f"{r+1:>4} {annot(g1):<16} x {annot(g2):<16} {c:>7.2f} {p:>12.3e} {'*' if p<SOFT_P else ' ':>5}\n")
    f.write(f"\n  -> {len(soft_2way_pairs)}/{len(pairs_sorted)} pairs pass raw P<{SOFT_P}\n")
    f.write(f"  -> unique genes: {len(soft_2way_genes)} ({', '.join(soft_2way_genes)})\n\n")
    f.write(f"=== FULL UNION ({len(full_set)} genes) ===\n{', '.join(full_set)}\n\n")
    f.write(f"=== SOFT 1-WAY ({len(soft_1way_genes)}) ===\n{', '.join(soft_1way_genes)}\n\n")
    f.write(f"=== SOFT 2-WAY ({len(soft_2way_genes)}) ===\n{', '.join(soft_2way_genes)}\n\n")
    f.write(f"=== SOFT UNION ({len(soft_union)}) * ===\n{', '.join(soft_union)}\n")
print(f"\nsaved -> feature_sets.txt")

rows = []
for g, c, p in zip(F_1WAY, CHI_1WAY, P_1WAY):
    rows.append({"feature": annot(g), "kind": "1-way", "chi2": c, "raw_P": p, "soft_significant": p < SOFT_P})
for g1, g2, c, p in pairs_sorted:
    rows.append({"feature": f"{annot(g1)} x {annot(g2)}", "kind": "2-way pair", "chi2": c, "raw_P": p, "soft_significant": p < SOFT_P})
pd.DataFrame(rows).to_csv(f"{DIR}/combined_chi2.tsv", sep="\t", index=False)

with open(f"{DIR}/.signature_lists.py", "w") as f:
    f.write("# Auto-generated by 02_4split_discovery.py (TCGA-BLCA, train only)\n")
    f.write(f"SOFT_1WAY = {soft_1way_genes!r}\n")
    f.write(f"SOFT_2WAY = {soft_2way_genes!r}\n")
    f.write(f"SOFT_UNION = {soft_union!r}\n")
    f.write(f"FULL_SET = {full_set!r}\n")
print("saved -> combined_chi2.tsv, .signature_lists.py")
