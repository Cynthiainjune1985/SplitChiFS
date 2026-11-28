"""STEP 3 -- bootstrap stability of the 4-split epistatic discovery (TRAIN ONLY).

Port of redo_feature_selection/Bueno_bootstrap_stable_21/01_bootstrap_stability.py.
The ONLY structural change: the input matrix (blca_train_matrix.tsv) is already
the 256 TRAIN cases, so bootstraps resample from ALL of its rows -- there is no
second 80/20 split and the unseen 20% is never present.

For each of N_BOOTSTRAP resamples (with replacement) of the train cases, re-run
the full 4-split 1-way/2-way epistatic discovery and record the FULL UNION and
SOFT UNION. A gene's stability = fraction of bootstraps it appears in.

Outputs:
  stability_table.tsv, feature_sets_per_bootstrap.json, bootstrap_runs.log
"""
import os, json, time, warnings
import numpy as np, pandas as pd, torch
from scipy.stats import chi2 as chi2dist
warnings.filterwarnings("ignore")

DIR = os.path.dirname(os.path.abspath(__file__))
MATRIX = f"{DIR}/blca_train_matrix.tsv"
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"
print(f"device: {DEVICE}")

LANDMARK = 36.0
TOPK_PER_Q_1WAY = 400
TOPK_PER_Q_2WAY = 300
SOFT_P = 0.05
N_BOOTSTRAP = 100
BOOTSTRAP_SEED = 12345

def annot(name): return name[4:] if name.startswith("EXP_") else name
def landmark_y(t, e, T=LANDMARK):
    y = np.full(len(t), np.nan); y = np.where((e == 1) & (t <= T), 1, y); y = np.where(t > T, 0, y); return y

M = pd.read_csv(MATRIX, sep="\t", index_col=0)
clin_tr = M[["time", "event"]].copy().reset_index(drop=True)
feat_tr_full = M.drop(columns=["time", "event"]).astype(int).values.astype(np.int8)
feat_names_full = M.drop(columns=["time", "event"]).columns.tolist()
N_TRAIN = len(M)
print(f"TRAIN matrix: n_samples={N_TRAIN}  n_features={len(feat_names_full)} (all rows resampled)")

def chi2_1way(F, y):
    Nfeat, Nsam = F.shape; pcf = float(y.sum()) / Nsam if Nsam else 0.5
    F_t = torch.from_numpy(F).to(DEVICE).float(); y_t = torch.from_numpy(y.astype(np.float32)).to(DEVICE)
    chi = torch.zeros(Nfeat, device=DEVICE)
    for k in range(3):
        Ik = (F_t == k).float(); Ct = Ik.sum(dim=1); Cc = Ik @ y_t; Cd = Ct - Cc
        Ec = Ct * pcf; Ed = Ct * (1 - pcf); eps = 1e-12
        chi += (Cc - Ec) ** 2 / (Ec + eps) + (Cd - Ed) ** 2 / (Ed + eps)
    return chi.cpu().numpy()
def build_M(geno, ph):
    N_snp, N_sam = geno.shape; g_t = torch.from_numpy(geno).to(DEVICE)
    I0 = (g_t == 0).to(torch.uint8); I1 = (g_t == 1).to(torch.uint8); I2 = (g_t == 2).to(torch.uint8)
    Mv = torch.stack([I0, I1, I2], dim=2).permute(1, 0, 2).float()
    yc = torch.from_numpy(ph.astype(np.float32)).to(DEVICE); yt = torch.ones(N_sam, device=DEVICE)
    pcf = float(ph.sum()) / float(len(ph)) if len(ph) else 0.5
    return Mv, yc, yt, pcf, N_sam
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
        idx_rows = torch.stack([bi.view(B, 1).expand(B, K), torch.arange(K, device=DEVICE).view(1, K).expand(B, K)], dim=2).view(-1, 2).to(torch.int32)
        ci = torch.cat([top_idx, idx_rows], dim=0); top_chi, sel = torch.topk(cand, topN_eff); top_idx = ci[sel]; done = end
    return top_idx.cpu().numpy(), top_chi.cpu().numpy()
def all_pairs_chi2_only(Mv, yc, yt, pcf, Nsam, snp_idx):
    K = len(snp_idx)
    if K < 2: return np.zeros(0), np.zeros((0, 2), dtype=np.int32)
    idx = torch.as_tensor(snp_idx, dtype=torch.long, device=DEVICE)
    sub = Mv.index_select(1, idx); M_local = sub.reshape(Nsam, 3 * K).contiguous()
    BATCH = 256; done = 0; ii = torch.arange(K, device=DEVICE); all_chi = []; all_i = []; all_j = []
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
            all_chi.append(chi[br, jr].cpu().numpy()); all_i.append(bi[br].cpu().numpy().astype(np.int32)); all_j.append(jr.cpu().numpy().astype(np.int32))
        done = end
    if not all_chi: return np.zeros(0), np.zeros((0, 2), dtype=np.int32)
    return np.concatenate(all_chi), np.column_stack([np.concatenate(all_i), np.concatenate(all_j)])

def discover_one_bootstrap(boot_rows, rng):
    t_b = clin_tr.iloc[boot_rows].time.values; e_b = clin_tr.iloc[boot_rows].event.values
    y = landmark_y(t_b, e_b); keep = ~np.isnan(y)
    if keep.sum() < 40: return None
    y_lm = y[keep].astype(int); F_lm = feat_tr_full[boot_rows][keep]
    if y_lm.sum() < 8 or (1 - y_lm).sum() < 8: return None
    ipos2 = np.where(y_lm == 1)[0]; ineg2 = np.where(y_lm == 0)[0]
    if len(ipos2) < 4 or len(ineg2) < 4: return None
    rng.shuffle(ipos2); rng.shuffle(ineg2)
    def split4(arr): n = len(arr); q = n // 4; return arr[:q], arr[q:2*q], arr[2*q:3*q], arr[3*q:]
    ipA, ipB, ipC, ipD = split4(ipos2); inA, inB, inC, inD = split4(ineg2)
    qA = np.concatenate([ipA, inA]); qB = np.concatenate([ipB, inB]); qC = np.concatenate([ipC, inC]); qD = np.concatenate([ipD, inD])
    if min(len(qA), len(qB), len(qC), len(qD)) < 8: return None
    n_lm = len(F_lm); cnt_nz = (F_lm > 0).sum(axis=0); minc = max(3, int(0.05 * n_lm))
    keep_g = (cnt_nz >= minc) & (cnt_nz <= n_lm - 3)
    F = F_lm[:, keep_g].astype(np.int8); feat_names = [feat_names_full[i] for i in np.where(keep_g)[0]]
    if F.shape[1] < 50: return None
    F_T = F.T
    chiA = chi2_1way(F_T[:, qA], y_lm[qA]); chiB = chi2_1way(F_T[:, qB], y_lm[qB])
    chiC = chi2_1way(F_T[:, qC], y_lm[qC]); chiD = chi2_1way(F_T[:, qD], y_lm[qD]); chi_full = chi2_1way(F_T, y_lm)
    sA = set(np.argsort(-chiA)[:TOPK_PER_Q_1WAY].tolist()); sB = set(np.argsort(-chiB)[:TOPK_PER_Q_1WAY].tolist())
    sC = set(np.argsort(-chiC)[:TOPK_PER_Q_1WAY].tolist()); sD = set(np.argsort(-chiD)[:TOPK_PER_Q_1WAY].tolist())
    ov_1way_idx = sorted(sA & sB & sC & sD)
    p_1way = chi2dist.sf(chi_full[ov_1way_idx], df=2) if ov_1way_idx else np.zeros(0)
    Mv_A, yc_A, yt_A, pcf_A, N_A = build_M(F_T[:, qA].astype(np.int8), y_lm[qA])
    Mv_B, yc_B, yt_B, pcf_B, N_B = build_M(F_T[:, qB].astype(np.int8), y_lm[qB])
    Mv_C, yc_C, yt_C, pcf_C, N_C = build_M(F_T[:, qC].astype(np.int8), y_lm[qC])
    Mv_D, yc_D, yt_D, pcf_D, N_D = build_M(F_T[:, qD].astype(np.int8), y_lm[qD])
    Mv_full, yc_full, yt_full, pcf_full, N_full = build_M(F_T.astype(np.int8), y_lm)
    K = F.shape[1]
    pqA, _ = topN_2way(Mv_A, yc_A, yt_A, pcf_A, N_A, K, TOPK_PER_Q_2WAY)
    pqB, _ = topN_2way(Mv_B, yc_B, yt_B, pcf_B, N_B, K, TOPK_PER_Q_2WAY)
    pqC, _ = topN_2way(Mv_C, yc_C, yt_C, pcf_C, N_C, K, TOPK_PER_Q_2WAY)
    pqD, _ = topN_2way(Mv_D, yc_D, yt_D, pcf_D, N_D, K, TOPK_PER_Q_2WAY)
    def pair_set(arr): return set((int(min(r[0], r[1])), int(max(r[0], r[1]))) for r in arr)
    ov_pairs = sorted(pair_set(pqA) & pair_set(pqB) & pair_set(pqC) & pair_set(pqD))
    pair_feats = sorted(set(i for p in ov_pairs for i in p))
    if ov_pairs:
        chi_a, idx_a = all_pairs_chi2_only(Mv_full, yc_full, yt_full, pcf_full, N_full, pair_feats)
        pmap = {(pair_feats[int(idx_a[k, 0])], pair_feats[int(idx_a[k, 1])]): k for k in range(len(idx_a))}
        soft_pairs = []
        for (i, j) in ov_pairs:
            k = pmap.get((i, j)) or pmap.get((j, i))
            if k is None: continue
            c = float(chi_a[k]); p = float(chi2dist.sf(c, df=8)); soft_pairs.append((i, j, c, p))
    else:
        soft_pairs = []
    full_1way = [annot(feat_names[i]) for i in ov_1way_idx]
    soft_1way = [annot(feat_names[i]) for i, p in zip(ov_1way_idx, p_1way) if p < SOFT_P]
    full_2way = sorted(set(annot(feat_names[i]) for p in ov_pairs for i in p))
    soft_2way = sorted(set(annot(feat_names[i]) for (i, j, c, p) in soft_pairs if p < SOFT_P for i in (i, j)))
    return dict(full_1way=full_1way, soft_1way=soft_1way, full_2way=full_2way, soft_2way=soft_2way,
                full_union=sorted(set(full_1way + full_2way)), soft_union=sorted(set(soft_1way + soft_2way)),
                n_landmark=int(len(y_lm)), n_features=int(F.shape[1]))

rng_master = np.random.default_rng(BOOTSTRAP_SEED)
records = []; ok_count = 0; skip_count = 0; log_lines = []; t0 = time.time()
for b in range(N_BOOTSTRAP):
    boot_rows = rng_master.choice(N_TRAIN, size=N_TRAIN, replace=True)
    rng_b = np.random.default_rng(BOOTSTRAP_SEED + b + 1)
    try:
        out = discover_one_bootstrap(boot_rows, rng_b)
    except Exception as ex:
        out = None; log_lines.append(f"[B{b:03d}] EXC {ex}")
    if out is None:
        skip_count += 1; log_lines.append(f"[B{b:03d}] SKIP"); continue
    ok_count += 1; out["bootstrap_id"] = b; records.append(out)
    if (b + 1) % 10 == 0 or b == 0:
        el = time.time() - t0; rate = (b + 1) / el; eta = (N_BOOTSTRAP - (b + 1)) / rate
        print(f"  [B{b+1:03d}/{N_BOOTSTRAP}] full_union={len(out['full_union'])} soft_union={len(out['soft_union'])} elapsed={el:.0f}s eta={eta:.0f}s")
print(f"\nDone. ok={ok_count} skip={skip_count} total={N_BOOTSTRAP} elapsed={time.time()-t0:.0f}s")

with open(f"{DIR}/feature_sets_per_bootstrap.json", "w") as f: json.dump(records, f)
with open(f"{DIR}/bootstrap_runs.log", "w") as f:
    f.write(f"BOOTSTRAP_SEED={BOOTSTRAP_SEED} N_BOOTSTRAP={N_BOOTSTRAP}\nok={ok_count} skip={skip_count}\n" + "\n".join(log_lines))

def freq_table(records, key):
    cnt = {}
    for r in records:
        for g in r[key]: cnt[g] = cnt.get(g, 0) + 1
    return cnt
cnt_full = freq_table(records, "full_union"); cnt_soft = freq_table(records, "soft_union")
cnt_1way = freq_table(records, "full_1way"); cnt_2way = freq_table(records, "full_2way")
cnt_1soft = freq_table(records, "soft_1way"); cnt_2soft = freq_table(records, "soft_2way")
all_genes = sorted(set(cnt_full) | set(cnt_soft))
rows = [dict(gene=g, freq_full_union=cnt_full.get(g, 0) / ok_count, freq_soft_union=cnt_soft.get(g, 0) / ok_count,
            freq_full_1way=cnt_1way.get(g, 0) / ok_count, freq_full_2way=cnt_2way.get(g, 0) / ok_count,
            freq_soft_1way=cnt_1soft.get(g, 0) / ok_count, freq_soft_2way=cnt_2soft.get(g, 0) / ok_count) for g in all_genes]
df = pd.DataFrame(rows).sort_values("freq_full_union", ascending=False)
df.to_csv(f"{DIR}/stability_table.tsv", sep="\t", index=False)
print(f"saved -> stability_table.tsv ({len(df)} genes)")
print("\n--- Stability summary (full_union freq) ---")
for thr in (0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90):
    print(f"  freq >= {thr:.2f} -> {(df.freq_full_union >= thr).sum()} genes")
print("\n--- Top 30 by full_union frequency ---")
print(df.head(30).to_string(index=False))
