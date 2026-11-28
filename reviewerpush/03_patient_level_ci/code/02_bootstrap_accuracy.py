"""STEP 02 -- patient-level confidence intervals for every external-discrimination comparison.

    python 02_bootstrap_accuracy.py            (B=2000 by default; B=... to change)

WHAT THE PACKAGE'S INTERVALS ARE.  output/bootstrap_ci.md and the Wilcoxon tests in the canonical
dissociation resample CANCERS: each arm's external C is a fixed number and the 19 arms are the
sampling units. That answers "would the pan-cancer mean hold up in a different set of tumour
types?" It does not propagate the sampling error in each C -- a 39-patient cohort and a
3,409-patient cohort count as equally precise.

WHAT THIS ADDS.  A stratified patient bootstrap. In each replicate, patients are resampled with
replacement WITHIN each external cohort, and the SAME resample is used for every panel scored on
that cohort, so every comparison stays paired. The concordance index is recomputed exactly on the
resample, using multiplicity weights so the GPU can do all replicates at once:

    C_b = sum_ij w_ib w_jb A_ij K_ij  /  sum_ij w_ib w_jb A_ij

    A_ij = 1 if patient i is observed to fail first: e_i = 1 and (T_i < T_j, or T_i = T_j and e_j = 0)
    K_ij = 1 if s_i > s_j, 0.5 if s_i = s_j, else 0

which is lifelines.concordance_index(T, -s, e) on the resampled data, tie rules included (checked
against lifelines on every panel x cohort at w = 1, see output/bootstrap_point_check.tsv).

Per replicate, each panel's per-arm C is the mean over that arm's gated external cohorts (the
package's definition of ext_C), and every comparison is recomputed from those. Three intervals
are reported side by side for each pan-cancer comparison:

  between-cancer   per-arm point estimates fixed, arms resampled      (what the package reports)
  patient-level    arms fixed, patients resampled within cohorts      (what a reviewer asks for)
  both levels      arms resampled AND patients resampled              (total uncertainty)

THE COHORT GATE IS APPLIED TO EVERY PANEL.  The package excludes KIRC/GSE29609 (median C < 0.5
across all panels) from the deployed panel's ext_C, but 03_canonical_dissociation.py and
deployed_vs_each_selector.py average the COMPARATOR panels over all cohorts, GSE29609 included. In
KIRC that compares a gated 0.731 with ungated comparator means near 0.58. Here the gate is applied
uniformly. The package's own (ungated-comparator) point estimates are reproduced alongside, so the
size of the correction is visible.

Inputs : output/patient_scores/<ARM>.pkl (step 01); the package's deployed_canonical.tsv,
         biology_all_panels.tsv and pathway4split_crossarm.tsv (panel identities and classes).
Outputs: output/accuracy_ci.tsv, output/accuracy_per_arm.tsv, output/bootstrap_point_check.tsv,
         output/accuracy_replicates.npz
"""
import os
import sys
import glob
import pickle
import warnings

import numpy as np
import pandas as pd
import torch
from scipy.stats import wilcoxon
from lifelines.utils import concordance_index

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "output")
PKG = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
B = int(os.environ.get("B", 2000))
SEED = 20261001
DEV = "cuda" if torch.cuda.is_available() else "cpu"
FS = ["LASSO-Cox", "Univariate-Cox", "Random-Forest", "RFE", "FBED", "SES"]
norm = lambda s: (str(s).lower().replace("-", "").replace("_", "")
                  .replace(" ", "").replace("(", "").replace(")", ""))


def selector_of(name):
    t = str(name)
    b = t.rsplit("-", 1)[0] if t.rsplit("-", 1)[-1].isdigit() else t
    return b if b in FS else None


def kind_from_name(nm):
    t = str(nm)
    if selector_of(t):
        return "FS-method"
    if t.startswith("pathway"):
        return "pathway-4split"
    if t.startswith("ours"):
        return "deployed"
    return None


def weighted_c(time, event, risks, W):
    """risks: (P, n) ; W: (n, B) multiplicity weights -> (P, B) concordance, exact."""
    t = torch.as_tensor(time, dtype=torch.float64, device=DEV)
    e = torch.as_tensor(event, dtype=torch.float64, device=DEV)
    Wt = torch.as_tensor(W, dtype=torch.float64, device=DEV)
    earlier = (t.view(-1, 1) < t.view(1, -1)) | ((t.view(-1, 1) == t.view(1, -1)) & (e.view(1, -1) == 0))
    A = (e.view(-1, 1) * earlier.double())
    den = (Wt * (A @ Wt)).sum(0)
    out = torch.empty((len(risks), Wt.shape[1]), dtype=torch.float64, device=DEV)
    for k, s in enumerate(risks):
        s = torch.as_tensor(s, dtype=torch.float64, device=DEV)
        K = (s.view(-1, 1) > s.view(1, -1)).double() + 0.5 * (s.view(-1, 1) == s.view(1, -1)).double()
        out[k] = (Wt * ((A * K) @ Wt)).sum(0) / den
    return out.cpu().numpy()


def pct(x, q):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(np.percentile(x, q)) if len(x) else np.nan


def boot_p(x):
    """two-sided bootstrap p for 'mean = 0': twice the smaller tail, floored at 1/B."""
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if not len(x):
        return np.nan
    return float(min(1.0, max(2 * min((x <= 0).mean(), (x >= 0).mean()), 1 / len(x))))


# ------------------------------------------------------------------------------------ inputs
DC = pd.read_csv(f"{PKG}/AgainstRandom/output/deployed_canonical.tsv", sep="\t")
BIO = pd.read_csv(f"{PKG}/AgainstRandom/output/biology_all_panels.tsv", sep="\t")
X = pd.read_csv(f"{PKG}/output/pathway4split_crossarm.tsv", sep="\t")
KIND = {(a, norm(p)): k for a, p, k in zip(X.arm, X.panel, X.kind)}
BIO_KEYS = {(a, norm(p)) for a, p in zip(BIO.arm, BIO.panel)}
ARMS = sorted(DC.arm)

rng_master = np.random.default_rng(SEED)
arm_rng_seeds = rng_master.integers(0, 2**32 - 1, size=len(ARMS))
check_rows, per_arm, REP = [], [], {}

for ai, arm in enumerate(ARMS):
    f = f"{OUT}/patient_scores/{arm}.pkl"
    if not os.path.exists(f):
        print(f"[skip] {arm}: no patient scores"); continue
    R = pickle.load(open(f, "rb"))
    names = list(R["panels"])
    rnames = [f"RANDOM-{d['draw']:02d}" for d in R["random"]]
    rng = np.random.default_rng(arm_rng_seeds[ai])

    # point C per panel x cohort, then the package's gate (median across the arm's real panels)
    Cb, Cpt = {}, {}
    for cn, co in R["cohorts"].items():
        n = len(co["time"])
        idx = rng.integers(0, n, size=(B, n))
        W = np.bincount((np.arange(B)[:, None] * n + idx).ravel(), minlength=B * n).reshape(B, n).astype(float)
        W = np.concatenate([np.ones((1, n)), W], 0).T            # column 0 = the observed data
        risks = [R["panels"][p]["risk"][cn] for p in names] + [d["risk"][cn] for d in R["random"]]
        Cw = weighted_c(co["time"], co["event"], risks, W)
        for k, p in enumerate(names + rnames):
            if np.std(risks[k]) == 0:
                continue
            Cpt[(p, cn)] = Cw[k, 0]; Cb[(p, cn)] = Cw[k, 1:]
        for k, p in enumerate(names):                              # exactness check vs lifelines
            if np.std(risks[k]) == 0:
                continue
            ref = concordance_index(co["time"], -risks[k], co["event"])
            check_rows.append(dict(arm=arm, panel=p, cohort=cn, C_gpu=Cw[k, 0], C_lifelines=ref))
    med = pd.Series({k: v for k, v in Cpt.items() if k[0] in names}).groupby(level=1).median()
    bad = {c for c, v in med.items() if v < 0.50}
    cohorts = [c for c in R["cohorts"] if c not in bad]
    allc = list(R["cohorts"])

    def mean_over(p, coh):
        cs = [c for c in coh if (p, c) in Cb]
        if not cs:
            return None, None
        return float(np.mean([Cpt[(p, c)] for c in cs])), np.mean([Cb[(p, c)] for c in cs], 0)

    # ---- panel identities and classes, exactly as the package assigns them
    dep_name = DC[DC.arm == arm].panel.iloc[0]
    dep = next((p for p in names if norm(p) == norm(dep_name)), None)
    cls = {}
    for p in names:
        k = KIND.get((arm, norm(p))) or kind_from_name(p)
        cls[p] = k
    in_bio = lambda p: (arm, norm(p)) in BIO_KEYS
    pub = [p for p in names if cls[p] == "published" and in_bio(p)]
    fsm = [p for p in names if cls[p] == "FS-method" and in_bio(p)]
    pw = [p for p in names if cls[p] == "pathway-4split" and in_bio(p)]

    G = {p: mean_over(p, cohorts) for p in names + rnames}          # gated, every panel
    U = {p: mean_over(p, allc) for p in names}                        # ungated (package's comparators)
    G = {p: v for p, v in G.items() if v[0] is not None}
    if dep not in G:
        print(f"[skip] {arm}: canonical panel {dep_name!r} not scored"); continue

    def cls_mean(members, src):
        m = [p for p in members if p in src and src[p][0] is not None]
        if not m:
            return None
        return (float(np.mean([src[p][0] for p in m])), np.mean([src[p][1] for p in m], 0), m)

    rows = {}
    dpt, dbs = G[dep]
    for lab, members in (("published", pub), ("FS-method (mean of six)", fsm)):
        g = cls_mean(members, G)
        u = cls_mean(members, U)
        if g:
            rows[f"deployed - {lab}"] = (dpt - g[0], dbs - g[1], dpt - u[0] if u else np.nan)
    # best FS per arm, identity fixed at the point estimate (gated)
    fs_g = {p: G[p] for p in fsm if p in G}
    if fs_g:
        best = max(fs_g, key=lambda p: fs_g[p][0])
        ub = max((U[p][0] for p in fsm if p in U and U[p][0] is not None), default=np.nan)
        rows["deployed - best FS (fixed at point)"] = (dpt - G[best][0], dbs - G[best][1], dpt - ub)
    # each selector: that selector's panel(s) in the arm, max at the point estimate
    for m in FS:
        mm = [p for p in names if selector_of(p) == m and p in G]
        if mm:
            pbest = max(mm, key=lambda p: G[p][0])
            ub = max((U[p][0] for p in mm if U.get(p) and U[p][0] is not None), default=np.nan)
            rows[f"deployed - {m}"] = (dpt - G[pbest][0], dbs - G[pbest][1], dpt - ub)
    # random null: mean of the 50 size-matched draws
    rr = [p for p in rnames if p in G]
    if rr:
        rows["deployed - mean random panel"] = (dpt - np.mean([G[p][0] for p in rr]),
                                                dbs - np.mean([G[p][1] for p in rr], 0), np.nan)
    # pathway arm: best pathway panel by gated point C, against both classes
    pwg = {p: G[p] for p in pw if p in G}
    if pwg:
        pb = max(pwg, key=lambda p: pwg[p][0])
        for lab, members in (("published", pub), ("FS-method (mean of six)", fsm)):
            g = cls_mean(members, G)
            if g:
                rows[f"pathway - {lab}"] = (pwg[pb][0] - g[0], pwg[pb][1] - g[1], np.nan)

    for comp, (pt, bs, pkg) in rows.items():
        REP.setdefault(comp, {})[arm] = bs
        per_arm.append(dict(comparison=comp, arm=arm, diff=pt, lo=pct(bs, 2.5), hi=pct(bs, 97.5),
                            p_boot=boot_p(bs), package_method_diff=pkg,
                            gated_out=",".join(sorted(bad)) if bad else ""))
    print(f"{arm:<10} {len(cohorts)}/{len(allc)} cohorts after gate | deployed={dep} | "
          f"published {len(pub)}, FS {len(fsm)}, pathway {len(pw)}, random {len(rr)}"
          + (f" | gated out: {sorted(bad)}" if bad else ""), flush=True)

PA = pd.DataFrame(per_arm)
PA.to_csv(f"{OUT}/accuracy_per_arm.tsv", sep="\t", index=False)
CK = pd.DataFrame(check_rows); CK["abs_diff"] = (CK.C_gpu - CK.C_lifelines).abs()
CK.to_csv(f"{OUT}/bootstrap_point_check.tsv", sep="\t", index=False)
print(f"\nGPU C vs lifelines on {len(CK)} panel x cohort pairs: max |diff| = {CK.abs_diff.max():.2e}")

# ------------------------------------------------------------------- pan-cancer aggregation
rng2 = np.random.default_rng(SEED + 1)
summ = []
for comp, d in REP.items():
    arms = sorted(d)
    if len(arms) < 5:
        continue
    pt = PA[PA.comparison == comp].set_index("arm").loc[arms, "diff"].values
    M = np.vstack([d[a] for a in arms])                      # arms x B (patient-level replicates)
    pat = M.mean(0)                                           # arms fixed
    ab = rng2.integers(0, len(arms), size=(B, len(arms)))     # arms resampled per replicate
    both = M[ab, np.arange(B)[:, None]].mean(1)
    btw = pt[ab].mean(1)                                      # point estimates, arms resampled
    pkg = PA[PA.comparison == comp].set_index("arm").loc[arms, "package_method_diff"].values
    arm_lo = PA[PA.comparison == comp].set_index("arm").loc[arms, "lo"].values
    arm_hi = PA[PA.comparison == comp].set_index("arm").loc[arms, "hi"].values
    summ.append(dict(comparison=comp, n_arms=len(arms), mean_diff=pt.mean(),
                     ahead=f"{int((pt > 0).sum())}/{len(arms)}",
                     wilcoxon_p=wilcoxon(pt).pvalue if np.any(pt != 0) else np.nan,
                     between_lo=pct(btw, 2.5), between_hi=pct(btw, 97.5),
                     patient_lo=pct(pat, 2.5), patient_hi=pct(pat, 97.5), patient_p=boot_p(pat),
                     both_lo=pct(both, 2.5), both_hi=pct(both, 97.5), both_p=boot_p(both),
                     arms_ci_above0=int((arm_lo > 0).sum()), arms_ci_below0=int((arm_hi < 0).sum()),
                     package_method_mean=np.nanmean(pkg) if np.isfinite(pkg).any() else np.nan))
S = pd.DataFrame(summ)
order = ["deployed - published", "deployed - FS-method (mean of six)",
         "deployed - best FS (fixed at point)"] + [f"deployed - {m}" for m in FS] + \
        ["deployed - mean random panel", "pathway - published", "pathway - FS-method (mean of six)"]
S["o"] = S.comparison.map({c: i for i, c in enumerate(order)}); S = S.sort_values("o").drop(columns="o")
S.to_csv(f"{OUT}/accuracy_ci.tsv", sep="\t", index=False)
np.savez_compressed(f"{OUT}/accuracy_replicates.npz",
                    **{f"{c}|{a}": v for c, d in REP.items() for a, v in d.items()})
pd.set_option("display.width", 250, "display.max_columns", 30)
print(S.round(4).to_string(index=False))
print(f"\n[written] {OUT}/accuracy_ci.tsv, accuracy_per_arm.tsv  (B = {B})")
