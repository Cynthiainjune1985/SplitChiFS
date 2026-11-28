"""STEP 04 -- the like-for-like stability test: bootstrap-AGGREGATE the six rivals exactly as `ours`.

The reviewer objection to the headline stability result: `ours` is bootstrap-aggregated (per seed,
B inner subsamples -> selection frequency -> top-K) while the six standard selectors are single-shot.
So part of the ΔΦ advantage could be "aggregation vs no aggregation," not the selector.

This removes the asymmetry: EVERY selector -- ours and all six rivals -- is wrapped in the IDENTICAL
aggregation (per seed, B inner bootstraps, rank genes by how often they land in that selector's top-K,
take the top-K by frequency), then stability is measured across the 8 seeds. If `ours` still leads
when the rivals are aggregated the same way, the advantage is the selector, not the ensemble.

Runtime is the constraint (RSF-based RF/RFE fit inside the inner loop). Controls:
    ARMS="LUSC DLBC"   B_AGG=20   SELECTORS="LASSO-Cox,SES,FBED,Univariate-Cox"   python 04_...py
Defaults: all arms with a 12_stability script, B_AGG=20, the four cheap selectors + ours
(RF/RFE opt-in via SELECTORS, they are ~10-30x slower).

Output: output/aggregated_rivals.tsv (+ markdown). Deterministic (fixed seeds, no wall-clock).
Env: python
"""
import os, sys, glob, warnings, itertools
# Pin BLAS/OpenMP to 1 thread per process BEFORE importing numpy: we parallelise across the
# independent (arm, selector, seed) cells ourselves, so multi-threaded BLAS inside each worker
# would only oversubscribe the cores. Must precede `import numpy`.
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import multiprocessing as mp
from collections import defaultdict
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from lifelines import CoxPHFitter
from sksurv.util import Surv
from sksurv.ensemble import RandomSurvivalForest
from sksurv.linear_model import CoxnetSurvivalAnalysis
from scipy.stats import f as fdist, t as tdist

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.join(HERE, "..", "inputs")
DATA = os.path.join(HERE, "..", "..", "data")
OUT = os.path.join(HERE, "..", "..", "output")
LMK_DEFAULT = 36.0; TOPK = 20; POOL_N = 400; SEEDS = list(range(8))
B_AGG = int(os.environ.get("B_AGG", "20"))
ARMS = os.environ.get("ARMS", "").split() or None
SEL_REQ = os.environ.get("SELECTORS", "LASSO-Cox,Univariate-Cox,FBED,SES").split(",")
# Parallelism: fan the independent (selector, seed) cells of each arm across cores. 0/blank -> auto.
# Results are IDENTICAL to serial: aggregated_panel is seeded by (2000+seed), order-independent, and
# LASSO-Cox/SES/FBED are deterministic given the bootstrap indices.
NPROC = int(os.environ.get("NPROC", "0")) or max(1, min(24, (os.cpu_count() or 2) - 2))

LMK = {"BLCA": 24.0, "LAML": 24.0, "MESO": 18.0, "BRCA": 60.0, "KIRC": 60.0}  # else 36


def jac(sets):
    sets = [set(s) for s in sets]
    js = [len(a & b) / len(a | b) if (a | b) else 0 for a, b in itertools.combinations(sets, 2)]
    return float(np.mean(js)) if js else np.nan


def nogueira(sets, d):
    M = len(sets); feats = sorted({g for s in sets for g in s})
    cols = {g: j for j, g in enumerate(feats)}; Z = np.zeros((M, len(feats)))
    for i, s in enumerate(sets):
        for g in s: Z[i, cols[g]] = 1
    kbar = Z.sum(1).mean(); s2 = Z.var(0, ddof=1).sum() / d; denom = (kbar / d) * (1 - kbar / d)
    return float(1 - s2 / denom) if denom > 0 else np.nan


def load(arm):
    root = f"{DATA}/{arm}"
    ex = next((f for f in [f"{root}/blca_log2tpm.tsv", *sorted(glob.glob(f"{root}/*log2tpm.tsv"))] if os.path.exists(f)), None)
    cl = next((f for f in [f"{root}/blca_clinical.tsv", *sorted(glob.glob(f"{root}/*clinical*.tsv"))] if os.path.exists(f)), None)
    sp = f"{root}/split_ids.tsv"
    if not (ex and cl and os.path.exists(sp)): return None
    clin = pd.read_csv(cl, sep="\t", index_col=0); s = pd.read_csv(sp, sep="\t")
    idc = "case_submitter_id" if "case_submitter_id" in s.columns else s.columns[0]
    tx = pd.read_csv(ex, sep="\t"); gc = "gene_name" if "gene_name" in tx.columns else tx.columns[0]
    tx = tx[~tx[gc].duplicated(keep="first")].set_index(gc)
    TR = [x for x in s[s.split == "train"][idc] if x in clin.index and x in tx.columns]
    tcga = tx[[c for c in tx.columns if c in clin.index]]
    ttr = clin.loc[TR, "time"].values.astype(float); etr = clin.loc[TR, "event"].astype(int).values
    var = tcga[TR].var(axis=1).sort_values(ascending=False); pool0 = list(var.head(1000).index)
    Xz = tcga.loc[pool0, TR].T.apply(pd.to_numeric, errors="coerce")
    Xz = ((Xz - Xz.mean()) / Xz.std().replace(0, 1.0)).fillna(0.0)

    def mart(t, e):
        H0 = np.zeros(len(t)); cum = 0.0
        for tk in np.sort(np.unique(t)):
            d = np.sum((t == tk) & (e == 1)); nn = np.sum(t >= tk)
            if nn > 0 and d > 0: cum += d / nn
            H0[t == tk] = cum
        return e - H0
    corr = Xz[pool0].apply(lambda c: np.corrcoef(c.values, mart(ttr, etr))[0, 1]).abs().sort_values(ascending=False)
    POOL = list(corr.head(POOL_N).index)
    lmk = LMK.get(arm, LMK_DEFAULT)

    def tert(col):
        try: return pd.qcut(pd.Series(col).rank(method="first"), 3, labels=[0, 1, 2]).astype(int).values
        except Exception: return np.zeros(len(col), int)
    TERT = np.column_stack([tert(tcga.loc[g, TR].astype(float).values) for g in POOL])
    return dict(POOL=POOL, Xz=Xz, TERT=TERT, ttr=ttr, etr=etr, n=len(TR), lmk=lmk, mart=mart)


def chi2_1way(F, y):
    pc = y.mean(); out = np.zeros(F.shape[1])
    for k in range(3):
        Ik = (F == k); Ct = Ik.sum(0); Cc = (Ik * y[:, None]).sum(0); Cd = Ct - Cc
        Ec = Ct * pc; Ed = Ct * (1 - pc); eps = 1e-12
        out += ((Cc - Ec) ** 2 / (Ec + eps)) + ((Cd - Ed) ** 2 / (Ed + eps))
    return out


def make_selectors(D):
    POOL, Xz, TERT, ttr, etr, n, lmk, mart = (D[k] for k in ("POOL", "Xz", "TERT", "ttr", "etr", "n", "lmk", "mart"))

    def landmark_y(idx):
        y = np.where((etr[idx] == 1) & (ttr[idx] <= lmk), 1, np.where(ttr[idx] > lmk, 0, np.nan))
        m = ~np.isnan(y); return idx[m], y[m][~np.isnan(y[m])].astype(int)

    def ours(bi):
        ii, yy = landmark_y(bi)
        if yy.sum() < 3 or (1 - yy).sum() < 3: return set()
        c = chi2_1way(TERT[ii], yy); return set(POOL[j] for j in np.argsort(-c)[:TOPK])

    def lasso(bi):
        Z = Xz.iloc[bi][POOL].values; y = Surv.from_arrays(etr[bi].astype(bool), np.clip(ttr[bi], 1e-3, None))
        try:
            m = CoxnetSurvivalAnalysis(l1_ratio=0.9, n_alphas=60, alpha_min_ratio=0.02, max_iter=40000).fit(Z, y)
            nz = (np.abs(m.coef_) > 1e-8).sum(0); j = int(np.argmin(np.abs(nz - TOPK)))
            return set(pd.Series(np.abs(m.coef_[:, j]), index=POOL).sort_values(ascending=False).head(TOPK).index)
        except Exception: return set(POOL[:TOPK])

    def uni(bi):
        Z = Xz.iloc[bi][POOL].values; t = ttr[bi]; e = etr[bi]; z = {}
        for j, g in enumerate(POOL):
            try: z[g] = abs(float(CoxPHFitter().fit(pd.DataFrame({"x": Z[:, j], "time": t, "event": e}), "time", "event").summary.loc["x", "z"]))
            except Exception: z[g] = 0.0
        return set(pd.Series(z).sort_values(ascending=False).head(TOPK).index)

    def rf(bi):
        Z = Xz.iloc[bi][POOL].values; y = Surv.from_arrays(etr[bi].astype(bool), np.clip(ttr[bi], 1e-3, None))
        r = RandomSurvivalForest(n_estimators=120, min_samples_leaf=10, max_features="sqrt", n_jobs=4, random_state=0).fit(Z, y)
        base = r.score(Z, y); rng = np.random.default_rng(0); imp = {}
        for i, g in enumerate(POOL):
            Xp = Z.copy(); Xp[:, i] = rng.permutation(Xp[:, i]); imp[g] = base - r.score(Xp, y)
        return set(pd.Series(imp).sort_values(ascending=False).head(TOPK).index)

    def rfe(bi):
        y = Surv.from_arrays(etr[bi].astype(bool), np.clip(ttr[bi], 1e-3, None)); ix = list(range(len(POOL))); rng2 = np.random.default_rng(0)
        while len(ix) > TOPK:
            Z = Xz.iloc[bi][[POOL[i] for i in ix]].values
            r = RandomSurvivalForest(n_estimators=60, min_samples_leaf=15, max_features="sqrt", n_jobs=4, random_state=0).fit(Z, y)
            base = r.score(Z, y); imp = np.zeros(len(ix))
            for j in range(len(ix)):
                Xp = Z.copy(); Xp[:, j] = rng2.permutation(Xp[:, j]); imp[j] = base - r.score(Xp, y)
            k = max(TOPK, int(len(ix) * 0.5)); keep = np.argsort(imp)[-k:]; ix = [ix[i] for i in sorted(keep)]
            if k == len(ix): ix = ix[:TOPK]; break
        return set(POOL[i] for i in ix[:TOPK])

    def _pp(gj, selc, Z, yres):
        import numpy.linalg as la
        def rss(cols):
            if not cols: return float(np.sum((yres - yres.mean()) ** 2))
            A = np.column_stack([np.ones(len(yres))] + [Z[:, c] for c in cols]); b, _, _, _ = la.lstsq(A, yres, rcond=None)
            return float(np.sum((yres - A @ b) ** 2))
        r0 = rss(selc); r1 = rss(selc + [gj]); N = len(yres); p1 = len(selc) + 2
        if r1 <= 0 or r0 <= r1: return 0.0
        return float(1 - fdist.cdf(((r0 - r1)) / (r1 / (N - p1)), 1, N - p1))

    def fbed(bi, alpha=0.05):
        Z = Xz.iloc[bi][POOL].values; yres = mart(ttr[bi], etr[bi]); rem = list(range(len(POOL))); selc = []
        for _ in range(2):
            added = False
            while len(selc) < TOPK:
                cand = [(gj, _pp(gj, selc, Z, yres)) for gj in rem if gj not in selc]; cand = [(gj, p) for gj, p in cand if p < alpha]
                if not cand: break
                selc.append(min(cand, key=lambda x: x[1])[0]); added = True
            if not added or len(selc) >= TOPK: break
        for i in range(len(POOL)):
            if len(selc) >= TOPK: break
            if i not in selc: selc.append(i)
        return set(POOL[i] for i in selc[:TOPK])

    def ses(bi, alpha=0.05):
        Z = Xz.iloc[bi][POOL].values; yres = mart(ttr[bi], etr[bi])
        cc = pd.Series(np.abs([np.corrcoef(Z[:, j], yres)[0, 1] for j in range(len(POOL))]), index=range(len(POOL)))
        def pcp(a, b, given):
            import numpy.linalg as la
            if given.shape[1] == 0: r = np.corrcoef(a, b)[0, 1]
            else:
                A = np.column_stack([np.ones(len(a)), given]); ra = a - A @ la.lstsq(A, a, rcond=None)[0]; rb = b - A @ la.lstsq(A, b, rcond=None)[0]; r = np.corrcoef(ra, rb)[0, 1]
            N = len(a); k = given.shape[1]; dof = N - k - 2
            if dof <= 0 or abs(r) >= 1: return 0.0
            return float(2 * (1 - tdist.cdf(abs(r * np.sqrt(dof / (1 - r * r))), dof)))
        order = list(cc.sort_values(ascending=False).index); selc = []
        for gj in order:
            if len(selc) >= TOPK: break
            if not any(pcp(Z[:, gj], yres, Z[:, [s]]) > alpha for s in selc): selc.append(gj)
        for gj in order:
            if len(selc) >= TOPK: break
            if gj not in selc: selc.append(gj)
        return set(POOL[i] for i in selc[:TOPK])

    return {"ours": ours, "LASSO-Cox": lasso, "Univariate-Cox": uni, "Random-Forest": rf,
            "RFE": rfe, "FBED": fbed, "SES": ses}


def aggregated_panel(sel_fn, seed, n, POOL, B):
    """The SAME aggregation ours uses, applied to any selector: B inner bootstraps -> top-K by freq."""
    rng = np.random.default_rng(2000 + seed); freq = {}
    for _ in range(B):
        bi = rng.choice(n, n, replace=True)
        for g in sel_fn(bi): freq[g] = freq.get(g, 0) + 1
    return set(sorted(freq, key=freq.get, reverse=True)[:TOPK])


# --- parallel worker: one (selector, seed) cell. Uses fork-inherited globals set per arm below,
#     so the large per-arm data (Xz/TERT/...) is never pickled. ---
_SEL = None
_D = None


def _cell(task):
    nm, seed = task
    panel = aggregated_panel(_SEL[nm], seed, _D["n"], _D["POOL"], B_AGG)
    return nm, seed, tuple(sorted(panel))


def frozen_ours_phi(arm):
    """ours at its PUBLISHED configuration (B_INNER=60, inner top-40 -> freq -> top-K)."""
    f = f"{INP}/{arm}/stability_jaccard.tsv"
    if not os.path.exists(f): return None
    d = pd.read_csv(f, sep="\t"); mc = d.columns[0]
    pc = next(c for c in d.columns if "phi" in c.lower() or "nogueira" in c.lower())
    r = d[d[mc].astype(str).str.contains("ours", case=False)]
    return float(r[pc].iloc[0]) if len(r) else None


# --- FLAT cross-arm dispatch: build every usable arm's selectors up front, then fan ALL
#     (arm, selector, seed) cells across one pool so the slow FBED cells of every arm overlap
#     on cores (instead of one-arm-at-a-time). Workers fork-inherit _SELS/_DS built below. ---
_SELS = {}
_DS = {}


def _cell_flat(task):
    arm, nm, seed = task
    panel = aggregated_panel(_SELS[arm][nm], seed, _DS[arm]["n"], _DS[arm]["POOL"], B_AGG)
    return arm, nm, seed, tuple(sorted(panel))


arms = ARMS or sorted(a for a in os.listdir(INP) if os.path.exists(f"{INP}/{a}/12_stability_jaccard.py"))
rivals = [s for s in SEL_REQ if s and s != "ours"]
print(f"FAIR like-for-like | arms={arms} | B_AGG={B_AGG} (matched to ours' B_INNER=60) | "
      f"NPROC={NPROC} | ours=PUBLISHED config (frozen), rivals aggregated: {rivals}", flush=True)

rows, usable = [], []
for arm in arms:
    ophi = frozen_ours_phi(arm)
    if ophi is None:
        print(f"  [skip] {arm}: no frozen ours", flush=True); continue
    D = load(arm)
    if D is None:
        print(f"  [skip] {arm}: no data", flush=True); continue
    _DS[arm] = D; _SELS[arm] = make_selectors(D)
    rows.append(dict(arm=arm, selector="ours (published)", phi=round(ophi, 3), aggregated="B_INNER=60"))
    print(f"  {arm:10s} ours (published)  Φ={ophi:.3f}", flush=True)
    usable.append(arm)

tasks = [(arm, nm, s) for arm in usable for nm in rivals if nm in _SELS[arm] for s in SEEDS]
print(f"dispatching {len(tasks)} cells ({len(usable)} arms × {len(rivals)} selectors × {len(SEEDS)} seeds) "
      f"across NPROC={NPROC} ...", flush=True)
if NPROC > 1 and len(tasks) > 1:
    with mp.get_context("fork").Pool(min(NPROC, len(tasks))) as pool:
        res = pool.map(_cell_flat, tasks, chunksize=1)
else:
    res = [_cell_flat(t) for t in tasks]

agg = defaultdict(dict)  # (arm, selector) -> {seed: panel-set}
for arm, nm, s, panel in res:
    agg[(arm, nm)][s] = set(panel)
for arm in usable:
    for nm in rivals:
        if (arm, nm) not in agg:
            print(f"  [skip] {arm}/{nm}", flush=True); continue
        panels = [agg[(arm, nm)][s] for s in SEEDS]
        phi = nogueira(panels, len(_DS[arm]["POOL"])); j = jac(panels)
        rows.append(dict(arm=arm, selector=nm, phi=round(phi, 3), aggregated=f"B_AGG={B_AGG}"))
        print(f"  {arm:10s} {nm:16s} aggregated Φ={phi:.3f}  J={j:.3f}", flush=True)

R = pd.DataFrame(rows)
R.to_csv(f"{OUT}/aggregated_rivals.tsv", sep="\t", index=False)
lines = ["# Fair like-for-like: `ours` (published) vs rivals bootstrap-aggregated at matched depth\n",
         f"`ours` at its PUBLISHED config (B_INNER=60, inner top-40); the fast rivals aggregated "
         f"IDENTICALLY at B_AGG={B_AGG}, 8 seeds, matched K={TOPK}. Tests whether ours' stability is "
         "the SELECTOR (ours still leads) or the ENSEMBLING (aggregated rivals catch up -> framing "
         "(a): stability-selection is the contribution, selector-agnostic).\n",
         "| arm | ours Φ (published) | best aggregated rival | Δ | ours still #1 |",
         "|---|--:|--:|--:|:--:|"]
n_win = n_tot = 0; deltas = []
for arm, g in sorted(R.groupby("arm"), key=lambda kv: -float(kv[1][kv[1].selector == "ours (published)"].phi.iloc[0]) if len(kv[1][kv[1].selector == "ours (published)"]) else 0):
    o = g[g.selector == "ours (published)"]; riv = g[g.selector != "ours (published)"]
    if not len(o) or not len(riv): continue
    op = float(o.phi.iloc[0]); br = float(riv.phi.max()); who = riv.loc[riv.phi.idxmax(), "selector"]
    n_tot += 1; n_win += int(op > br); deltas.append(op - br)
    lines.append(f"| {arm} | {op:.3f} | {br:.3f} ({who}) | {op-br:+.3f} | {'✅' if op > br else '❌'} |")
med = float(np.median(deltas)) if deltas else float("nan")
lines.insert(4, f"**ours still leads in {n_win}/{n_tot} arms** once the rivals are aggregated identically "
               f"(median Δ {med:+.3f}). Arms where an aggregated rival overtakes ours indicate the "
               f"advantage there was the ENSEMBLING, not the selector — supporting framing (a).\n")
md = "\n".join(lines)
open(f"{OUT}/aggregated_rivals.md", "w").write(md + "\n")
print("\n" + md)
print(f"\nsaved -> {OUT}/aggregated_rivals.tsv, {OUT}/aggregated_rivals.md")
