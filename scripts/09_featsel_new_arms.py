"""STEP 09 -- run the six feature-selection methods for the four arms added after the
original seventeen (GBM, OV, STAD, UVM), so their competitor field is complete.

    python scripts/09_featsel_new_arms.py [ARM ...]        default: GBM OV STAD UVM

WHY THIS IS SEPARATE.  The original arms each carry their own `10_featsel_benchmark.py`
under discovery/<ARM>/, written when that arm was built.  The four later arms never got
one.  Rather than deposit four near-identical copies, this is the arm-generic form: the
six selector implementations are a verbatim port of discovery/BRCA/10_featsel_benchmark.py
(the file every per-arm script names as its source), and everything that differs between
arms is DERIVED rather than hand-set:

    K          = PER ARM, from K_BY_ARM below (override with TOPK=n; TOPK=0 forces the
                 match-to-deployed rule).  GBM, OV and STAD were derived at a flat K=20 and
                 their frozen inputs/ reflect that.  UVM was NOT: its frozen selectors are
                 17 genes, matching its 17-gene deployed panel.  A flat K=20 default
                 therefore silently overwrote UVM's panels with 20-gene ones on any re-run
                 -- the deterministic selectors kept their 17 genes and gained 3 more, which
                 then moved UVM's biology columns and every table downstream of them.
    cohorts    = whatever is under data/<ARM>/external_data/
    landmark   = 36 months, the package-wide value (see _score_missing_panels.py)

WHAT IT WRITES.  data/<ARM>/<arm>_panels.json, containing deployed + the six selectors +
that arm's published signatures, which is the single merged file the DLBC/LAML arms also
use and the file _score_missing_panels.py reads.  Published gene lists are preserved from
the existing json if one is present -- they are literature sets and are never re-derived.

SELECTION IS ON TRAIN ONLY: top-1000 genes by TRAIN variance -> z-score on TRAIN ->
Nelson-Aalen martingale residuals as the continuous Cox surrogate -> top-400 by
|corr(gene, martingale)| -> the six selectors.  No external cohort is touched here.
"""
import os, sys, json, glob, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from sklearn.linear_model import Ridge
from lifelines import CoxPHFitter
from sksurv.util import Surv
from sksurv.ensemble import RandomSurvivalForest
from sksurv.linear_model import CoxnetSurvivalAnalysis

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = f"{ROOT}/data"
SEED = 42; POOL_N = 400
FS_NAMES = ("LASSO-Cox", "Univariate-Cox", "Random-Forest", "RFE", "FBED", "SES")
np.random.seed(SEED)


def build(arm):
    p = f"{D}/{arm}"; lo = arm.lower()
    clin = pd.read_csv(f"{p}/blca_clinical.tsv", sep="\t", index_col=0)
    sp = pd.read_csv(f"{p}/split_ids.tsv", sep="\t")
    idc = "case_submitter_id" if "case_submitter_id" in sp.columns else sp.columns[0]
    TR = [s for s in sp[sp.split == "train"][idc] if s in clin.index]
    tx = pd.read_csv(f"{p}/blca_log2tpm.tsv", sep="\t")
    gc = "gene_name" if "gene_name" in tx.columns else tx.columns[0]
    tx = tx[~tx[gc].duplicated(keep="first")].set_index(gc)
    tx = tx[[c for c in tx.columns if c in clin.index]]
    ttr = clin.loc[TR, "time"].values.astype(float)
    etr = clin.loc[TR, "event"].astype(int).values
    ytr = Surv.from_arrays(etr.astype(bool), np.clip(ttr, 1e-3, None))

    ours = pd.read_csv(f"{p}/final_panel.tsv", sep="\t")
    ours = [str(x) for x in ours[("gene" if "gene" in ours.columns else ours.columns[0])].dropna()]
    # K reproduces the SIZE each arm's frozen selectors actually have. Verify against the arm's
    # own frozen table before adding a new arm here:
    #   inputs/<ARM>/*.tsv -> the n_genes of LASSO-Cox / SES / RFE / FBED / Univariate-Cox
    # GBM/OV/STAD are 20; UVM is 17, which is its deployed panel size, not the flat default.
    K_BY_ARM = {"GBM": 20, "OV": 20, "STAD": 20, "UVM": 0}   # 0 = match the deployed panel
    _env = os.environ.get("TOPK")
    TOPK = (int(_env) if _env is not None else K_BY_ARM.get(arm, 20)) or len(ours)

    var = tx[TR].var(axis=1).sort_values(ascending=False)
    pool0 = list(var.head(1000).index)
    Xtr = tx.loc[pool0, TR].T.apply(pd.to_numeric, errors="coerce")
    Xz = ((Xtr - Xtr.mean()) / Xtr.std().replace(0, 1.0)).fillna(0.0)

    H0 = np.zeros(len(ttr)); cum = 0.0
    for tt in np.sort(np.unique(ttr)):
        d = np.sum((ttr == tt) & (etr == 1)); n = np.sum(ttr >= tt)
        if n > 0 and d > 0: cum += d / n
        H0[ttr == tt] = cum
    yres = etr - H0
    corr = Xz[pool0].apply(lambda c: np.corrcoef(c.values, yres)[0, 1]).abs().sort_values(ascending=False)
    pool = list(corr.head(POOL_N).index); Zp = Xz[pool].values
    print(f"{arm}: K={TOPK} (deployed panel is {len(ours)}), pool={len(pool)}")

    def m_univariate():
        z = {}
        for j, g in enumerate(pool):
            try:
                r = CoxPHFitter().fit(pd.DataFrame({"x": Zp[:, j], "time": ttr, "event": etr}),
                                      "time", "event").summary.loc["x"]
                z[g] = abs(float(r["z"]))
            except Exception: z[g] = 0.0
        return list(pd.Series(z).sort_values(ascending=False).head(TOPK).index)

    def m_lasso():
        m = CoxnetSurvivalAnalysis(l1_ratio=0.9, n_alphas=60, alpha_min_ratio=0.02,
                                   max_iter=40000).fit(Zp, ytr)
        nz = (np.abs(m.coef_) > 1e-8).sum(0); j = int(np.argmin(np.abs(nz - TOPK)))
        return list(pd.Series(np.abs(m.coef_[:, j]), index=pool).sort_values(ascending=False).head(TOPK).index)

    def m_rf():
        rf = RandomSurvivalForest(n_estimators=250, min_samples_leaf=10, max_features="sqrt",
                                  n_jobs=4, random_state=SEED).fit(Zp, ytr)
        base = rf.score(Zp, ytr); rng = np.random.default_rng(SEED); imp = {}
        for i, g in enumerate(pool):
            Xp = Zp.copy(); Xp[:, i] = rng.permutation(Xp[:, i]); imp[g] = base - rf.score(Xp, ytr)
        return list(pd.Series(imp).sort_values(ascending=False).head(TOPK).index)

    def m_rfe():
        idx = list(range(len(pool)))
        while len(idx) > TOPK:
            r = Ridge(alpha=1.0).fit(Zp[:, idx], yres)
            imp = np.abs(r.coef_); k = max(TOPK, int(len(idx) * 0.9)); keep = np.argsort(imp)[-k:]
            idx = [idx[i] for i in sorted(keep)]
            if k == len(idx): idx = idx[:TOPK]; break
        return [pool[i] for i in idx][:TOPK]

    def _partial_p(gj, sel):
        import numpy.linalg as la
        from scipy.stats import f as fdist
        def rss(cols):
            if not cols: return float(np.sum((yres - yres.mean()) ** 2))
            A = np.column_stack([np.ones(len(yres))] + [Zp[:, c] for c in cols])
            beta, _, _, _ = la.lstsq(A, yres, rcond=None); return float(np.sum((yres - A @ beta) ** 2))
        r0 = rss(sel); r1 = rss(sel + [gj]); n = len(yres); p1 = len(sel) + 2
        if r1 <= 0 or r0 <= r1: return 0.0
        F = ((r0 - r1) / 1) / (r1 / (n - p1)); return float(1 - fdist.cdf(F, 1, n - p1))

    def m_fbed(alpha=0.05, rounds=2):
        remaining = list(range(len(pool))); sel = []
        for _ in range(rounds):
            added = False
            drop = [gj for gj in list(remaining) if _partial_p(gj, sel) >= alpha]
            while len(sel) < TOPK:
                cand = [(gj, _partial_p(gj, sel)) for gj in remaining if gj not in sel]
                cand = [(gj, q) for gj, q in cand if q < alpha]
                if not cand: break
                sel.append(min(cand, key=lambda x: x[1])[0]); added = True
            remaining = [g for g in remaining if g not in drop]
            if not added or len(sel) >= TOPK: break
        changed = True
        while changed and sel:
            changed = False
            for gj in list(sel):
                rest = [g for g in sel if g != gj]
                if _partial_p(gj, rest) > alpha: sel.remove(gj); changed = True; break
        if len(sel) < TOPK:
            for i in range(len(pool)):
                if i not in sel: sel.append(i)
                if len(sel) >= TOPK: break
        return [pool[i] for i in sel[:TOPK]]

    def m_ses(alpha=0.05):
        from scipy.stats import t as tdist
        import numpy.linalg as la
        def pcorr_p(a, b, given):
            if given.shape[1] == 0:
                r = np.corrcoef(a, b)[0, 1]
            else:
                A = np.column_stack([np.ones(len(a)), given])
                ra = a - A @ la.lstsq(A, a, rcond=None)[0]; rb = b - A @ la.lstsq(A, b, rcond=None)[0]
                r = np.corrcoef(ra, rb)[0, 1]
            n = len(a); k = given.shape[1]; dof = n - k - 2
            if dof <= 0 or abs(r) >= 1: return 0.0
            ts = r * np.sqrt(dof / (1 - r * r)); return float(2 * (1 - tdist.cdf(abs(ts), dof)))
        order_g = list(np.argsort(corr[pool].values)[::-1]); sel = []
        for gj in order_g:
            if len(sel) >= TOPK: break
            if not any(pcorr_p(Zp[:, gj], yres, Zp[:, [s]]) > alpha for s in sel): sel.append(gj)
        if len(sel) < TOPK:
            for gj in order_g:
                if gj not in sel: sel.append(gj)
                if len(sel) >= TOPK: break
        return [pool[i] for i in sel[:TOPK]]

    FS = {}
    for nm, fn in zip(FS_NAMES, (m_lasso, m_univariate, m_rf, m_rfe, m_fbed, m_ses)):
        try: FS[nm] = fn(); print(f"  {nm}: {FS[nm][:5]}...")
        except Exception as ex: print(f"  {nm} FAILED: {type(ex).__name__}: {ex}"); FS[nm] = []

    # published sets are literature gene lists -- preserved, never re-derived
    jf = f"{p}/{lo}_panels.json"
    prev = json.load(open(jf)) if os.path.exists(jf) else {}
    pub = {k: v for k, v in prev.items()
           if k not in FS_NAMES and not k.lower().startswith("ours")}
    out = {f"ours-{len(ours)}": ours, **pub, **{k: v for k, v in FS.items() if v}}
    # KEEP_RF=1 preserves the Random-Forest panel already on disk instead of the one just derived.
    #
    # WHY THIS EXISTS. RandomSurvivalForest is seeded (random_state=42) and IS reproducible on one
    # machine -- two consecutive runs here give identical panels -- but it does NOT reproduce across
    # environments, which is what the `NONDET-RF` rows in output/verification.tsv have always meant.
    # Its panel feeds the FS-class MEAN, so one changed Random-Forest list in one arm shifts every
    # paired test in the canonical dissociation (6 of 16 rows moved, in the 3rd-4th decimal; no
    # verdict changed) and 5 of 15 field-wide values. Everything else -- the arms metrics, the ranks,
    # the other five selectors -- reproduces exactly regardless.
    #
    # So: KEEP_RF=1 to check the published numbers from ground zero (the other five selectors are
    # still fully re-derived, so the check is real); leave it off to see what YOUR environment's
    # Random-Forest produces. Neither is more correct -- they answer different questions.
    if os.environ.get("KEEP_RF") == "1" and os.path.exists(jf):
        try:
            prev = json.load(open(jf))
            if isinstance(prev.get("Random-Forest"), list) and prev["Random-Forest"]:
                out["Random-Forest"] = prev["Random-Forest"]
                print("  [KEEP_RF] Random-Forest kept from the existing panels file, not re-derived")
        except Exception as ex:
            print(f"  [KEEP_RF] could not read {jf}: {ex}")
    json.dump(out, open(jf, "w"), indent=1)
    print(f"  -> {jf}: {len(out)} panels "
          f"(1 deployed, {len(pub)} published, {sum(1 for v in FS.values() if v)} FS)\n")


for arm in (sys.argv[1:] or ["GBM", "OV", "STAD", "UVM"]):
    if not os.path.isdir(f"{D}/{arm}"): print(f"[skip] {arm}: no data/{arm}"); continue
    build(arm)
