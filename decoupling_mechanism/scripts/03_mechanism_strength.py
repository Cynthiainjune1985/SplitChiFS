"""
STEP 03 -- how MUCH of the decoupling does proliferation loading explain, and does the
"two routes" claim survive a direct test?

Step 02 shows the decoupling is *consistent* with loading acting as a common cause: dependency
content tracks proliferation loading, C does not, so C carries no information about dependency.
That is an argument from three correlations. This step tries to break it, and quantifies what
survives.

  A. FORMAL MEDIATION, bootstrapped.  Step 02 reports coefficient attenuation ("the C-slope drops
     by 21%"), which is not an effect size and has no confidence interval. Here the indirect path
     C -> loading -> frac_dep is estimated explicitly as a*b with a cluster bootstrap over ARMS
     (not panels: panels within an arm share a cohort, a training fold and a candidate pool, so
     resampling panels would understate the uncertainty). Reports the indirect effect, the direct
     effect, and the proportion mediated, each with a percentile CI.

  B. THE TWO-ROUTES TEST, done directly.  The claim is that two panels can reach the SAME
     discrimination by different routes and therefore carry different dependency content. Step 02
     never tests that pairing; it infers it. Here, within each arm, panels are matched on C
     (|dC| <= C_TOL) and the pair's difference in frac_dep is regressed on its difference in
     loading. If the claim holds, matched-C pairs that differ in loading differ in dependency --
     and the sign must be positive.

  C. IS LOADING THE ONLY ROUTE?  The residual direct effect in step 02 is unexplained. Panel SIZE
     is the obvious confounder (a bigger panel has more chances to include an essential gene), so
     it is added as a competing predictor. If frac_dep tracks loading after controlling for size,
     size is not the story.

Everything is z-scored WITHIN ARM before pooling, so no between-cancer difference can drive a
result. Nothing here is causal: the mediation is a statistical decomposition of associations, and
the limits section of MECHANISM.md applies unchanged.

Inputs : output/panel_loadings.tsv, ../biology_calibrated/output/biology_by_panel.tsv,
         ../output/pathway4split_crossarm.tsv
Outputs: output/mechanism_strength.tsv, output/matched_c_pairs.tsv
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PIPE = os.path.dirname(ROOT)
OUT = os.environ.get("OUT", os.path.join(ROOT, "output"))
os.makedirs(OUT, exist_ok=True)

SEED = 42
N_BOOT = 2000
C_TOL = 0.02          # two panels count as matched on C within this many C-index points

rng = np.random.default_rng(SEED)

L = pd.read_csv(f"{OUT}/panel_loadings.tsv", sep="\t")
B = pd.read_csv(f"{PIPE}/biology_calibrated/output/biology_by_panel.tsv", sep="\t")
X = pd.read_csv(f"{PIPE}/output/pathway4split_crossarm.tsv", sep="\t").rename(
    columns={"meanC_ext": "C_ext"})

M = L.merge(B[["arm", "panel", "frac_dep", "support", "n_genes"]], on=["arm", "panel"],
            how="inner", suffixes=("", "_b"))
M = M.merge(X[["arm", "panel", "C_ext"]], on=["arm", "panel"], how="left")
M = M.dropna(subset=["rho_proliferation", "frac_dep", "C_ext"]).copy()
ng = "n_genes" if "n_genes" in M.columns else "n_genes_b"
M[ng] = pd.to_numeric(M[ng], errors="coerce")
print(f"[03] {len(M)} panels with loading + dependency + external C, {M.arm.nunique()} arms")


def zw(df, cols):
    """z-score each column within arm; arms with <3 panels or no spread are dropped."""
    d = df.copy()
    for c in cols:
        d["z_" + c] = d.groupby("arm")[c].transform(
            lambda s: (s - s.mean()) / s.std(ddof=0) if s.std(ddof=0) > 0 else np.nan)
    keep = d.groupby("arm")[cols[0]].transform("size") >= 3
    return d[keep].dropna(subset=["z_" + c for c in cols])


Z = zw(M, ["C_ext", "rho_proliferation", "frac_dep", ng])
print(f"[03] {len(Z)} panels usable after within-arm z-scoring, {Z.arm.nunique()} arms")


def ols(y, Xd):
    """least squares with an intercept; returns the coefficient vector.

    NB len(Xd) is the number of PREDICTORS, not the number of rows -- the intercept column has to
    be built from the length of the response.
    """
    y = np.asarray(y, float)
    A = np.column_stack([np.ones(len(y))] + [np.asarray(x, float) for x in Xd])
    return np.linalg.lstsq(A, y, rcond=None)[0]


def paths(d):
    """a = C -> loading; b, cprime = loading, C -> frac_dep; c = total C -> frac_dep."""
    a = ols(d.z_rho_proliferation, [d.z_C_ext])[1]
    full = ols(d.z_frac_dep, [d.z_C_ext, d.z_rho_proliferation])
    cprime, b = full[1], full[2]
    c = ols(d.z_frac_dep, [d.z_C_ext])[1]
    return a, b, cprime, c


a, b, cprime, c = paths(Z)
indirect = a * b
prop = indirect / c if c != 0 else np.nan

arms = sorted(Z.arm.unique())
boot = []
for _ in range(N_BOOT):
    pick = rng.choice(arms, size=len(arms), replace=True)      # cluster bootstrap over ARMS
    d = pd.concat([Z[Z.arm == x] for x in pick], ignore_index=True)
    if d.arm.nunique() < 3:
        continue
    try:
        aa, bb, cc2, cc = paths(d)
    except Exception:
        continue
    boot.append((aa * bb, cc2, cc, (aa * bb / cc) if cc != 0 else np.nan))
Bt = pd.DataFrame(boot, columns=["indirect", "direct", "total", "prop"]).dropna()


def ci(s):
    return np.percentile(s, 2.5), np.percentile(s, 97.5)


rows = []
for lab, val, col in [("a: C -> loading", a, None),
                      ("b: loading -> frac_dep (| C)", b, None),
                      ("total: C -> frac_dep", c, "total"),
                      ("direct: C -> frac_dep (| loading)", cprime, "direct"),
                      ("indirect: C -> loading -> frac_dep", indirect, "indirect"),
                      ("proportion mediated", prop, "prop")]:
    lo, hi = ci(Bt[col]) if col else (np.nan, np.nan)
    rows.append(dict(section="A. mediation (cluster bootstrap over arms)", quantity=lab,
                     estimate=round(float(val), 4),
                     ci_lo=round(float(lo), 4) if col else "", ci_hi=round(float(hi), 4) if col else "",
                     n=len(Z), note=f"{len(Bt)} of {N_BOOT} bootstrap resamples usable"))

# ---- B. matched-C pairs ----------------------------------------------------------------
pairs = []
for arm, g in Z.groupby("arm"):
    g = g.reset_index(drop=True)
    for i in range(len(g)):
        for j in range(i + 1, len(g)):
            dC = abs(g.C_ext[i] - g.C_ext[j])
            if dC > C_TOL:
                continue
            hi_, lo_ = (i, j) if g.rho_proliferation[i] > g.rho_proliferation[j] else (j, i)
            pairs.append(dict(arm=arm, panel_hi=g.panel[hi_], panel_lo=g.panel[lo_],
                              dC=round(float(g.C_ext[hi_] - g.C_ext[lo_]), 4),
                              d_loading=round(float(g.rho_proliferation[hi_] - g.rho_proliferation[lo_]), 4),
                              d_frac_dep=round(float(g.frac_dep[hi_] - g.frac_dep[lo_]), 4)))
P = pd.DataFrame(pairs)
P.to_csv(f"{OUT}/matched_c_pairs.tsv", sep="\t", index=False)
if len(P) >= 10:
    r, pv = spearmanr(P.d_loading, P.d_frac_dep)
    try:
        w = wilcoxon(P.d_frac_dep).pvalue
    except Exception:
        w = np.nan
    # MOST PAIRS ARE TIES AT ZERO -- both panels carry no dependencies at all, so d_frac_dep = 0
    # and the pair is uninformative about direction. Reporting "x/246 positive" without saying how
    # many of those 246 could have been positive understates the result badly. Wilcoxon already
    # drops the zeros; the count must be quoted on the same denominator.
    nz = P[P.d_frac_dep != 0]
    ahead = int((P.d_frac_dep > 0).sum())
    rows += [
        dict(section="B. matched-C pairs", quantity=f"pairs within |dC| <= {C_TOL}",
             estimate=len(P), ci_lo="", ci_hi="", n=P.arm.nunique(),
             note="same arm, same discrimination to within the tolerance"),
        dict(section="B. matched-C pairs", quantity="rho(d_loading, d_frac_dep)",
             estimate=round(float(r), 4), ci_lo="", ci_hi="", n=len(P), note=f"p={pv:.3g}"),
        dict(section="B. matched-C pairs", quantity="pairs where both panels have frac_dep = 0 (ties)",
             estimate=f"{len(P) - len(nz)}/{len(P)}", ci_lo="", ci_hi="", n=len(P),
             note="uninformative about direction; Wilcoxon drops them"),
        dict(section="B. matched-C pairs", quantity="higher-loading panel is more dependency-rich",
             estimate=f"{ahead}/{len(nz)}", ci_lo="", ci_hi="", n=len(nz),
             note=f"of the informative (non-tied) pairs; Wilcoxon p={w:.3g}"),
        dict(section="B. matched-C pairs", quantity="mean d_frac_dep",
             estimate=round(float(P.d_frac_dep.mean()), 4), ci_lo="", ci_hi="", n=len(P),
             note="higher-loading minus lower-loading, matched on C"),
    ]

# ---- C. is it panel size rather than loading? -------------------------------------------
co = ols(Z.z_frac_dep, [Z["z_" + ng], Z.z_rho_proliferation])
rows += [
    dict(section="C. size as a competing explanation", quantity="frac_dep ~ size (alone)",
         estimate=round(float(ols(Z.z_frac_dep, [Z["z_" + ng]])[1]), 4), ci_lo="", ci_hi="",
         n=len(Z), note="within-arm z"),
    dict(section="C. size as a competing explanation", quantity="frac_dep ~ size + loading: size",
         estimate=round(float(co[1]), 4), ci_lo="", ci_hi="", n=len(Z), note=""),
    dict(section="C. size as a competing explanation", quantity="frac_dep ~ size + loading: loading",
         estimate=round(float(co[2]), 4), ci_lo="", ci_hi="", n=len(Z), note=""),
]

R = pd.DataFrame(rows)
R.to_csv(f"{OUT}/mechanism_strength.tsv", sep="\t", index=False)
print()
print(R.to_string(index=False))
print(f"\n[written] {OUT}/mechanism_strength.tsv, {OUT}/matched_c_pairs.tsv")
