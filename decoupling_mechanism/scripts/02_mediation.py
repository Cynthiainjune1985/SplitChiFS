"""
STEP 02 -- what explains the accuracy<->biology decoupling?

`dissociation/` establishes THAT external C is uncorrelated with DepMap
dependency. This asks WHY, and tests two candidate mechanisms against each other.

  H1  MICROENVIRONMENT.  Prognostic signal in bulk tumours is largely stromal /
      immune. DepMap screens pure tumour cell lines, so a cell-intrinsic assay is
      structurally blind to it. Prediction: panels load on stroma/immune, not on
      tumour proliferation.

  H2  TWO ROUTES.  Prognosis is reachable either through proliferation -- whose
      genes are essential in cell lines by construction -- or through routes that
      do not touch them. Both give similar C, so C cannot tell you which route a
      panel took. Prediction: dependency content is a function of PROLIFERATION
      loading, and panels vary in that loading independently of their C.

H1 is the more attractive story and it is the one this analysis was built to
test. It is not supported (step 01: every panel class loads on proliferation
more than on stroma or immune). H2 is, and the test is here:

  1. does frac_dep track proliferation loading across panels?
  2. does proliferation loading MEDIATE the C -> frac_dep relationship, i.e. is
     the arm-controlled C-slope on frac_dep attenuated once loading is included?
  3. is C itself independent of proliferation loading -- the condition that makes
     the decoupling possible rather than merely observed?

Point 3 is the crux. If high-C panels were reliably high-loading, there would be
no decoupling to explain; the decoupling exists precisely because a panel can
reach high C at any loading.

Inputs: output/panel_loadings.tsv (step 01), ../biology_calibrated/output/
biology_by_panel.tsv, ../output/pathway4split_crossarm.tsv
Output: output/mediation.tsv, output/mechanism_summary.md
"""
import os, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PIPE = os.path.dirname(ROOT)
OUT = os.environ.get("OUT", os.path.join(ROOT, "output"))
os.makedirs(OUT, exist_ok=True)
from scipy.stats import spearmanr

L = pd.read_csv(f"{OUT}/panel_loadings.tsv", sep="\t")
B = pd.read_csv(f"{PIPE}/biology_calibrated/output/biology_by_panel.tsv", sep="\t")
X = pd.read_csv(f"{PIPE}/output/pathway4split_crossarm.tsv", sep="\t")

M = L.merge(B[["arm", "panel", "frac_dep", "support", "n_genes"]],
            on=["arm", "panel"], how="inner", suffixes=("", "_b"))
X = X.rename(columns={"meanC_ext": "C_ext"})
M = M.merge(X[["arm", "panel", "C_ext"]], on=["arm", "panel"], how="left")
print(f"panels with loadings + biology: {len(M)} across {M.arm.nunique()} arms "
      f"({M.C_ext.notna().sum()} with external C)")


def z_within_arm(df, col):
    """z-score within arm, so arm-level differences cannot drive a correlation."""
    g = df.groupby("arm")[col]
    return (df[col] - g.transform("mean")) / g.transform("std").replace(0, np.nan)


for c in ["rho_proliferation", "rho_stromal", "rho_immune", "frac_dep", "support", "C_ext"]:
    M[f"z_{c}"] = z_within_arm(M, c)

rows = []


def rec(name, a, b, note=""):
    k = M[[a, b]].dropna()
    if len(k) < 20:
        return
    r = spearmanr(k[a], k[b])
    rows.append(dict(test=name, x=a, y=b, n=len(k),
                     rho=round(float(r.correlation), 3),
                     p=float(f"{r.pvalue:.3g}"), note=note))


# 1. does dependency track proliferation loading?
rec("1. dependency ~ loading", "rho_proliferation", "frac_dep", "pooled")
rec("1. dependency ~ loading", "z_rho_proliferation", "z_frac_dep", "within-arm z")
rec("1. dependency ~ stromal", "rho_stromal", "frac_dep", "pooled")
rec("1. pathway-support ~ loading", "rho_proliferation", "support", "pooled")

# 3. is C independent of loading?  (the condition that permits the decoupling)
rec("3. C ~ loading", "rho_proliferation", "C_ext", "pooled")
rec("3. C ~ loading", "z_rho_proliferation", "z_C_ext", "within-arm z")
rec("3. C ~ dependency", "C_ext", "frac_dep", "pooled (the decoupling itself)")

T = pd.DataFrame(rows)

# 2. mediation: arm-controlled slope of frac_dep on C, with and without loading
med = None
try:
    import statsmodels.formula.api as smf
    d = M.dropna(subset=["z_frac_dep", "z_C_ext", "z_rho_proliferation"]).copy()
    if len(d) > 40:
        m1 = smf.mixedlm("z_frac_dep ~ z_C_ext", d, groups=d["arm"]).fit()
        m2 = smf.mixedlm("z_frac_dep ~ z_C_ext + z_rho_proliferation", d,
                         groups=d["arm"]).fit()
        med = pd.DataFrame([
            dict(model="frac_dep ~ C", term="C", coef=round(m1.params["z_C_ext"], 3),
                 p=float(f"{m1.pvalues['z_C_ext']:.3g}"), n=len(d)),
            dict(model="frac_dep ~ C + loading", term="C",
                 coef=round(m2.params["z_C_ext"], 3),
                 p=float(f"{m2.pvalues['z_C_ext']:.3g}"), n=len(d)),
            dict(model="frac_dep ~ C + loading", term="proliferation loading",
                 coef=round(m2.params["z_rho_proliferation"], 3),
                 p=float(f"{m2.pvalues['z_rho_proliferation']:.3g}"), n=len(d))])
except Exception as exc:
    print(f"  (mixed model unavailable: {exc})")

# quartiles of loading, for the figure
M["loading_q"] = pd.qcut(M.rho_proliferation.rank(method="first"), 4,
                         labels=["Q1 low", "Q2", "Q3", "Q4 high"])
Q = (M.groupby("loading_q", observed=True)
     .agg(n=("frac_dep", "size"), frac_dep=("frac_dep", "mean"),
          support=("support", "mean"), C_ext=("C_ext", "mean"))
     .round(3))

T.to_csv(f"{OUT}/mediation.tsv", sep="\t", index=False)
Q.to_csv(f"{OUT}/loading_quartiles.tsv", sep="\t")
if med is not None:
    med.to_csv(f"{OUT}/mediation_mixed.tsv", sep="\t", index=False)

pd.set_option("display.width", 200)
print("\n" + "=" * 100)
print("CORRELATIONS")
print("=" * 100)
print(T.to_string(index=False))
print("\n" + "=" * 100)
print("BY QUARTILE OF PROLIFERATION LOADING")
print("=" * 100)
print(Q.to_string())
if med is not None:
    print("\n" + "=" * 100)
    print("MEDIATION (arm as random effect)")
    print("=" * 100)
    print(med.to_string(index=False))
print(f"\n[written] {OUT}/mediation.tsv, loading_quartiles.tsv"
      + (", mediation_mixed.tsv" if med is not None else ""))
