"""
STEP 04 -- is the loading -> dependency link real biology, or a cell-cycle tautology?

THE OBJECTION THIS ANSWERS.  Step 02/03 report that a panel's DepMap dependency content is set by
how strongly it loads on tumour proliferation. But proliferation is scored from hallmark E2F / G2M /
MYC / mitotic-spindle sets, and those are exactly the genes DepMap calls COMMON-ESSENTIAL -- required
by any dividing cell line. So the finding can be read as "panels containing cell-cycle genes contain
essential genes", which is definitional and says nothing about cancer biology. H2 in MECHANISM.md
even says it out loud: proliferation genes are essential in cell lines "by construction".

THE TEST.  Split DepMap dependency into two kinds and redo the mechanism on each:

  COMMON-ESSENTIAL  a gene depleted in (nearly) every cell line regardless of lineage. Hitting one
                    tells you the panel contains housekeeping machinery, not that the tumour depends
                    on it selectively.
  SELECTIVE         a gene depleted in some lines and not others -- the kind a targeted therapy is
                    built on, and the kind "our panel reveals cancer biology" is meant to mean.

`frac_dep` as used everywhere else counts BOTH. If the loading -> dependency relationship survives on
SELECTIVE dependencies alone, the mechanism is not a cell-cycle artefact. If it collapses, then what
step 03 measured was the tautology, and the mechanism claim must be narrowed to say so.

DEFINITIONS, both computed from reference/depmap/CRISPRGeneEffect.csv (Chronos scores, cell lines x
genes), applied to the same mapped panel genes the rest of the package uses:

  dependency call   mean Chronos < -0.5                     (identical to biology_all_panels.py)
  common-essential  depleted (< -0.5) in >= ESS_FRAC of lines
  selective         a dependency that is NOT common-essential

ESS_FRAC = 0.90 is the conventional cut. The sweep at the end reports 0.80 / 0.90 / 0.95 so the
result cannot rest on one arbitrary threshold.

Inputs : ../reference/depmap/CRISPRGeneEffect.csv, output/panel_loadings.tsv,
         ../output/pathway4split_crossarm.tsv, panel gene lists via scripts/_arm_io.py
Outputs: output/selective_dependency.tsv, output/selective_by_panel.tsv
"""
import os
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PIPE = os.path.dirname(ROOT)
OUT = os.environ.get("OUT", os.path.join(ROOT, "output"))
sys.path.insert(0, f"{PIPE}/scripts")
from _arm_io import panels_for, EXCLUDE_ARMS

DEP_CUT = -0.5
C_TOL = 0.02
SWEEP = [0.80, 0.90, 0.95]
ESS_FRAC = 0.90

print("[04] reading DepMap Chronos matrix (~430 MB)...", flush=True)
D = pd.read_csv(f"{PIPE}/reference/depmap/CRISPRGeneEffect.csv", index_col=0)
D.columns = [c.split(" (")[0].strip() for c in D.columns]       # "TP53 (7157)" -> "TP53"
D = D.loc[:, ~D.columns.duplicated()]
mean_eff = D.mean(axis=0)
frac_lines_dep = (D < DEP_CUT).mean(axis=0)
print(f"[04] {D.shape[0]} cell lines x {D.shape[1]} genes")
for f in SWEEP:
    print(f"[04]   common-essential at >= {f:.0%} of lines: "
          f"{int((frac_lines_dep >= f).sum())} genes")

ESS = {f: set(frac_lines_dep.index[frac_lines_dep >= f]) for f in SWEEP}
IS_DEP = set(mean_eff.index[mean_eff < DEP_CUT])

# ---- per-panel dependency, split by kind ------------------------------------------------
rows = []
arms = sorted(a for a in os.listdir(f"{PIPE}/inputs")
              if os.path.isdir(f"{PIPE}/inputs/{a}") and a not in EXCLUDE_ARMS)
for arm in arms:
    for _, (name, genes) in sorted(panels_for(arm).items()):
        mapped = [g for g in dict.fromkeys(genes) if g in mean_eff.index]
        if not mapped:
            continue
        dep = [g for g in mapped if g in IS_DEP]
        r = dict(arm=arm, panel=name, n_mapped=len(mapped),
                 frac_dep=len(dep) / len(mapped))
        for f in SWEEP:
            sel = [g for g in dep if g not in ESS[f]]
            com = [g for g in dep if g in ESS[f]]
            r[f"frac_sel_{int(f*100)}"] = len(sel) / len(mapped)
            r[f"frac_ess_{int(f*100)}"] = len(com) / len(mapped)
        rows.append(r)
S = pd.DataFrame(rows)
S.to_csv(f"{OUT}/selective_by_panel.tsv", sep="\t", index=False)
print(f"[04] {len(S)} panels scored across {S.arm.nunique()} arms")
tot = S.frac_dep.sum()
print(f"[04] of all dependency calls, common-essential accounts for "
      f"{S[f'frac_ess_{int(ESS_FRAC*100)}'].sum()/tot:.0%} at the {ESS_FRAC:.0%} cut")

# ---- redo the mechanism on each dependency kind -----------------------------------------
L = pd.read_csv(f"{OUT}/panel_loadings.tsv", sep="\t")
X = pd.read_csv(f"{PIPE}/output/pathway4split_crossarm.tsv", sep="\t").rename(
    columns={"meanC_ext": "C_ext"})
M = (L.merge(S, on=["arm", "panel"], how="inner")
       .merge(X[["arm", "panel", "C_ext"]], on=["arm", "panel"], how="left"))
M = M.dropna(subset=["rho_proliferation"]).copy()
print(f"[04] {len(M)} panels with loadings + split dependency, {M.arm.nunique()} arms")


def zw(d, cols):
    d = d.copy()
    for c in cols:
        d["z_" + c] = d.groupby("arm")[c].transform(
            lambda s: (s - s.mean()) / s.std(ddof=0) if s.std(ddof=0) > 0 else np.nan)
    return d[d.groupby("arm")[cols[0]].transform("size") >= 3]


out = []
for f in SWEEP:
    sc, ec = f"frac_sel_{int(f*100)}", f"frac_ess_{int(f*100)}"
    Z = zw(M, ["rho_proliferation", sc, ec, "frac_dep"]).dropna(
        subset=["z_rho_proliferation", "z_" + sc, "z_" + ec])
    for lab, col in [("ALL dependencies (as published)", "frac_dep"),
                     ("COMMON-ESSENTIAL only", ec),
                     ("SELECTIVE only", sc)]:
        zz = Z.dropna(subset=["z_" + col])
        r, p = spearmanr(zz["z_rho_proliferation"], zz["z_" + col])
        out.append(dict(threshold=f"{f:.0%}", dependency_kind=lab,
                        test="loading -> dependency (within-arm z)",
                        rho=round(float(r), 4), p=f"{p:.3g}", n=len(zz),
                        arms=zz.arm.nunique()))

# ---- and the matched-C pair test, per dependency kind ------------------------------------
sc, ec = f"frac_sel_{int(ESS_FRAC*100)}", f"frac_ess_{int(ESS_FRAC*100)}"
Z = zw(M.dropna(subset=["C_ext"]), ["rho_proliferation", sc, ec, "frac_dep"])
pairs = []
for arm, g in Z.groupby("arm"):
    g = g.reset_index(drop=True)
    for i in range(len(g)):
        for j in range(i + 1, len(g)):
            if abs(g.C_ext[i] - g.C_ext[j]) > C_TOL:
                continue
            hi, lo = (i, j) if g.rho_proliferation[i] > g.rho_proliferation[j] else (j, i)
            pairs.append(dict(arm=arm,
                              d_all=g.frac_dep[hi] - g.frac_dep[lo],
                              d_sel=g[sc][hi] - g[sc][lo],
                              d_ess=g[ec][hi] - g[ec][lo]))
P = pd.DataFrame(pairs)
for lab, col in [("ALL dependencies (as published)", "d_all"),
                 ("COMMON-ESSENTIAL only", "d_ess"),
                 ("SELECTIVE only", "d_sel")]:
    nz = P[P[col] != 0]
    try:
        w = wilcoxon(P[col]).pvalue
    except Exception:
        w = np.nan
    out.append(dict(threshold=f"{ESS_FRAC:.0%}", dependency_kind=lab,
                    test=f"matched-C pairs (|dC|<={C_TOL}): higher-loading panel richer",
                    rho=f"{int((P[col] > 0).sum())}/{len(nz)}", p=f"{w:.3g}",
                    n=len(P), arms=P.arm.nunique()))

R = pd.DataFrame(out)
R.to_csv(f"{OUT}/selective_dependency.tsv", sep="\t", index=False)
print()
print(R.to_string(index=False))
print(f"\n[written] {OUT}/selective_dependency.tsv, {OUT}/selective_by_panel.tsv")
