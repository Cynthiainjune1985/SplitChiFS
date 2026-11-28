"""Biology metrics for EVERY panel in all 21 arms, on one uniform definition.

    python AgainstRandom/code/biology_all_panels.py

WHY THIS EXISTS.  The frozen `pathway4split_crossarm.tsv` carries biology for the panels that
were current when it was built, so four of the canonical deployed panels -- CESC, LAML, LGG,
SKCM -- have no row, and the dissociation test ran on 16 arms instead of 21. Rather than patch
four cells, this recomputes all three axes for every panel in every arm from the same DepMap and
KEGG references, so the deployed, FS-method, published and pathway classes are all measured the
same way in the same run.

DEFINITIONS, identical to the package's functional pass except where noted:

  frac_dep     fraction of MAPPED panel genes whose mean DepMap Chronos gene effect is < -0.5
               (pan-cancer). Genes absent from DepMap are excluded from the denominator, so a
               panel is never penalised for genes DepMap does not screen.
  n_enriched   KEGG pathways at BH q < 0.10 by hypergeometric over-representation, background =
               the union of genes in the KEGG gmt.
  support      |panel ∩ (genes in enriched pathways ∪ genes in the core cancer-pathway set)|
               / |panel|.

               DEPARTURE FROM THE ORIGINAL, stated because it changes the number: the package's
               version also unions a HAND-CURATED per-tumour driver list. Those lists exist for
               only 13 arms and are, by their own docstring, "hand-entered, not machine-verified".
               Including them for some arms and not others would make a 21-arm comparison
               incoherent, so they are dropped here and the same driver-free definition is
               applied to every panel. Support values are therefore slightly LOWER than the
               frozen table's across the board, and comparable within this run only.

Read-only on the rest of the package. Output: AgainstRandom/output/biology_all_panels.tsv
"""
import os, sys, glob, json, warnings
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOTA = os.path.dirname(HERE)
SRC = os.path.dirname(ROOTA)
sys.path.insert(0, f"{SRC}/scripts")
from _arm_io import panels_for, EXCLUDE_ARMS

CORE_KEGG = ("hsa05200", "hsa05202", "hsa04010", "hsa04151", "hsa04115", "hsa04110",
             "hsa04310", "hsa04350", "hsa04520", "hsa04068", "hsa04210")


def kegg():
    M = {}
    for ln in open(f"{SRC}/reference/kegg_hsa.gmt"):
        f = ln.rstrip("\n").split("\t")
        if len(f) > 2:
            M[f[0]] = set(f[2:])
    return M


def depmap():
    d = pd.read_csv(f"{SRC}/reference/depmap/CRISPRGeneEffect.csv", index_col=0, low_memory=False)
    d.columns = [str(c).split(" (")[0].strip() for c in d.columns]
    return d.mean(axis=0)                       # pan-cancer mean Chronos effect per gene


KG = kegg()
UNIV = set().union(*KG.values())
CORE = set().union(*[KG[k] for k in KG if any(k.startswith(c) for c in CORE_KEGG)])
DE = depmap()
print(f"KEGG: {len(KG)} pathways, {len(UNIV)} background genes | DepMap: {len(DE)} genes")

rows = []
for arm in sorted(os.path.basename(x) for x in glob.glob(f"{SRC}/inputs/*")
                  if os.path.isdir(x) and os.path.basename(x) not in EXCLUDE_ARMS):
    P = {nm: g for _, (nm, g) in panels_for(arm).items()}
    for nm, genes in P.items():
        g = sorted({str(x) for x in genes if str(x).strip()})
        if not g:
            continue
        mapped = [x for x in g if x in DE.index]
        frac_dep = float(np.mean([DE[x] < -0.5 for x in mapped])) if mapped else np.nan
        gs = set(g) & UNIV
        enr, hit = 0, set()
        if gs:
            pv = {}
            for k, s in KG.items():
                ov = len(gs & s)
                if ov >= 2:
                    pv[k] = hypergeom.sf(ov - 1, len(UNIV), len(s), len(gs))
            if pv:
                ks = sorted(pv, key=pv.get); m = len(pv); run = 1.0
                for r, k in enumerate(ks[::-1]):
                    run = min(run, pv[k] * m / (m - r))
                    if run < 0.10:
                        enr += 1; hit |= KG[k]
        support = len(set(g) & (hit | CORE)) / len(g)
        rows.append(dict(arm=arm, panel=nm, n_genes=len(g), n_mapped=len(mapped),
                         frac_dep=round(frac_dep, 4) if frac_dep == frac_dep else np.nan,
                         n_enriched=enr, support=round(support, 4)))
    print(f"  {arm:<11} {len(P)} panels", flush=True)

B = pd.DataFrame(rows)
B.to_csv(f"{ROOTA}/output/biology_all_panels.tsv", sep="\t", index=False)
print(f"\n[written] {len(B)} panels across {B.arm.nunique()} arms "
      f"-> AgainstRandom/output/biology_all_panels.tsv")
