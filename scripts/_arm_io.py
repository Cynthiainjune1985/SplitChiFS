"""Shared arm I/O: gene-list resolution and cohort loading.

Lifted verbatim out of 10_score_meanzrank.py so the capacity check and the clinical module
resolve panels and cohorts THE SAME WAY.  When these drifted apart in an earlier revision the
two analyses silently disagreed about which panels an arm even had, so they now share one
implementation rather than two copies.
"""
import os, json, glob, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
from lifelines import CoxPHFitter

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = f"{ROOT}/data"

# THE ANALYSIS SET IS 19 CANCERS. `inputs/` and `discovery/` each hold 21 directories, and every
# script that enumerated them independently reported a different denominator -- which is how
# "11 of 21" reached RESULTS_SUMMARY.md while deployed_canonical.tsv carried 19 rows. Defined once
# here and imported, so the arm set cannot drift between steps again.
#
# TARGET_ALL duplicates ALL exactly: same deployed panel (ours-BALL-27, identical gene list), same
# external cohort (MP2PRT), identical C -- one measurement counted twice.
# GBM duplicates LGG as glioma, and LGG carries 850 external patients over 5 cohorts against GBM's
# 157 over 3, so the glioma arm with the weaker external base is the one dropped.
EXCLUDE_ARMS = {"GBM", "TARGET_ALL"}


def analysis_arms(where=None):
    """The 19 arms every table in this package reports on."""
    import glob as _g
    base = where or f"{ROOT}/inputs"
    return sorted(os.path.basename(x) for x in _g.glob(f"{base}/*")
                  if os.path.isdir(x) and os.path.basename(x) not in EXCLUDE_ARMS)
norm = lambda x: str(x).lower().replace("-", "").replace("_", "")


def rank_vec(v):
    v = np.asarray(v, float); o = np.full(len(v), 0.5); k = ~np.isnan(v)
    if k.sum() < 3: return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1); return o


def gene_col(path):
    """First column as a gene list, tolerating the headerless final_panel.tsv some arms ship.

    CESC and SKCM write final_panel.tsv with no header row, so reading it with the default
    header=0 silently eats the first gene and the panel then fails to match its name
    (`ours-23` instead of `ours-24`).  Detect the header rather than assume it."""
    try: first = open(path).readline().split("\t")[0].strip().lower()
    except Exception: return []
    hdr = 0 if first in ("gene", "gene_name", "genes", "symbol", "panel") else None
    try: d = pd.read_csv(path, sep="\t", header=hdr)
    except Exception: return []
    col = d.columns[0]
    return [str(x) for x in d[col].dropna() if str(x).strip()]


def panels_for(arm):
    """Every panel gene list this package can resolve for the arm, keyed by normalised name."""
    P = {}
    for jf in (sorted(glob.glob(f"{D}/{arm}/*panels.json"))
               + sorted(glob.glob(f"{ROOT}/inputs/{arm}/*panels.json"))
               + sorted(glob.glob(f"{ROOT}/Rep/{arm}/*panels.json"))):
        try: j = json.load(open(jf))
        except Exception: continue
        for k, v in j.items():
            if isinstance(v, list) and v: P.setdefault(norm(k), (k, [str(x) for x in v]))
    # pathway panels are frozen under inputs/ for the original arms and under data/ for the
    # four added here; final_panel.tsv may also sit in a discovery_* subfolder
    for f in (sorted(glob.glob(f"{D}/{arm}/*pathway4split*panel*.tsv"))
              + sorted(glob.glob(f"{ROOT}/inputs/{arm}/*pathway4split*panel*.tsv"))
              + [f"{D}/{arm}/final_panel.tsv"]
              + sorted(glob.glob(f"{D}/{arm}/discovery_*/final_panel.tsv"))
              + sorted(glob.glob(f"{ROOT}/Rep/{arm}/final_panel.tsv"))):
        if not os.path.exists(f): continue
        g = gene_col(f)
        if not g: continue
        if "final_panel" in f:
            P.setdefault(norm(f"ours-{len(g)}"), (f"ours-{len(g)}", g))
        else:
            tag = "".join(c for c in os.path.basename(f).split("panel")[-1] if c.isdigit()) or "20"
            P.setdefault(norm(f"pathway-4split-{tag}"), (f"pathway-4split-{tag}", g))
    return P


def load_arm(arm):
    p = f"{D}/{arm}"
    roots = [p] + sorted(glob.glob(f"{p}/discovery_*"))
    exf = clf = spf = None
    for r in roots:
        e = next((f for f in [f"{r}/blca_log2tpm.tsv", *sorted(glob.glob(f"{r}/*log2tpm.tsv"))]
                  if os.path.exists(f)), None)
        c = next((f for f in [f"{r}/blca_clinical.tsv", *sorted(glob.glob(f"{r}/*clinical.tsv"))]
                  if os.path.exists(f)), None)
        s = f"{r}/split_ids.tsv"
        if e and c and os.path.exists(s): exf, clf, spf = e, c, s; break
    if not exf: return None
    clin = pd.read_csv(clf, sep="\t", index_col=0)
    sp = pd.read_csv(spf, sep="\t")
    idc = "case_submitter_id" if "case_submitter_id" in sp.columns else sp.columns[0]
    TR = [s for s in sp[sp.split == "train"][idc] if s in clin.index]
    tx = pd.read_csv(exf, sep="\t")
    gc = "gene_name" if "gene_name" in tx.columns else tx.columns[0]
    tx = tx[~tx[gc].duplicated(keep="first")].set_index(gc)
    tx = tx[[c for c in tx.columns if c in clin.index]]
    if not TR or not len(tx.columns): return None
    ttr = clin.loc[TR, "time"].values.astype(float)
    etr = clin.loc[TR, "event"].astype(int).values
    COH = []
    for d in (sorted(glob.glob(f"{p}/external_data/*/")) + sorted(glob.glob(f"{p}/external_recovered/*/"))
              + sorted(glob.glob(f"{p}/external/*/"))):   # TARGET_ALL uses external/
        nm = os.path.basename(d.rstrip("/"))
        # METABRIC and SCAN-B are written gzipped by 12_build_brca_cohorts.py -- ~3 GB of text
        # uncompressed. pandas decompresses by extension, so accept either.
        ef = next((x for x in (f"{d}/expr_symbol.tsv", f"{d}/expr_symbol.tsv.gz")
                   if os.path.exists(x)), None)
        cf = f"{d}/clinical_os.tsv"
        if not (ef and os.path.exists(cf)): continue
        E = pd.read_csv(ef, sep="\t", index_col=0); E = E[~E.index.duplicated(keep="first")]
        cl = pd.read_csv(cf, sep="\t", index_col=0)
        if "time" not in cl.columns: continue
        E.columns = E.columns.astype(str); cl.index = cl.index.astype(str)
        ss = [x for x in cl.index if x in E.columns]
        if len(ss) < 10: continue
        COH.append((nm, E, ss, cl.loc[ss, "time"].values.astype(float),
                    cl.loc[ss, "event"].astype(int).values))
    for ez in sorted(glob.glob(f"{p}/cache/*_expr.tsv.gz")):
        nm = os.path.basename(ez).replace("_expr.tsv.gz", "")
        cf = f"{p}/cache/{nm}_surv.tsv"
        if not os.path.exists(cf): continue
        E = pd.read_csv(ez, sep="\t", index_col=0); E = E[~E.index.duplicated(keep="first")]
        cl = pd.read_csv(cf, sep="\t", index_col=0)
        if "time" not in cl.columns: continue
        E.columns = E.columns.astype(str); cl.index = cl.index.astype(str)
        ss = [x for x in cl.index if x in E.columns]
        if len(ss) < 10: continue
        COH.append((nm, E, ss, cl.loc[ss, "time"].values.astype(float),
                    cl.loc[ss, "event"].astype(int).values))
    return tx, TR, ttr, etr, COH
