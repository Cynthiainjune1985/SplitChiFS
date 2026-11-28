"""
Does the prognostic axis run through the microenvironment rather than the
tumour cell?  The mechanism test for the accuracy<->biology dissociation.

The dissociation result says external C is uncorrelated with DepMap dependency
and KEGG membership.  Both of those are CELL-INTRINSIC: DepMap screens pure
tumour cell lines, KEGG annotates tumour-cell pathways.  If the prognostic
signal in bulk tumours is largely microenvironmental, then a cell-intrinsic
assay is structurally blind to it -- which would EXPLAIN the null instead of
merely reporting it, and would turn "the deployed panel is biologically hollow"
into "prognosis is stromal/immune, and dependency screens cannot see it".

Test, per arm, per panel:
  1. score every tumour for microenvironment content -- MCPcounter populations
     (Becht et al., Genome Biology 2016: 8 immune + fibroblasts + endothelium),
     scored as the mean z of each population's marker genes
  2. score every tumour for tumour-intrinsic PROLIFERATION -- the staged
     hallmark E2F / G2M / MYC sets, same scoring
  3. build each panel's risk score with the frozen harness (CGB on within-cohort
     ranks, trained on that arm's 80%), then correlate the risk score with the
     stromal, immune and proliferation axes on the held-out samples

The prediction that would carry the reframe: data-driven panels (deployed, FS)
track stroma/immune; pathway and published panels track proliferation; and
DepMap frac_dep tracks the proliferation loading, not the stromal one.

If instead every panel loads on proliferation, the microenvironment explanation
is wrong and the decoupling needs a different mechanism -- report that.

Outputs: output/panel_loadings.tsv, output/panel_loadings_by_kind.tsv
"""
import os, sys, glob, json, warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PIPE = os.environ.get("PIPELINE", os.path.dirname(ROOT))
# REP = the per-arm gene-list source (final_panel.tsv, *featsel_panels.json,
# *pathway4split*panel*.tsv). This package ships a pruned copy at <root>/Rep, so it resolves
# in-tree; set REP=... to point at a full upstream Rep/ instead.
REP = os.environ.get("REP") or next(
    (p for p in (os.path.join(PIPE, "Rep"), os.path.abspath(os.path.join(PIPE, "..", "Rep")))
     if os.path.isdir(p)), os.path.join(PIPE, "Rep"))
OUT = os.environ.get("OUT", os.path.join(ROOT, "output"))
os.makedirs(OUT, exist_ok=True)
from scipy.stats import spearmanr
from sksurv.util import Surv
from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CGB

FS6 = {"LASSO-Cox", "Univariate-Cox", "Random-Forest", "RFE", "FBED", "SES"}
STROMA = {"Fibroblasts", "Endothelial cells"}
PROLIF_SETS = ("E2F Targets", "G2-M Checkpoint", "Myc Targets V1", "Mitotic Spindle")


def classify(n):
    b = n.rsplit("-", 1)[0] if n.rsplit("-", 1)[-1].isdigit() else n
    if b in FS6:
        return "FS-method"
    if n.lower().startswith(("ours", "deployed")):
        return "deployed"
    return "published"


# ---------------------------------------------------------------- signatures
mcp = pd.read_csv(f"{ROOT}/reference/mcpcounter_genes.txt", sep="\t")
mcp.columns = [c.strip('"') for c in mcp.columns]
gcol = [c for c in mcp.columns if "HUGO" in c][0]
pcol = [c for c in mcp.columns if "population" in c.lower()][0]
mcp[gcol] = mcp[gcol].astype(str).str.strip('"')
mcp[pcol] = mcp[pcol].astype(str).str.strip('"')
POPS = {p: set(g[gcol]) for p, g in mcp.groupby(pcol)}
IMMUNE = set().union(*[v for k, v in POPS.items() if k not in STROMA])
STROMAL = set().union(*[POPS[k] for k in STROMA if k in POPS])

hall = {}
for ln in open(f"{PIPE}/reference/hallmark_msigdb2020.gmt"):
    c = ln.rstrip("\n").split("\t")
    hall[c[0]] = set(g for g in c[2:] if g)
PROLIF = set().union(*[hall[k] for k in PROLIF_SETS if k in hall])
print(f"signatures: stromal {len(STROMAL)}, immune {len(IMMUNE)}, proliferation {len(PROLIF)}")


def zscore_mean(expr, genes):
    """mean z across the signature genes present -> one score per sample."""
    g = [x for x in genes if x in expr.index]
    if len(g) < 3:
        return None
    E = expr.loc[g]
    if getattr(E, "ndim", 2) == 1:
        E = E.to_frame().T
    Z = E.sub(E.mean(axis=1), axis=0).div(E.std(axis=1).replace(0, np.nan), axis=0)
    return Z.mean(axis=0, skipna=True).values


def rank_vec(v):
    v = np.asarray(v, float)
    o = np.full(len(v), 0.5)
    k = ~np.isnan(v)
    if k.sum() < 3:
        return o
    o[k] = (pd.Series(v[k]).rank(method="average").values - 1) / (k.sum() - 1)
    return o


def feats(expr, panel):
    cols = []
    for g in panel:
        v = expr.loc[g]
        if getattr(v, "ndim", 1) > 1:
            v = v.iloc[0]
        cols.append(rank_vec(v.values))
    return np.column_stack(cols)


def panels_for(arm):
    out = {}
    for pat in (f"{PIPE}/data/{arm}/*pathway4split*panel20.tsv",
                f"{REP}/{arm}/*pathway4split*panel20.tsv",
                f"{REP}/{arm}/pathway18_panel.tsv"):
        h = sorted(glob.glob(pat))
        if h:
            out["pathway-4split"] = (list(pd.read_csv(h[0], sep="\t").iloc[:, 0].astype(str)),
                                     "pathway")
            break
    for c in (f"{PIPE}/data/{arm}/final_panel.tsv", f"{REP}/{arm}/final_panel.tsv"):
        if os.path.exists(c):
            out["deployed"] = (list(pd.read_csv(c, sep="\t").iloc[:, 0].astype(str)), "deployed")
            break
    j = next(iter(glob.glob(f"{PIPE}/data/{arm}/*featsel_panels.json")
                  + glob.glob(f"{REP}/{arm}/*featsel_panels.json")), None)
    if j:
        for k, v in json.load(open(j)).items():
            out.setdefault(k, (list(dict.fromkeys(v)), classify(k)))
    return out


def load_arm(arm):
    d = f"{PIPE}/data/{arm}"
    tx = pd.read_csv(f"{d}/blca_log2tpm.tsv", sep="\t")
    nm = tx["gene_name"].fillna("").astype(str)
    dup = nm.duplicated(keep=False) | (nm.str.len() == 0)
    if "gene_id" in tx.columns:
        tx.loc[dup, "gene_name"] = tx.loc[dup, "gene_id"]
    tx = tx[~tx.gene_name.duplicated(keep="first")].set_index("gene_name")
    tx = tx.drop(columns=[c for c in ("gene_id", "gene_type") if c in tx.columns])
    cl = pd.read_csv(f"{d}/blca_clinical.tsv", sep="\t", index_col=0)
    cl = cl[cl.time.notna() & cl.event.notna()]
    cols = [c for c in tx.columns if c in cl.index]
    sp = pd.read_csv(f"{d}/split_ids.tsv", sep="\t").set_index("case_submitter_id")["split"]
    return (tx[cols], cl.loc[cols, "time"].values.astype(float),
            cl.loc[cols, "event"].astype(int).values,
            np.array([sp.get(c) == "train" for c in cols]))


rows = []
arms = sys.argv[1:] or sorted(os.listdir(f"{PIPE}/data"))
for arm in arms:
    if not os.path.exists(f"{PIPE}/data/{arm}/blca_log2tpm.tsv"):
        continue
    P = panels_for(arm)
    if not P:
        continue
    tx, t, e, is_tr = load_arm(arm)
    if is_tr.sum() < 30 or (~is_tr).sum() < 15:
        print(f"  {arm:<11} skipped (split too small)")
        continue
    Xtr, Xte = tx.loc[:, is_tr], tx.loc[:, ~is_tr]
    axes = {"stromal": zscore_mean(Xte, STROMAL), "immune": zscore_mean(Xte, IMMUNE),
            "proliferation": zscore_mean(Xte, PROLIF)}
    if any(v is None for v in axes.values()):
        print(f"  {arm:<11} skipped (signature genes absent)")
        continue

    for label, (genes, kind) in P.items():
        use = [g for g in dict.fromkeys(genes)
               if g in Xtr.index and np.nanstd(np.atleast_2d(Xtr.loc[g].values)[0]) > 0]
        if len(use) < 2:
            continue
        try:
            m = CGB(n_estimators=300, learning_rate=0.1, random_state=42).fit(
                feats(Xtr, use), Surv.from_arrays(e[is_tr].astype(bool),
                                                  np.clip(t[is_tr], 1e-3, None)))
            s = m.predict(feats(Xte, use))
        except Exception:
            continue
        if not np.isfinite(s).all() or np.std(s) == 0:
            continue
        r = dict(arm=arm, panel=label, kind=kind, n_genes=len(genes))
        for ax, v in axes.items():
            k = np.isfinite(v) & np.isfinite(s)
            r[f"rho_{ax}"] = float(spearmanr(s[k], v[k]).correlation) if k.sum() > 10 else np.nan
        rows.append(r)
    print(f"  {arm:<11} {len(P)} panels", flush=True)

T = pd.DataFrame(rows)
T["tme_minus_prolif"] = T[["rho_stromal", "rho_immune"]].abs().max(1) - T.rho_proliferation.abs()
T.to_csv(f"{OUT}/panel_loadings.tsv", sep="\t", index=False)

K = (T.groupby("kind")
     .agg(n=("panel", "size"), arms=("arm", "nunique"),
          rho_stromal=("rho_stromal", "mean"), rho_immune=("rho_immune", "mean"),
          rho_proliferation=("rho_proliferation", "mean"),
          tme_minus_prolif=("tme_minus_prolif", "mean"))
     .round(3).sort_values("tme_minus_prolif", ascending=False))
K.to_csv(f"{OUT}/panel_loadings_by_kind.tsv", sep="\t")

pd.set_option("display.width", 200)
print("\n" + "=" * 104)
print(f"TME MECHANISM -- risk-score correlation with microenvironment vs proliferation "
      f"({T.arm.nunique()} arms, {len(T)} panels)")
print("=" * 104)
print(K.to_string())
print("\n(|rho| with stroma/immune minus |rho| with proliferation; >0 = panel tracks the "
      "microenvironment more than the tumour cell)")
print(f"\n[written] {OUT}/panel_loadings.tsv, {OUT}/panel_loadings_by_kind.tsv")
