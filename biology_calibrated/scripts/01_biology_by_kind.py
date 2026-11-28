"""
Panel biology by kind, size-calibrated -- from ground zero.

Recomputes DepMap CRISPR dependency and KEGG over-representation for every panel
in every arm, groups them by kind, and adds the piece the existing tables lack:
a null calibrated to PANEL SIZE.

WHY SIZE CALIBRATION.  frac_dep and biological_support are both fractions of
panel genes.  Panels here run from 1 to 537 genes, and the pathway-4split panels
are systematically the smallest (median ~7 against ~18 for deployed), so raw
cross-kind comparisons partly measure size.  Each panel is therefore compared to
20,000 random panels of ITS OWN size drawn from the same arm's expressed
universe, and additionally to an expression-decile-matched draw, since highly
expressed genes are more often essential.

CLASSIFICATION PITFALL, fixed here.  Several arms name their feature-selection
panels with a size suffix -- LASSO-Cox-12, SES-12, RFE-12 and so on.  Matching
the six method names exactly puts those in the "published" bucket, which drags
the published means down (in a 9-arm test: KEGG support 0.366 instead of 0.421,
frac_dep 0.118 instead of 0.152) and invents published signatures for arms that
have none, e.g. PAAD.  The trailing -<K> is stripped before matching.

Reads only the staged copies under Pipeline/ (data/, reference/) plus each arm's
featsel_panels.json, so it runs wherever the pipeline is checked out.

Usage:  01_biology_by_kind.py [ARM ...]
Env:    PIPELINE (default /UPSTREAM/MS/Pipeline), N_PERM, OUT
Outputs: <OUT>/biology_by_panel.tsv, <OUT>/biology_by_kind.tsv
"""
import os, sys, glob, json, warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
from scipy.stats import hypergeom, norm

PIPE = os.environ.get("PIPELINE", "/UPSTREAM/MS/Pipeline")
# REP = the per-arm gene-list source (final_panel.tsv, *featsel_panels.json,
# *pathway4split*panel*.tsv). This package ships a pruned copy at <root>/Rep, so it resolves
# in-tree; set REP=... to point at a full upstream Rep/ instead.
REP = os.environ.get("REP") or next(
    (p for p in (os.path.join(PIPE, "Rep"), os.path.abspath(os.path.join(PIPE, "..", "Rep")))
     if os.path.isdir(p)), os.path.join(PIPE, "Rep"))
OUT = os.environ.get("OUT", os.path.join(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))), "tables"))
N_PERM = int(os.environ.get("N_PERM", 20000))
N_SUP_PERM = 300
os.makedirs(OUT, exist_ok=True)

FS6 = {"LASSO-Cox", "Univariate-Cox", "Random-Forest", "RFE", "FBED", "SES"}
CANCER_KEGG = ("hsa05200", "hsa05202", "hsa04010", "hsa04151", "hsa04115", "hsa04110",
               "hsa04310", "hsa04350", "hsa04520", "hsa04068", "hsa04210", "hsa05224")
DRIVERS = {"TP53", "PIK3CA", "GATA3", "MAP3K1", "CDH1", "PTEN", "ERBB2", "ESR1", "MYC",
           "CCND1", "RB1", "BRCA1", "BRCA2", "AKT1", "FOXA1", "KRAS", "EGFR", "NRAS",
           "BRAF", "APC", "SMAD4", "IDH1", "IDH2", "VHL", "NF1", "ARID1A", "KMT2C",
           "CDKN2A", "MYCN", "CTNNB1", "STK11", "KEAP1", "RUNX1", "NPM1", "FLT3"}


def classify(name):
    base = name.rsplit("-", 1)[0] if name.rsplit("-", 1)[-1].isdigit() else name
    if base in FS6:
        return "FS-method"
    if name.lower().startswith("ours") or name.lower().startswith("deployed"):
        return "deployed"
    return "published"


def panels_for(arm):
    """-> {label: (genes, kind)}; pathway + deployed + six FS + published."""
    out = {}
    for pat in (f"{PIPE}/data/{arm}/*pathway4split*panel*.tsv",
                f"{REP}/{arm}/*pathway4split*panel20.tsv",
                f"{REP}/{arm}/pathway18_panel.tsv"):
        hits = sorted(glob.glob(pat))
        if hits:
            for h in hits:
                lab = "pathway-4split" if len(hits) == 1 else \
                    f"pathway-4split[{os.path.basename(h).split('panel')[-1].split('.')[0]}]"
                out[lab] = (list(pd.read_csv(h, sep="\t").iloc[:, 0].astype(str)), "pathway")
            break
    for c in (f"{PIPE}/data/{arm}/final_panel.tsv", f"{REP}/{arm}/final_panel.tsv"):
        if os.path.exists(c):
            out["deployed-final"] = (
                list(pd.read_csv(c, sep="\t").iloc[:, 0].astype(str)), "deployed")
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
    sp = pd.read_csv(f"{d}/split_ids.tsv", sep="\t").set_index("case_submitter_id")["split"]
    tr = [c for c in tx.columns if sp.get(c) == "train"]
    return tx[tr] if tr else tx


# ------------------------------------------------------------- references
crispr = pd.read_csv(f"{PIPE}/reference/depmap/CRISPRGeneEffect.csv", index_col=0)
crispr.columns = [c.split(" (")[0] for c in crispr.columns]
EFF = crispr.mean(0)
sets = {}
for ln in open(f"{PIPE}/reference/kegg_hsa.gmt"):
    c = ln.rstrip("\n").split("\t")
    sets[c[0]] = set(g for g in c[2:] if g and g != "NA")
CANCER_GENES = set().union(*[gs for nm, gs in sets.items()
                             if nm.split("_")[0] in CANCER_KEGG])


def ora(genes, universe):
    G = set(genes) & universe
    M, N = len(universe), len(G)
    if N == 0:
        return 0, np.nan
    rows = []
    for nm, gs in sets.items():
        s = gs & universe
        k = len(G & s)
        if k >= 2:
            rows.append((hypergeom.sf(k - 1, M, len(s), N), G & s))
    enr, n_enr = set(), 0
    if rows:
        rows.sort()
        p = np.array([r[0] for r in rows])
        m = len(p)
        q = (p * m / (np.arange(m) + 1)).clip(0, 1)
        q = np.minimum.accumulate(q[::-1])[::-1]
        n_enr = int((q < 0.10).sum())
        for i in range(n_enr):
            enr |= rows[i][1]
    return n_enr, len(G & (enr | (CANCER_GENES & universe) | DRIVERS)) / max(len(G), 1)


arms = [a for a in sys.argv[1:]] or sorted(os.listdir(f"{PIPE}/data"))
rng = np.random.default_rng(42)
rows = []
for arm in arms:
    if not os.path.exists(f"{PIPE}/data/{arm}/blca_log2tpm.tsv"):
        continue
    P = panels_for(arm)
    if not P:
        print(f"  {arm:<11} no panels", flush=True)
        continue
    Xtr = load_arm(arm)
    med = Xtr.median(axis=1)
    universe = set(med.index[med >= 1.0])
    uni_list = sorted(universe)
    dm = sorted(universe & set(EFF.index[np.isfinite(EFF)]))
    E = EFF.reindex(dm).values
    dec = pd.qcut(pd.Series(med.reindex(dm).values), 10, labels=False,
                  duplicates="drop").values
    by_dec = {k: np.where(dec == k)[0] for k in np.unique(dec)}
    pos = {g: i for i, g in enumerate(dm)}
    cache_sup = {}

    for label, (genes, kind) in P.items():
        ix = np.array([pos[g] for g in dict.fromkeys(genes) if g in pos])
        fd = me = p_fd = p_me = np.nan
        if len(ix):
            fd, me = float((E[ix] < -0.5).mean()), float(E[ix].mean())
            d0 = rng.integers(0, len(E), size=(N_PERM, len(ix)))
            md = np.empty((N_PERM, len(ix)), dtype=np.int64)
            for j, k in enumerate(dec[ix]):
                pool = by_dec[k]
                md[:, j] = pool[rng.integers(0, len(pool), N_PERM)]
            p_fd = float((((E[md] < -0.5).mean(1) >= fd).sum() + 1) / (N_PERM + 1))
            p_me = float(((E[md].mean(1) <= me).sum() + 1) / (N_PERM + 1))
        n_enr, sup = ora(genes, universe)
        ns = len(set(genes) & universe)
        if ns not in cache_sup:
            cache_sup[ns] = np.array([ora([uni_list[j] for j in
                                           rng.integers(0, len(uni_list), max(ns, 1))],
                                          universe)[1] for _ in range(N_SUP_PERM)])
        sn = cache_sup[ns]
        rows.append(dict(arm=arm, panel=label, kind=kind, n_genes=len(genes),
                         n_mapped=len(ix), frac_dep=fd, mean_effect=me,
                         p_frac_dep=p_fd, p_mean_effect=p_me,
                         n_enriched=n_enr, support=sup,
                         p_support=float(((sn >= sup).sum() + 1) / (len(sn) + 1))
                         if sup == sup else np.nan))
    print(f"  {arm:<11} {len(P)} panels", flush=True)

T = pd.DataFrame(rows)
T.to_csv(f"{OUT}/biology_by_panel.tsv", sep="\t", index=False)


def stouffer(ps):
    ps = np.clip(pd.Series(ps).dropna().values.astype(float), 1e-6, 1 - 1e-6)
    return float(norm.sf(norm.isf(ps).sum() / np.sqrt(len(ps)))) if len(ps) else np.nan


K = (T.groupby("kind")
     .agg(n_panels=("panel", "size"), n_arms=("arm", "nunique"),
          median_n_genes=("n_genes", "median"),
          KEGG_support=("support", "mean"), frac_dep=("frac_dep", "mean"),
          n_enriched=("n_enriched", "mean"))
     .round(4).sort_values("KEGG_support", ascending=False))
K["panels_support_p05"] = T[T.p_support < 0.05].groupby("kind").size().reindex(K.index).fillna(0).astype(int)
K["panels_dep_p05"] = T[T.p_frac_dep < 0.05].groupby("kind").size().reindex(K.index).fillna(0).astype(int)
K["stouffer_support"] = [float(f"{stouffer(T[T.kind == k].p_support):.3g}") for k in K.index]
K["stouffer_dep"] = [float(f"{stouffer(T[T.kind == k].p_frac_dep):.3g}") for k in K.index]
K.to_csv(f"{OUT}/biology_by_kind.tsv", sep="\t")

pd.set_option("display.width", 200)
print("\n" + "=" * 128)
print(f"BIOLOGY BY KIND -- {T.arm.nunique()} arms, {len(T)} panels, size-matched nulls")
print("=" * 128)
print(K.to_string())
print(f"\n[written] {OUT}/biology_by_panel.tsv, {OUT}/biology_by_kind.tsv")
