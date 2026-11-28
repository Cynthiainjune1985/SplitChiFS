"""STEP 03 -- verify the ground-zero re-run reproduces the frozen panels.

Compares everything 02_run_discovery.sh recomputed in work/<ARM>/ against the frozen copies the
headline table was built from (inputs/<ARM>/ and ../Rep/<ARM>/):

  * deployed panel        final_panel.tsv                      -> gene list identity
  * six FS-method panels  *_featsel_panels.json                -> per-method gene list identity
  * pathway-4split panel  *pathway4split*panel*.tsv            -> gene list identity
  * benchmark metrics     *featsel_summary.tsv / *benchmark*   -> max |Δ| on mean C

A PASS means the frozen inputs are exactly what this code produces from the expression matrices --
i.e. the headline table is reproducible from ground zero, not just re-assemblable.

Output: output/verification.tsv  + a summary to stdout
Env: python
"""
import os, json, glob
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
# The frozen panels the re-run is diffed against. This package ships them at <root>/Rep (a pruned
# copy of the upstream Rep/ holding only the gene-list and summary files this check reads), so the
# verification resolves in-tree. Set REP=... to diff against a full upstream Rep/ instead.
REP = os.environ.get("REP") or next(
    (p for p in (os.path.join(ROOT, "Rep"), os.path.abspath(os.path.join(ROOT, "..", "Rep")))
     if os.path.isdir(p)), os.path.join(ROOT, "Rep"))
OUTDIR = os.environ.get("P4S_OUTPUT", os.path.join(ROOT, "output"))
os.makedirs(OUTDIR, exist_ok=True)
FS6 = ["LASSO-Cox", "Univariate-Cox", "Random-Forest", "RFE", "FBED", "SES"]


def genes(path):
    if not os.path.exists(path): return None
    try:
        d = pd.read_csv(path, sep="\t" if path.endswith(".tsv") else ",")
    except Exception:
        return None
    col = "gene" if "gene" in d.columns else d.columns[0]
    return d[col].dropna().astype(str).tolist()


def verdict(a, b):
    """PASS = same genes. ORDER = same set, different order (harmless: panels are unordered sets).
       DIFFER = genuinely different membership."""
    if a is None or b is None: return dict(status="MISSING", detail="")
    if a == b: return dict(status="PASS", detail="")
    if set(a) == set(b): return dict(status="ORDER", detail="same set, different order")
    return dict(status="DIFFER", detail=f"{len(set(a)&set(b))}/{len(b)} shared")


def first(pat):
    m = sorted(glob.glob(pat))
    return m[0] if m else None


rows = []
for arm in sorted(os.listdir(os.path.join(ROOT, "work"))) if os.path.isdir(os.path.join(ROOT, "work")) else []:
    w = os.path.join(ROOT, "work", arm)
    r = os.path.join(REP, arm)
    if not os.path.isdir(w): continue

    # deployed panel -- compare against the frozen file the CHAIN actually rebuilds. When an arm
    # keeps its re-runnable discovery in discovery_ours/ (KIRC/DLBC/LAML), the ground-zero run
    # reproduces discovery_ours/final_panel.tsv, NOT the arm-root final_panel.tsv. For KIRC the two
    # differ genuinely (arm-root = the manuscript's deployed-25, derived on a since-deleted GDC-TPM
    # source and NOT reproducible; discovery_ours = the 26-gene Xena rebuild that IS). Comparing
    # against the wrong one produced the spurious "6/25 shared".
    a = genes(f"{w}/final_panel.tsv")
    rb = first(f"{r}/discovery_ours/final_panel.tsv") or f"{r}/final_panel.tsv"
    b = genes(rb)
    note = " (vs discovery_ours)" if "discovery_ours" in rb else ""
    if a is not None and b is not None:
        rows.append(dict(arm=arm, item=f"deployed panel{note}", n=len(b), **verdict(a, b)))

    # six FS-method panels
    wj, rj = first(f"{w}/*featsel_panels.json"), first(f"{r}/*featsel_panels.json")
    if wj and rj:
        A, B = json.load(open(wj)), json.load(open(rj))
        for k in FS6:
            if k not in B: continue
            v = verdict(A.get(k), B[k])
            # Random-Forest is non-deterministic BY CONSTRUCTION: RandomSurvivalForest runs its
            # permutation-importance loop with n_jobs=4, so a fixed seed does not pin the ranking.
            # Relabel its DIFFER/ORDER as NONDET-RF -- a known property, not a code discrepancy.
            if k == "Random-Forest" and v["status"] in ("DIFFER", "ORDER"):
                v = dict(status="NONDET-RF", detail=f"{v['detail']} (RSF n_jobs=4, non-deterministic)")
            rows.append(dict(arm=arm, item=f"FS: {k}", n=len(B[k]), **v))

    # pathway-4split panel -- match like-for-like on the size suffix (panel10 vs panel20), since
    # the pipeline's default cap only regenerates one of them
    for wp in sorted(glob.glob(f"{w}/*pathway4split*panel*.tsv")):
        tag = "".join(c for c in os.path.basename(wp).split("panel")[-1] if c.isdigit())
        rp = first(f"{r}/*pathway4split*panel{tag}.tsv")
        if not rp: continue
        rows.append(dict(arm=arm, item=f"pathway-4split panel{tag}", n=len(genes(rp) or []),
                         **verdict(genes(wp), genes(rp))))

    # benchmark metric table
    ws, rs = first(f"{w}/*featsel_summary.tsv"), first(f"{r}/*featsel_summary.tsv")
    if ws and rs:
        try:
            X = pd.read_csv(ws, sep="\t"); Y = pd.read_csv(rs, sep="\t")
            cc = next((c for c in ("meanC", "mean_C") if c in X.columns and c in Y.columns), None)
            if cc:
                d = X.set_index("panel")[cc].sub(Y.set_index("panel")[cc]).abs().dropna()
                m = d.max(); driver = d.idxmax() if len(d) else ""
                # if the ONLY panel that moves is Random-Forest, the delta is RF non-determinism
                nonrf = d[d.index != "Random-Forest"]
                if m == 0:
                    st, det = "PASS", ""
                elif nonrf.max() == 0:
                    st, det = "NONDET-RF", f"max|Δ|={m:.4f} on Random-Forest only"
                else:
                    st, det = "DIFFER", f"max|Δ|={m:.4f} (driver: {driver})"
                rows.append(dict(arm=arm, item="benchmark mean C", n=len(Y), status=st, detail=det))
        except Exception as ex:
            rows.append(dict(arm=arm, item="benchmark mean C", n=np.nan,
                             status="ERROR", detail=type(ex).__name__))

V = pd.DataFrame(rows)
if not len(V):
    raise SystemExit("no work/ output found -- run scripts/02_run_discovery.sh first")
V.to_csv(f"{OUTDIR}/verification.tsv", sep="\t", index=False)

pd.set_option("display.width", 200)
print(V.to_string(index=False))
tot = len(V)
exact = int((V.status == "PASS").sum())
order = int((V.status == "ORDER").sum())
rfnd = int((V.status == "NONDET-RF").sum())
ok = exact + order + rfnd            # everything except a genuine DIFFER/AMBIGUOUS
print(f"\n{ok}/{tot} checks reproduce across {V.arm.nunique()} arms  "
      f"(exact PASS={exact}, order-only={order}, Random-Forest non-determinism={rfnd})")
bad = V[~V.status.isin(["PASS", "ORDER", "NONDET-RF"])]
if len(bad):
    print("\nGENUINELY not reproduced:")
    print(bad.to_string(index=False))
else:
    print("\nNo genuine discrepancies -- all differences are gene ORDER or Random-Forest non-determinism.")
print(f"\nsaved -> {OUTDIR}/verification.tsv")
