"""STEP 00a -- rebuild the SKCM inputs that were lost with the manuscript data.

The manuscript's `Cancer/SKCM/00_prep_split.py` read GDC STAR-Counts TPM from
/mnt/data/cynthia/data/data/tcga_skcm/processed, deleted with the MS data loss. Neither the
TCGA training matrix NOR the external expression matrices survived (only the curated
`clinical_os.tsv` for the three GEO cohorts did). This rebuilds all of it from public sources.

  * TCGA-SKCM discovery matrix <- **GDC STAR-Counts TPM** (TCGA-SKCM.star_tpm, gencode v36,
    60,660 features incl. lincRNA / IG / pseudogenes) -- the SAME source the manuscript used
    + OS from the Xena SKCM clinicalMatrix.
    MELANOMA-SPECIFIC: TCGA-SKCM is mostly metastatic. The manuscript used one tumour per case,
    "metastatic-preferred" (368 met + 103 primary) -- so we keep -06 (metastatic) when present
    and fall back to -01 (primary), one aliquot per patient.
  * GSE65904 (GPL10558, Illumina HT-12 V4)  -> external_data/GSE65904/expr_symbol.tsv
  * GSE54467 (GPL6884,  Illumina HumanWG-6) -> external_data/GSE54467/expr_symbol.tsv
  * GSE19234 (GPL570,   Affymetrix)         -> external_data/GSE19234/expr_symbol.tsv
    probe -> symbol via the GEO platform tables; multi-probe collapsed (max-variance probe).
    The curated clinical_os.tsv for all three is PRESERVED from Cancer/SKCM -- their endpoints
    differ (DSS / MSS / OS) and were hand-derived, so they are not re-derived here.

This now uses the manuscript's OWN feature universe (all 25 manuscript panel genes are present),
so the discovery is run on like-for-like input. The manuscript's own outputs are kept
untouched in _manuscript_reference/.
Env: python
"""
import os, gzip, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
D = os.path.dirname(os.path.abspath(__file__))

# ---------------- TCGA-SKCM (GDC STAR-Counts TPM -- the paper's source) ----------------
print("== TCGA-SKCM from GDC STAR-Counts TPM (gencode v36, ~60.6k features) ==")
ex = pd.read_csv(f"{D}/TCGA-SKCM.star_tpm.tsv.gz", sep="\t", index_col=0)
pm = pd.read_csv(f"{D}/gencode.v36.probemap", sep="\t").set_index("id")
ex.index = ex.index.astype(str)
sym = pm.reindex(ex.index)["gene"]
gid = pd.Series(ex.index, index=ex.index)
# GDC star_tpm from Xena is log2(TPM+1) already -- matches the manuscript's log2(TPM+1)
# one aliquot per patient, metastatic (-06) preferred over primary (-01)
pat = {}
for c in ex.columns:
    p = c[:12]; typ = c[13:15]
    if typ not in ("06", "01"): continue
    if p not in pat or (typ == "06" and pat[p][13:15] == "01"): pat[p] = c
keep_cols = sorted(pat.values())
n_met = sum(1 for c in keep_cols if c[13:15] == "06"); n_pri = len(keep_cols) - n_met
ex = ex[keep_cols]
print(f"  one tumour per case: {len(keep_cols)} ({n_met} metastatic, {n_pri} primary)")
ex.columns = [c[:15] for c in ex.columns]     # TCGA-XX-XXXX-06 style, matches clinical

cm = pd.read_csv(f"{D}/TCGA_SKCM_clinical.tsv", sep="\t", low_memory=False)
scol = "sampleID" if "sampleID" in cm.columns else cm.columns[0]
cm = cm.set_index(scol)
vs = cm["vital_status"].astype(str).str.strip().str.lower()
evs = vs.isin(["dead", "deceased"]).astype(int)
d2d = pd.to_numeric(cm.get("days_to_death"), errors="coerce")
d2f = pd.to_numeric(cm.get("days_to_last_followup"), errors="coerce")
days = np.where(evs.values == 1, d2d, d2f)
clin = pd.DataFrame({"time": np.asarray(days, float) / 30.4375, "event": evs.values}, index=cm.index)
clin = clin.dropna(subset=["time"]); clin = clin[clin["time"] > 0]
clin = clin[~clin.index.duplicated(keep="first")]
common = sorted(set(ex.columns) & set(clin.index))
ex = ex[common]; clin = clin.loc[common]
print(f"  cases with OS AND expression: n={len(common)}  events={int(clin.event.sum())}")

out = pd.DataFrame({"gene_id": list(gid.values), "gene_name": list(sym.values)})
out = pd.concat([out.reset_index(drop=True), ex.reset_index(drop=True)], axis=1)
out = out.dropna(subset=["gene_name"])
out.to_csv(f"{D}/blca_log2tpm.tsv", sep="\t", index=False)
clin.to_csv(f"{D}/blca_clinical.tsv", sep="\t", index_label="case_submitter_id")
print(f"  saved -> blca_log2tpm.tsv ({out.shape[0]} features), blca_clinical.tsv")

# ---------------- GEO externals ----------------
def read_series(path):
    rows, hdr, on = [], None, False
    with gzip.open(path, "rt", errors="ignore") as fh:
        for ln in fh:
            if ln.startswith("!series_matrix_table_begin"): on = True; continue
            if ln.startswith("!series_matrix_table_end"): break
            if on:
                p = [x.strip().strip('"') for x in ln.rstrip("\n").split("\t")]
                if hdr is None: hdr = p
                else: rows.append(p)
    df = pd.DataFrame(rows, columns=hdr).set_index(hdr[0])
    return df.apply(pd.to_numeric, errors="coerce")

def map_geo_tbl(tbl):
    """GEO platform .tbl -> probe ID -> gene symbol (Illumina Symbol / ILMN_Gene)."""
    m = {}
    with open(tbl, errors="ignore") as fh:
        head = None
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if head is None:
                if p and p[0] == "ID": head = p
                continue
            if len(p) < 2: continue
            d = dict(zip(head, p))
            sym = d.get("Symbol") or d.get("ILMN_Gene") or d.get("Gene symbol") or ""
            if sym and sym != "---": m[d["ID"]] = sym.strip()
    return m

def map_affy_annot(gz):
    """GPL570.annot.gz -> probe -> Gene symbol."""
    m = {}
    with gzip.open(gz, "rt", errors="ignore") as fh:
        head = None
        for ln in fh:
            if ln.startswith("#") or ln.startswith("!") or ln.startswith("^"): continue
            p = ln.rstrip("\n").split("\t")
            if head is None:
                head = p; continue
            d = dict(zip(head, p))
            sym = d.get("Gene symbol", "")
            if sym and sym != "---": m[d["ID"]] = sym.split("///")[0].strip()
    return m

def collapse(expr, pmap, name):
    expr = expr.copy(); expr.index = expr.index.astype(str)
    sym = pd.Series({p: pmap[p] for p in expr.index if p in pmap})
    if not len(sym):
        print(f"  {name}: NO probe mapped -- check platform table"); return None
    expr = expr.loc[sym.index]
    expr["__sym"] = sym.values
    expr["__var"] = expr.drop(columns="__sym").var(axis=1).values
    expr = expr.sort_values("__var", ascending=False).drop_duplicates("__sym", keep="first")
    expr = expr.set_index("__sym").drop(columns="__var"); expr.index.name = "gene"
    print(f"  {name}: {expr.shape[0]} genes x {expr.shape[1]} samples")
    return expr

for gse, pmapf, fn in [("GSE65904", "GPL10558.tbl.txt", map_geo_tbl),
                       ("GSE54467", "GPL6884.tbl.txt", map_geo_tbl),
                       ("GSE19234", "GPL570.annot.gz", map_affy_annot)]:
    print(f"== {gse} ==")
    e = read_series(f"{D}/external/{gse}_series_matrix.txt.gz")
    g = collapse(e, fn(f"{D}/external/{pmapf}"), gse)
    if g is not None:
        g.to_csv(f"{D}/external_data/{gse}/expr_symbol.tsv", sep="\t")

for c in ("GSE65904", "GSE54467", "GSE19234"):
    cl = pd.read_csv(f"{D}/external_data/{c}/clinical_os.tsv", sep="\t", index_col=0)
    ge = pd.read_csv(f"{D}/external_data/{c}/expr_symbol.tsv", sep="\t", index_col=0, nrows=1)
    print(f"  {c}: clinical n={len(cl)}  overlap = {len([x for x in cl.index if x in ge.columns])}")
print("\nDONE -> blca_log2tpm.tsv, blca_clinical.tsv, external_data/*/expr_symbol.tsv")
