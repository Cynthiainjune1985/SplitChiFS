"""STEP 00a -- rebuild the CESC inputs that were lost with the manuscript data.

The manuscript's `Cancer/CESC/00_prep_split.py` read GDC STAR-Counts TPM from
/mnt/data/cynthia/data/data/tcga_cesc/processed, a path deleted with the MS data loss.
Neither the TCGA training matrix NOR the external expression matrices survived (only the
curated `clinical_os.tsv` for the two GEO cohorts did). This script rebuilds all of it
from public sources so the pipeline is re-runnable end to end:

  * TCGA-CESC discovery matrix  <- UCSC-Xena TCGA.CESC.sampleMap/HiSeqV2 (log2(norm_count+1))
    + OS from the Xena CESC clinicalMatrix (vital_status / days_to_death / days_to_last_followup)
    -> blca_log2tpm.tsv (gene_id, gene_name, <case cols>), blca_clinical.tsv (case, time, event)
  * GSE44001 (GPL14951, Illumina HT-12 v4)  -> external_data/GSE44001/expr_symbol.tsv
  * GSE52903 (GPL6244,  Affy Gene 1.0 ST)   -> external_data/GSE52903/expr_symbol.tsv
    (probe -> symbol via the GEO platform tables; max-variance probe per gene)
    The curated clinical_os.tsv for both cohorts is preserved from Cancer/CESC -- GSE52903's
    survival was hand-transcribed from the paper's Table 2 and cannot be re-derived.

NOTE this is a *rebuild*, not a bit-copy: Xena HiSeqV2 != GDC STAR-Counts TPM, so the case
set / split / panel will differ in detail from the manuscript's. The manuscript's own outputs
are preserved untouched in _manuscript_reference/ for comparison.
Env: python
"""
import os, re, gzip, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
D = os.path.dirname(os.path.abspath(__file__))

# ---------------- TCGA-CESC (Xena) ----------------
print("== TCGA-CESC from Xena ==")
ex = pd.read_csv(f"{D}/TCGA_CESC_HiSeqV2.txt.gz", sep="\t", index_col=0)
ex = ex[~ex.index.duplicated(keep="first")]
ex = ex[[c for c in ex.columns if c.endswith("-01")]]          # primary tumours
print(f"  expression: {ex.shape[0]} genes x {ex.shape[1]} primary tumours")

cm = pd.read_csv(f"{D}/TCGA_CESC_survival.tsv", sep="\t", low_memory=False)
scol = "sampleID" if "sampleID" in cm.columns else cm.columns[0]
cm = cm.set_index(scol)
vs = cm["vital_status"].astype(str).str.strip().str.lower()
ev = vs.isin(["dead", "deceased"]).astype(int)          # Xena CESC uses LIVING/DECEASED
d2d = pd.to_numeric(cm.get("days_to_death"), errors="coerce")
d2f = pd.to_numeric(cm.get("days_to_last_followup"), errors="coerce")
days = np.where(ev.values == 1, d2d, d2f)
clin = pd.DataFrame({"time": np.asarray(days, float) / 30.4375, "event": ev.values}, index=cm.index)
clin = clin.dropna(subset=["time"]); clin = clin[clin["time"] > 0]
clin = clin[~clin.index.duplicated(keep="first")]
common = sorted(set(ex.columns) & set(clin.index))
ex = ex[common]; clin = clin.loc[common]
print(f"  cases with OS AND expression: n={len(common)}  events={int(clin.event.sum())}")

out = pd.DataFrame({"gene_id": ex.index, "gene_name": ex.index})   # Xena rows are already symbols
out = pd.concat([out.reset_index(drop=True), ex.reset_index(drop=True)], axis=1)
out.to_csv(f"{D}/blca_log2tpm.tsv", sep="\t", index=False)
clin.to_csv(f"{D}/blca_clinical.tsv", sep="\t", index_label="case_submitter_id")
print("  saved -> blca_log2tpm.tsv, blca_clinical.tsv")

# ---------------- GEO externals ----------------
def read_series(path):
    """series matrix -> (expr DataFrame probes x samples)"""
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

def map_illumina(tbl):
    """GPL14951 table -> probe ID -> Symbol"""
    m = {}
    with open(tbl, errors="ignore") as fh:
        head = None
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if head is None:
                if p[0] == "ID": head = p
                continue
            if len(p) < len(head): continue
            d = dict(zip(head, p))
            sym = d.get("Symbol") or d.get("ILMN_Gene") or ""
            if sym: m[d["ID"]] = sym.strip()
    return m

def map_affy_gene_assignment(tbl):
    """GPL6244 table -> probe ID -> first gene symbol from gene_assignment"""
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
            ga = d.get("gene_assignment", "")
            if not ga or ga in ("---", ""): continue
            # format: "acc // SYMBOL // desc // loc // entrez /// acc // SYMBOL // ..."
            first = ga.split("///")[0].split("//")
            if len(first) > 1:
                sym = first[1].strip()
                if sym and sym != "---": m[d["ID"]] = sym
    return m

def collapse(expr, pmap, name):
    expr = expr.copy()
    expr.index = expr.index.astype(str)
    sym = pd.Series({p: pmap[p] for p in expr.index if p in pmap})
    expr = expr.loc[sym.index]
    expr["__sym"] = sym.values
    v = expr.drop(columns="__sym").var(axis=1)
    expr["__var"] = v.values
    expr = expr.sort_values("__var", ascending=False).drop_duplicates("__sym", keep="first")
    expr = expr.set_index("__sym").drop(columns="__var")
    expr.index.name = "gene"
    print(f"  {name}: {expr.shape[0]} genes x {expr.shape[1]} samples")
    return expr

print("== GSE44001 (GPL14951, Illumina) ==")
e1 = read_series(f"{D}/external/GSE44001_series_matrix.txt.gz")
g1 = collapse(e1, map_illumina(f"{D}/external/GPL14951.tbl.txt"), "GSE44001")
g1.to_csv(f"{D}/external_data/GSE44001/expr_symbol.tsv", sep="\t")

print("== GSE52903 (GPL6244, Affy Gene ST) ==")
e2 = read_series(f"{D}/external/GSE52903_series_matrix.txt.gz")
g2 = collapse(e2, map_affy_gene_assignment(f"{D}/external/GPL6244.tbl.txt"), "GSE52903")
g2.to_csv(f"{D}/external_data/GSE52903/expr_symbol.tsv", sep="\t")

for c in ("GSE44001", "GSE52903"):
    cl = pd.read_csv(f"{D}/external_data/{c}/clinical_os.tsv", sep="\t", index_col=0)
    ge = pd.read_csv(f"{D}/external_data/{c}/expr_symbol.tsv", sep="\t", index_col=0, nrows=1)
    print(f"  {c}: clinical n={len(cl)}  overlap with expression = {len([x for x in cl.index if x in ge.columns])}")
print("\nDONE -> blca_log2tpm.tsv, blca_clinical.tsv, external_data/*/expr_symbol.tsv")
