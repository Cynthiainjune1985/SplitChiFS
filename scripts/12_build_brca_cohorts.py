"""STEP 12 -- convert METABRIC and SCAN-B into the two-file cohort format the loaders read.

    python scripts/12_build_brca_cohorts.py

WHY.  These are the two largest external cohorts in the whole package -- 1,980 and 3,409
patients, ~1,479 events between them, more than every other external cohort combined -- and
both were silently absent from the clinical analysis.  Not for any scientific reason: they
ship covariates and expression, but the expression arrives in its native format (cBioPortal
matrix, GEO CSV) rather than the `expr_symbol.tsv` + `clinical_os.tsv` pair every other cohort
uses, so `_arm_io.load_arm` walked straight past them.  Two format adapters, no new data.

METABRIC (cBioPortal brca_metabric)
  expression  data_mrna_illumina_microarray.txt -- Hugo_Symbol, Entrez_Gene_Id, then one
              column per MB-#### sample.  Entrez column dropped, symbol becomes the index.
  survival    data_clinical_patient.txt -- OS_MONTHS + OS_STATUS ("1:DECEASED" / "0:LIVING").
              Already months, so no unit conversion.  The file has `#`-prefixed metadata
              rows above the header, which is why the header is located rather than assumed.

SCAN-B (GSE96058)
  expression  GSE96058_gene_expression.csv.gz -- genes x samples, columns are the F####
              sample labels that `covariates_ext.tsv` is already keyed on.
  survival    from BOTH series matrices -- the study spans two platforms (GPL11154 n=3069,
              GPL18573 n=340) and taking only the first loses 340 patients.  `overall survival
              days` -> months (/30.4375); `overall survival event` is the 0/1 indicator.
              Samples are keyed by !Sample_title (F1, F2, ...), NOT by GSM, because that is
              what the expression columns and the shipped covariates use.

OUTPUT IS GZIPPED.  Uncompressed these two matrices are ~3 GB of text.  `expr_symbol.tsv.gz`
is written instead and `_arm_io.load_arm` accepts either extension; pandas decompresses on
read, so nothing downstream changes.

Values are rounded to 4 dp.  The scoring path converts every gene to a within-cohort quantile
rank before it is used, so digits beyond the fourth cannot survive into any result.

Idempotent: skips a cohort whose output already exists unless FORCE=1.
"""
import os, re, gzip, warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXT = f"{ROOT}/data/BRCA/external_data"
FORCE = os.environ.get("FORCE") == "1"


def write(cd, X, S):
    """X: genes x samples DataFrame. S: DataFrame[sample,time,event]. Intersect and write."""
    X = X[~X.index.duplicated(keep="first")]
    X.index.name = "gene"
    keep = [s for s in X.columns if s in set(S["sample"])]
    X = X[keep]
    S = S[S["sample"].isin(keep)].drop_duplicates("sample")
    X.round(4).to_csv(f"{cd}/expr_symbol.tsv.gz", sep="\t", compression="gzip")
    S.to_csv(f"{cd}/clinical_os.tsv", sep="\t", index=False)
    print(f"  -> {os.path.basename(cd)}: {X.shape[0]} genes x {X.shape[1]} samples, "
          f"{int(S.event.sum())} events")


def metabric():
    cd = f"{EXT}/METABRIC"
    if os.path.exists(f"{cd}/expr_symbol.tsv.gz") and not FORCE:
        print("  METABRIC: already built"); return
    src = f"{cd}/data_mrna_illumina_microarray.txt"
    if not os.path.exists(src):
        print("  METABRIC: expression file absent"); return
    X = pd.read_csv(src, sep="\t", low_memory=False)
    X = X[X.Hugo_Symbol.notna()].set_index(X.Hugo_Symbol.astype(str))
    X = X.drop(columns=[c for c in ("Hugo_Symbol", "Entrez_Gene_Id") if c in X.columns])
    X = X.apply(pd.to_numeric, errors="coerce")

    cp = f"{cd}/data_clinical_patient.txt"
    with open(cp) as fh:
        skip = sum(1 for ln in fh if ln.startswith("#"))
    C = pd.read_csv(cp, sep="\t", skiprows=skip, low_memory=False)
    C = C[C.PATIENT_ID.notna()]
    t = pd.to_numeric(C.OS_MONTHS, errors="coerce")
    e = C.OS_STATUS.astype(str).str.extract(r"^(\d)")[0].astype(float)
    S = pd.DataFrame({"sample": C.PATIENT_ID.astype(str), "time": t, "event": e}).dropna()
    S = S[S.time > 0]
    write(cd, X, S)


def scanb():
    cd = f"{EXT}/SCAN_B_GSE96058"
    if os.path.exists(f"{cd}/expr_symbol.tsv.gz") and not FORCE:
        print("  SCAN-B: already built"); return
    src = f"{cd}/GSE96058_gene_expression.csv.gz"
    if not os.path.exists(src):
        print("  SCAN-B: expression file absent"); return

    # survival from BOTH platform matrices, keyed by !Sample_title
    rec = {}
    for gpl in ("GPL11154", "GPL18573"):
        f = f"{cd}/GSE96058-{gpl}_series_matrix.txt.gz"
        if not os.path.exists(f): continue
        titles, rows = [], []
        with gzip.open(f, "rt", errors="replace") as fh:
            for ln in fh:
                if ln.startswith("!Sample_title"):
                    titles = [x.strip('"') for x in ln.rstrip("\n").split("\t")[1:]]
                elif ln.startswith("!Sample_characteristics_ch1"):
                    rows.append([x.strip('"') for x in ln.rstrip("\n").split("\t")[1:]])
                elif ln.startswith("!series_matrix_table_begin"):
                    break
        for r in rows:
            for i, cell in enumerate(r):
                if i >= len(titles) or ":" not in cell: continue
                k, v = cell.split(":", 1); k = k.strip().lower(); v = v.strip()
                if k in ("overall survival days", "overall survival event"):
                    rec.setdefault(titles[i], {})[k] = v
    S = pd.DataFrame([
        dict(sample=k,
             time=float(v["overall survival days"]) / 30.4375,
             event=float(v["overall survival event"]))
        for k, v in rec.items()
        if v.get("overall survival days", "").replace(".", "", 1).isdigit()
        and v.get("overall survival event", "") in ("0", "1")])
    S = S[S.time > 0]
    if not len(S):
        print("  SCAN-B: no survival recovered"); return

    X = pd.read_csv(src, index_col=0, low_memory=False)
    X = X.apply(pd.to_numeric, errors="coerce")
    write(cd, X, S)


print("building the two BRCA cohorts that ship in native format")
metabric()
scanb()
print("\ndone -- clinical/code/02_external_clinical.py will now pick both up")
