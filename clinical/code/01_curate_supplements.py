"""STEP 01 -- covariates for the cohorts whose clinical annotation is NOT in the series matrix.

    python clinical/code/01_curate_supplements.py

00_curate_covariates.py parses `!Sample_characteristics_ch1`.  Five cohorts carry nothing
usable there -- only tissue / disease-state keys -- and were reported as `no usable fields`.
Their clinical data exists, but somewhere else.  This recovers the two where "somewhere else"
is a citable, machine-fetchable file, and states precisely where the other three live rather
than leaving them as an unexplained gap.

RECOVERED HERE -- both from the GEO series-level supplementary directory, which is part of the
GEO record and carries the same accession, so the provenance is as good as the series matrix:

  LIHC / GSE14520   GSE14520_Extra_Supplement.txt.gz   (Roessler 2010, Cancer Res)
                    keyed on Affy_GSM -> age, gender, TNM staging
  STAD / GSE15459   GSE15459_outcome.xls               (Ooi 2009, PLoS Genet)
                    keyed on GSM ID -> age at surgery, gender, stage 1-4

NOT RECOVERED, and why -- all three have clinical data only in a journal supplement, which is
a PDF or a publisher-hosted spreadsheet behind a different citation.  Fetching those is not
reproducible from this package and transcribing them by hand is not auditable, so they stay
uncovered and are named here so a colleague can add them deliberately:

  OV   / GSE26712   Bonome 2008, Cancer Res -- supplementary table.  NOTE the series matrix
                    does carry `surgery outcome` (optimal / suboptimal debulking), which is a
                    genuine prognostic covariate in ovarian cancer; it is NOT used, because
                    every other cohort's clinical model is age/stage/grade and mixing in a
                    different covariate would make this cohort's delta-C incomparable.
  PAAD / GSE71729   Moffitt 2015, Nat Genet -- supplementary table S1.
  STAD / GSE62254   Cristescu 2015, Nat Med (ACRG) -- supplementary appendix.

Writes the same `covariates_ext.tsv` schema as step 00, with the same provenance line, so the
downstream steps cannot tell the two sources apart and FORCE=1 re-curation still works.
"""
import os, re, glob, warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PIPE = os.path.dirname(ROOT)
ROMAN = {"IV": 4, "III": 3, "II": 2, "I": 1}

UNRECOVERED = {
    ("OV", "GSE26712"):  "Bonome 2008 Cancer Res suppl. table (series matrix has debulking "
                         "status only, deliberately unused -- see module docstring)",
    ("PAAD", "GSE71729"): "Moffitt 2015 Nat Genet suppl. table S1",
    ("STAD", "GSE62254"): "Cristescu 2015 Nat Med (ACRG) suppl. appendix",
}


def to_stage(v):
    """Roman (with substage), bare 1-4, or a T-axis value -> ordinal 1-4."""
    s = str(v).upper().strip()
    m = re.match(r"\s*(IV|III|II|I)(?![VXI])", s)
    if m:
        return float(ROMAN[m.group(1)])
    # spreadsheet columns arrive as floats ("3.0"), not strings ("3"): GSE15459's Stage
    # is a numeric column and a digits-only pattern silently misses every row of it.
    m = re.fullmatch(r"\s*([1-4])(?:\.0+)?(?:\s*[A-C])?\s*", s)
    if m:
        return float(m.group(1))
    m = re.search(r"\bP?T\s*([1-4])", s)
    return float(m.group(1)) if m else np.nan


def to_male(v):
    s = str(v).strip().upper()
    return 1.0 if s.startswith("M") else (0.0 if s.startswith("F") else np.nan)


def to_age(v):
    m = re.search(r"(\d{1,3}(?:\.\d+)?)", str(v))
    a = float(m.group(1)) if m else np.nan
    return a if 0 < a < 120 else np.nan


def cohort_dir(arm, coh):
    hit = glob.glob(f"{PIPE}/data/{arm}/external*/{coh}")
    return hit[0] if hit else None


def fetch(url, dst):
    """curl, not urllib: this environment terminates TLS with a private CA that urllib
    rejects and curl already trusts."""
    if os.path.exists(dst) and os.path.getsize(dst) > 1000:
        return True
    import subprocess
    try:
        r = subprocess.run(["curl", "-sSfL", "--max-time", "180", "-o", dst, url],
                           capture_output=True, text=True, timeout=200)
        return r.returncode == 0 and os.path.getsize(dst) > 1000
    except Exception:
        return False


def gse14520(cd):
    f = f"{cd}/GSE14520_Extra_Supplement.txt.gz"
    if not os.path.exists(f):
        if not fetch("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE14nnn/GSE14520/suppl/"
                     "GSE14520_Extra_Supplement.txt.gz", f):
            return None, None
    d = pd.read_csv(f, sep="\t", low_memory=False)
    key = next((c for c in d.columns if c.strip().lower() == "affy_gsm"), None)
    if key is None:
        return None, None
    d = d[d[key].astype(str).str.startswith("GSM")].set_index(d[key].astype(str))
    col = lambda pat: next((c for c in d.columns if re.search(pat, c, re.I)), None)
    return pd.DataFrame({
        "age":   d[col(r"^age")].map(to_age) if col(r"^age") else np.nan,
        "male":  d[col(r"^gender|^sex")].map(to_male) if col(r"^gender|^sex") else np.nan,
        "stage": d[col(r"tnm")].map(to_stage) if col(r"tnm") else np.nan,
        "grade": np.nan}, index=d.index), "geo-suppl:GSE14520_Extra_Supplement"


def gse15459(cd):
    f = f"{cd}/GSE15459_outcome.xls"
    if not fetch("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE15nnn/GSE15459/suppl/"
                 "GSE15459_outcome.xls", f):
        return None, None
    d = pd.read_excel(f)
    key = next((c for c in d.columns if re.search(r"gsm", c, re.I)), None)
    if key is None:
        return None, None
    d = d.set_index(d[key].astype(str).str.strip())
    col = lambda pat: next((c for c in d.columns if re.search(pat, c, re.I)), None)
    return pd.DataFrame({
        "age":   d[col(r"age")].map(to_age) if col(r"age") else np.nan,
        "male":  d[col(r"gender|^sex")].map(to_male) if col(r"gender|^sex") else np.nan,
        "stage": d[col(r"^stage")].map(to_stage) if col(r"^stage") else np.nan,
        "grade": np.nan}, index=d.index), "geo-suppl:GSE15459_outcome.xls"


BUILDERS = {("LIHC", "GSE14520"): gse14520, ("STAD", "GSE15459"): gse15459}

rows = []
for (arm, coh), fn in BUILDERS.items():
    cd = cohort_dir(arm, coh)
    if cd is None:
        rows.append(dict(arm=arm, cohort=coh, status="cohort not staged")); continue
    C, src = fn(cd)
    if C is None:
        rows.append(dict(arm=arm, cohort=coh, status="supplement unavailable")); continue
    surv = pd.read_csv(f"{cd}/clinical_os.tsv", sep="\t")
    ids = [s for s in surv["sample"].astype(str) if s in C.index]
    if not ids:
        rows.append(dict(arm=arm, cohort=coh, status="sample ids do not join")); continue
    C = C.loc[ids]
    C = C[~C.index.duplicated(keep="first")]
    C.index.name = "sample"
    got = {c: float(C[c].notna().mean()) for c in ("age", "male", "stage", "grade")}
    with open(f"{cd}/covariates_ext.tsv", "w") as fh:
        fh.write(f"# curated_by=00_curate_covariates src={src} stage_src=suppl\n")
        C.to_csv(fh, sep="\t")
    rows.append(dict(arm=arm, cohort=coh, status="curated from supplement", n=len(C), src=src,
                     **{f"pct_{k}": round(100 * v) for k, v in got.items()}))
    print(f"  {arm:<6} {coh:<10} n={len(C):4d}  "
          + "  ".join(f"{k} {round(100*v):3d}%" for k, v in got.items()), flush=True)

for (arm, coh), why in UNRECOVERED.items():
    rows.append(dict(arm=arm, cohort=coh, status="journal supplement only", src=why))

T = pd.DataFrame(rows)
T.to_csv(f"{ROOT}/output/supplement_coverage.tsv", sep="\t", index=False)
pd.set_option("display.width", 200, "display.max_colwidth", 80)
print("\n" + T.fillna("").to_string(index=False))
print(f"\n[written] {ROOT}/output/supplement_coverage.tsv")
