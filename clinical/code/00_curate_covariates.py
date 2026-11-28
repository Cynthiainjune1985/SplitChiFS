"""
STEP 00 -- curate age / sex / stage / grade for the external cohorts, from GEO.

    python ClinicalExternal/code/00_curate_covariates.py [ARM ...]

WHY.  Only 2 of 59 external cohorts ship a covariates_ext.tsv, so the out-of-cohort
clinical question -- does the panel add anything over stage and age? -- currently rests on
4 cohorts in 2 arms.  Everything needed is in the GEO series matrices; it just has to be
parsed out of free text.

THE RAGGED-CHARACTERISTICS PROBLEM, which is why this is not a one-liner.  GEO writes
clinical annotation as `!Sample_characteristics_ch1` rows, one column per sample.  The
naive read is "row N holds field X for every sample" and it is WRONG: series routinely
put different keys on the same row for different samples, leave blanks, and reorder.  In
GSE13507 one sample's rows carry mouse-experiment keys entirely unrelated to the rest.
So this parses every cell independently as `key: value`, builds a per-SAMPLE dictionary,
and only then looks for the fields it wants.  Nothing depends on row position.

FIELD MATCHING is by regex on the key, because the same quantity is called `age`,
`age at rc`, `age at diagnosis`, `age_at_surgery`, ...  The first key that matches wins,
in the order listed, so more specific patterns come first.

STAGE is coerced to an ordinal 1-4 from either AJCC roman numerals (`Stage IIIB` -> 3) or
the T axis (`pT2`, `T3b` -> 2, 3).  Mixing the two is defensible here because within a
cohort only one convention is used, and the Cox model only needs a monotone severity
scale -- but it is recorded in `stage_src` per cohort so the choice is visible.

Only samples already present in that cohort's clinical_os.tsv are written, so the
covariate file can never widen the analysis set.

Outputs: <cohort>/covariates_ext.tsv, ClinicalExternal/output/curation_coverage.tsv
"""
import os, re, sys, gzip, glob, urllib.request, warnings
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PIPE = os.path.dirname(ROOT)   # package root; arm folders live under PIPE/data
CACHE = f"{PIPE}/data/_geo_series"
os.makedirs(CACHE, exist_ok=True)

AGE_KEYS = [r"^age[\s_]*at", r"\bage\b", r"^age"]
SEX_KEYS = [r"^gender", r"^sex\b", r"\bsex\b"]
# Separators vary freely between series -- `tumor_stage`, `tnm.stage`, `t_stage`,
# `ajcc_stage` -- so every pattern allows space, underscore or dot.  Ordered most
# specific first, because pick() takes the first match.
SEP = r"[\s_.]*"
STAGE_KEYS = [rf"tumor{SEP}stage", rf"tnm{SEP}stage", rf"ajcc{SEP}stage", r"ajcc",
              r"figo", rf"clinical{SEP}stage", r"path.*stage", rf"^p?t{SEP}stage",
              r"^rc_stage", r"^stage", r"\bstage\b"]
GRADE_KEYS = [rf"tumor{SEP}grade", r"histolog.*grade", rf"^who{SEP}grade",
              r"^grade", r"\bgrade\b"]
ROMAN = {"IV": 4, "III": 3, "II": 2, "I": 1}


def _curl(url, dst):
    """This environment terminates TLS with a private CA.  urllib rejects the chain;
    the system curl already trusts it, so fetch through curl rather than turning
    certificate verification off."""
    import subprocess
    try:
        r = subprocess.run(["curl", "-sSfL", "--max-time", "180", "-o", dst, url],
                           capture_output=True, text=True, timeout=200)
        if r.returncode == 0 and os.path.getsize(dst) > 10_000:
            return True
        if os.path.exists(dst):
            os.remove(dst)
    except Exception:
        pass
    return False


def series_paths(gse):
    """All series matrices for this GSE -- staged copies if present, else fetched once.

    Returns a LIST because a series run on more than one array platform has no
    `<GSE>_series_matrix.txt.gz`; GEO splits it into `<GSE>-<GPL>_series_matrix.txt.gz`
    per platform, with the samples partitioned between them (GSE13041 across GPL96 /
    GPL570 / GPL8300, GSE32062 across GPL6480 / GPL570).  Fetching only the unsuffixed
    name 404s and the whole cohort was being reported as `no series matrix`.  Parsing
    every platform and merging by GSM recovers the full sample set.
    """
    hit = sorted(glob.glob(f"{PIPE}/data/*/external*/**/{gse}*series_matrix*.gz", recursive=True))
    hit += sorted(glob.glob(f"{PIPE}/data/*/external*/{gse}*series_matrix*.gz"))
    if hit:
        return hit[:1] if not hit[0].count("-GPL") else hit
    cached = sorted(glob.glob(f"{CACHE}/{gse}_series_matrix.txt.gz")) or \
             sorted(glob.glob(f"{CACHE}/{gse}-GPL*_series_matrix.txt.gz"))
    if cached:
        return cached
    stub = gse[:-3] + "nnn"
    base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/matrix/"
    dst = f"{CACHE}/{gse}_series_matrix.txt.gz"
    if _curl(base + f"{gse}_series_matrix.txt.gz", dst):
        return [dst]
    # multi-platform: list the directory and take every per-platform matrix
    idx = f"{CACHE}/{gse}.index"
    import subprocess
    try:
        r = subprocess.run(["curl", "-sSfL", "--max-time", "60", base],
                           capture_output=True, text=True, timeout=90)
        names = sorted(set(re.findall(rf"{gse}-GPL\d+_series_matrix\.txt\.gz", r.stdout)))
    except Exception:
        names = []
    out = []
    for nm in names:
        d2 = f"{CACHE}/{nm}"
        if os.path.exists(d2) or _curl(base + nm, d2):
            out.append(d2)
    if not out:
        print(f"    [download failed] {gse}: no series matrix at {base}")
    return out


def parse_characteristics(path):
    """-> {GSM: {key: value}}.  Position-independent; see the ragged note above."""
    gsms, rows = [], []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("!Sample_geo_accession"):
                gsms = [x.strip('"') for x in ln.rstrip("\n").split("\t")[1:]]
            elif ln.startswith("!Sample_characteristics_ch1"):
                rows.append([x.strip('"') for x in ln.rstrip("\n").split("\t")[1:]])
            elif ln.startswith("!series_matrix_table_begin"):
                break
    out = {g: {} for g in gsms}
    for r in rows:
        for i, cell in enumerate(r):
            if i >= len(gsms) or not cell or ":" not in cell:
                continue
            k, v = cell.split(":", 1)
            k, v = k.strip().lower(), v.strip()
            if v and k not in out[gsms[i]]:
                out[gsms[i]][k] = v
    return out


def pick(d, pats):
    for p in pats:
        for k, v in d.items():
            if re.search(p, k):
                return k, v
    return None, None


def to_age(v):
    m = re.search(r"(\d{1,3}(?:\.\d+)?)", str(v))
    a = float(m.group(1)) if m else np.nan
    return a if 0 < a < 120 else np.nan


def to_male(v):
    s = str(v).strip().upper()
    if s.startswith("M") and not s.startswith("MISS"):
        return 1.0
    if s.startswith("F"):
        return 0.0
    return np.nan


def to_stage(v):
    s = str(v).upper()
    m = re.search(r"\bP?T\s*([1-4])", s)          # T axis, optional p prefix
    if m:
        return float(m.group(1)), "T"
    # Roman numerals carry substage suffixes -- IB1, IIIB, IVA -- so a \b after the
    # numeral never matches.  Anchor at the start of the value and forbid a following
    # roman character, which keeps I/II/III/IV distinct without needing a boundary.
    m = re.match(r"\s*(IV|III|II|I)(?![VXI])", s)
    if m:
        return float(ROMAN[m.group(1)]), "roman"
    m = re.search(r"\bSTAGE\s*([1-4])\b", s)
    if m:
        return float(m.group(1)), "num"
    # Several series record a stage-named field as a bare digit (GSE17536 `ajcc_stage: 3`).
    # The key has already established this is a stage, so a lone 1-4 is unambiguous.
    m = re.fullmatch(r"\s*([1-4])(?:\s*[A-C])?\s*", s)
    if m:
        return float(m.group(1)), "num"
    return np.nan, None


def to_grade(v):
    m = re.search(r"G\s*([1-4])", str(v).upper())
    if m:
        return float(m.group(1))
    s = str(v).strip().upper()
    if s in ("LOW", "WELL"):
        return 1.0
    if s in ("HIGH", "POOR"):
        return 3.0
    m = re.fullmatch(r"([1-4])", s)              # bare digit, key already says grade
    return float(m.group(1)) if m else np.nan


# ---------------------------------------------------------------------------------
# NON-GEO COHORTS.  23 of the external cohorts have no GSE accession, so there is no
# series matrix to parse.  Three of them nonetheless ship their clinical annotation
# in the cohort directory itself and are recovered here; the rest (the MESO set, the
# ICGC/EMTAB/Rembrandt/Gravendeel cohorts) carry only time and event at source and are
# reported as uncovered rather than imputed.
def local_cgga(cd):
    """CGGA_325 / CGGA_693 ship the consortium clinical table next to the matrix."""
    f = glob.glob(f"{cd}/CGGA.mRNAseq_*_clinical.*.txt")
    if not f:
        return None, None
    d = pd.read_csv(f[0], sep="\t").set_index("CGGA_ID")
    g = d["Grade"].astype(str).str.extract(r"(IV|III|II|I)\b")[0].map(ROMAN)
    return pd.DataFrame({
        "age": pd.to_numeric(d["Age"], errors="coerce"),
        "male": (d["Gender"].astype(str).str.upper().str[0] == "M").astype(float)
                .where(d["Gender"].notna()),
        "stage": np.nan,
        "grade": g.astype(float)}, index=d.index), "cgga-who-grade"


def local_cptac(cd):
    """CPTAC's GDC clinical.json.  Only tumor_grade is populated -- the demographic
    block has vital status but no age, and no stage field is filled -- so this yields
    a grade-only covariate set.  That is a weak clinical baseline and is left visible
    in the `covariates` column downstream rather than padded out."""
    import json
    p = f"{cd}/clinical.json"
    if not os.path.exists(p):
        return None, None
    rec = {}
    for r in json.load(open(p)):
        dg = (r.get("diagnoses") or [{}])[0]
        dm = r.get("demographic") or {}
        rec[str(r.get("submitter_id"))] = dict(
            age=to_age(dm.get("age_at_index")) if dm.get("age_at_index") else np.nan,
            male=to_male(dm.get("gender")) if dm.get("gender") else np.nan,
            stage=to_stage(dg.get("ajcc_pathologic_stage"))[0] if dg.get("ajcc_pathologic_stage") else np.nan,
            grade=to_grade(dg.get("tumor_grade")) if dg.get("tumor_grade") else np.nan)
    return pd.DataFrame(rec).T, "gdc-json"


LOCAL = {"CGGA_325": local_cgga, "CGGA_693": local_cgga, "CPTAC": local_cptac}

# FORCE=1 re-curates cohorts this script already wrote.  It never touches a
# covariates_ext.tsv that shipped with the data (METABRIC, SCAN-B, the two LUAD
# cohorts) -- those are recognised by having no `curated_by` provenance line.
FORCE = os.environ.get("FORCE") == "1"
ARMS = sys.argv[1:] or None


def ours(path):
    try:
        return "curated_by=00_curate_covariates" in open(path).readline()
    except Exception:
        return False
rows = []
for arm in sorted(os.listdir(f"{PIPE}/data")):
    if ARMS and arm not in ARMS:
        continue
    if arm.startswith("_") or not os.path.isdir(f"{PIPE}/data/{arm}"):
        continue
    for cd in sorted(glob.glob(f"{PIPE}/data/{arm}/external*/*/")):
        coh = os.path.basename(cd.rstrip("/"))
        if coh.startswith("_") or not os.path.exists(f"{cd}/clinical_os.tsv"):
            continue
        cov = f"{cd}/covariates_ext.tsv"
        if os.path.exists(cov) and not (FORCE and ours(cov)):
            rows.append(dict(arm=arm, cohort=coh,
                             status="already present" if not ours(cov) else "curated (cached)"))
            continue
        surv = pd.read_csv(f"{cd}/clinical_os.tsv", sep="\t")
        if not len(surv):
            rows.append(dict(arm=arm, cohort=coh, status="cohort empty upstream"))
            continue
        gse = re.search(r"(GSE\d+)", coh)
        keys, gseid = {}, ""
        if coh in LOCAL:
            C, ssrc = LOCAL[coh](cd)
            if C is None:
                rows.append(dict(arm=arm, cohort=coh, status="local source missing")); continue
            C = C.loc[[s for s in surv["sample"].astype(str) if s in C.index]]
            if not len(C):
                rows.append(dict(arm=arm, cohort=coh, status="sample ids do not join")); continue
            keys = {"src": ssrc}
        elif not gse:
            rows.append(dict(arm=arm, cohort=coh, status="not a GEO series"))
            continue
        else:
            gseid = gse.group(1)
            paths = series_paths(gseid)
            if not paths:
                rows.append(dict(arm=arm, cohort=coh, status="no series matrix"))
                continue
            ch = {}
            for p in paths:                       # merge platforms; GSMs are disjoint
                ch.update(parse_characteristics(p))
            ids = [s for s in surv["sample"].astype(str) if s in ch]
            if not ids:
                rows.append(dict(arm=arm, cohort=coh, status="sample ids do not join"))
                continue
            rec, ssrc = {}, None
            for s in ids:
                d = ch[s]
                ka, va = pick(d, AGE_KEYS); ks, vs = pick(d, SEX_KEYS)
                kt, vt = pick(d, STAGE_KEYS); kg, vg = pick(d, GRADE_KEYS)
                st, src = to_stage(vt) if vt else (np.nan, None)
                ssrc = ssrc or src
                for lbl, k in (("age", ka), ("sex", ks), ("stage", kt), ("grade", kg)):
                    if k:
                        keys.setdefault(lbl, k)
                rec[s] = dict(age=to_age(va) if va else np.nan,
                              male=to_male(vs) if vs else np.nan,
                              stage=st, grade=to_grade(vg) if vg else np.nan)
            C = pd.DataFrame(rec).T
        C.index.name = "sample"
        got = {c: float(C[c].notna().mean()) for c in ["age", "male", "stage", "grade"]}
        if max(got.values()) == 0:
            rows.append(dict(arm=arm, cohort=coh, status="no usable fields",
                             keys_seen="; ".join(sorted({k for d in ch.values() for k in d})[:6])))
            continue
        with open(cov, "w") as fh:
            fh.write(f"# curated_by=00_curate_covariates src={gseid or coh} "
                     f"stage_src={ssrc}\n")
            C.to_csv(fh, sep="\t")
        rows.append(dict(arm=arm, cohort=coh, status="curated", n=len(C),
                         **{f"pct_{k}": round(100 * v) for k, v in got.items()},
                         stage_src=ssrc,
                         keys="; ".join(f"{k}={v}" for k, v in keys.items())))
        print(f"  {arm:10s} {coh:18s} n={len(C):4d}  "
              + "  ".join(f"{k} {round(100*v):3d}%" for k, v in got.items()), flush=True)

T = pd.DataFrame(rows)
os.makedirs(f"{ROOT}/output", exist_ok=True)
T.to_csv(f"{ROOT}/output/curation_coverage.tsv", sep="\t", index=False)
pd.set_option("display.width", 200, "display.max_columns", 20)
print("\n" + T.fillna("").to_string(index=False))
print(f"\n[written] {ROOT}/output/curation_coverage.tsv")
