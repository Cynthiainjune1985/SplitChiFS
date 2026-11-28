#!/usr/bin/env python3
"""STEP 21 -- Export the sample IDs that define every split and every external cohort.

The expression matrices are 15 GB and are not carried in git (see .gitignore); they are
deposited as an archive with a DOI.  What a reader actually needs in order to know *which
patients* each number was computed on is small, so it IS carried in git:

    ids/splits/<ARM>.tsv            TCGA/TARGET discovery cohort, train vs unseen
    ids/external/<ARM>__<COHORT>.tsv   sample IDs of each external validation cohort
    ids/COHORT_INDEX.tsv            one row per cohort: arm, role, source, accession, n

Only identifiers are exported -- no expression values and no clinical variables -- so the
tree stays redistributable regardless of the terms attached to any individual cohort.

The access-restricted NCARD cohort is excluded here as everywhere else in this package.

Run:  python3 scripts/21_export_ids.py
"""
import os, glob, csv, sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(HERE, "data")
OUT  = os.path.join(HERE, "ids")

# KIRC carries two copies of its externals: external_recovered/ is what the pipeline reads
# (kirc_pathway4split_pipeline.py:45), deployed_origin/ is a superseded snapshot whose CPTAC
# holds a different sample set (105 vs 233).  Only the canonical copy is exported.
SKIP_DIR_PARTS = ("deployed_origin",)
FORBIDDEN = ("NCARD",)

# accession / download provenance, keyed by the exported cohort name
SOURCES = {
 "METABRIC":        ("cBioPortal datahub", "brca_metabric", "https://github.com/cBioPortal/datahub/tree/master/public/brca_metabric"),
 "SCAN_B_GSE96058": ("GEO",  "GSE96058",  "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96058"),
 "CPTAC":           ("CPTAC / GDC", "CPTAC-3 ccRCC", "https://portal.gdc.cancer.gov/projects/CPTAC-3"),
 "EMTAB1980":       ("ArrayExpress", "E-MTAB-1980", "https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-1980"),
 "CGGA_325":        ("CGGA", "mRNAseq_325", "http://www.cgga.org.cn/download.jsp"),
 "CGGA_693":        ("CGGA", "mRNAseq_693", "http://www.cgga.org.cn/download.jsp"),
 "EORTC_GSE107850": ("GEO",  "GSE107850",  "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107850"),
 "Gravendeel":      ("GEO",  "GSE16011",   "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE16011"),
 "Rembrandt":       ("GEO / REMBRANDT", "GSE108476", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108476"),
}
SOURCES["ICGC_LIRI"]  = ("ICGC", "LIRI-JP", "https://dcc.icgc.org/projects/LIRI-JP")
SOURCES["PACA_AU"]    = ("ICGC", "PACA-AU", "https://dcc.icgc.org/projects/PACA-AU")
SOURCES["mp2prt"]     = ("GDC", "MP2PRT-ALL", "https://portal.gdc.cancer.gov/projects/MP2PRT-ALL")
SOURCES["Blum"]       = ("ArrayExpress", "E-MTAB-6877", "https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-6877")
SOURCES["NCI2023"]    = ("Publication supplement", "Nair et al. 2023, Tables S3 and S4 (dbGaP phs002207)", "https://doi.org/10.1016/j.xcrm.2023.100938")

# The discovery (train/held-out) cohort is NOT TCGA for every arm: DLBC trains on a GEO
# series, ALL/TARGET_ALL on TARGET-ALL-P2, MESO on the MESOMICS pan-MPM set.
DISCOVERY = {
 "ALL":        ("GDC / TARGET", "TARGET-ALL-P2", "https://portal.gdc.cancer.gov/projects/TARGET-ALL-P2"),
 "TARGET_ALL": ("GDC / TARGET", "TARGET-ALL-P2", "https://portal.gdc.cancer.gov/projects/TARGET-ALL-P2"),
 "DLBC":       ("GEO", "GSE181063", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181063"),
 "MESO":       ("MESOMICS data release (GitHub)", "EGAS00001004812", "https://github.com/IARCbioinfo/MESOMICS_data"),
}

# cohorts held in <arm>/cache/<NAME>_surv.tsv rather than a clinical_os.tsv directory.
# The arm's own training series is listed here so it is not double-counted as external.
CACHE_TRAIN = {"DLBC": "GSE181063", "LAML": "TCGA-LAML"}


def source_for(cohort):
    """Resolve a cohort directory name to (source_db, accession, url).

    Directory names carry suffixes the archives do not know about: a tissue restriction
    (GSE30219_SQC) or a platform (GSE12417-GPL570).  Strip both to recover the accession,
    and keep the platform in the accession string where one was present.
    """
    if cohort in SOURCES:
        return SOURCES[cohort]
    if cohort.upper().startswith("TCGA-"):
        proj = cohort.upper()
        return ("GDC / TCGA", proj, f"https://portal.gdc.cancer.gov/projects/{proj}")
    base = cohort.split("_")[0].split("-")[0]     # GSE30219_SQC / GSE12417-GPL570 -> GSE12417
    if base.startswith("GSE"):
        plat = cohort.split("-", 1)[1] if "-" in cohort else ""
        acc = f"{base} ({plat})" if plat.startswith("GPL") else base
        return ("GEO", acc, f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={base}")
    return ("see DATA_AVAILABILITY.md", cohort, "")


# E-MTAB-1980 was staged with positional sample labels (1..106); the archive's own labels
# are ccRCC-<n> with exactly those numbers (verified against emtab_files.txt).  Restore the
# archive form so every exported ID resolves at its source.
RELABEL = {"EMTAB1980": lambda i: f"ccRCC-{i}" if i.isdigit() else i}


def read_col(path, col):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        if col not in (rd.fieldnames or []):
            return None
        return [r[col] for r in rd if r.get(col)]


def main():
    os.makedirs(f"{OUT}/splits", exist_ok=True)
    os.makedirs(f"{OUT}/external", exist_ok=True)
    index, n_split, n_ext = [], 0, 0

    # ---- discovery cohorts: train / unseen ----
    for p in sorted(glob.glob(f"{DATA}/*/split_ids.tsv")):
        arm = p.split(os.sep)[-2]
        with open(p, newline="", encoding="utf-8-sig") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        idc = "case_submitter_id" if "case_submitter_id" in rows[0] else list(rows[0])[0]
        with open(f"{OUT}/splits/{arm}.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["sample_id", "split"])
            for r in rows:
                w.writerow([r[idc], r["split"]])
        counts = {}
        for r in rows:
            counts[r["split"]] = counts.get(r["split"], 0) + 1
        src, acc, url = DISCOVERY.get(
            arm, ("GDC / TCGA", f"TCGA-{arm}", f"https://portal.gdc.cancer.gov/projects/TCGA-{arm}"))
        for split, n in sorted(counts.items()):
            index.append([arm, arm, "train" if split == "train" else "held-out (unseen)",
                          src, acc, n, f"ids/splits/{arm}.tsv", url])
        n_split += 1

    # ---- external validation cohorts ----
    for p in sorted(glob.glob(f"{DATA}/*/*/*/clinical_os.tsv")):
        rel = os.path.relpath(p, DATA)
        if any(part in rel for part in SKIP_DIR_PARTS):
            continue
        parts = rel.split(os.sep)
        arm, cohort = parts[0], parts[-2]
        if any(f in cohort.upper() for f in FORBIDDEN):
            continue
        ids = read_col(p, "sample")
        if not ids:
            print(f"  ! {arm}/{cohort}: no usable sample IDs -- skipped", file=sys.stderr)
            continue
        if cohort in RELABEL:
            ids = [RELABEL[cohort](i) for i in ids]
        with open(f"{OUT}/external/{arm}__{cohort}.tsv", "w", encoding="utf-8") as fh:
            fh.write("sample_id\n")
            fh.writelines(f"{i}\n" for i in ids)
        src, acc, url = source_for(cohort)
        index.append([arm, cohort, "external validation", src, acc, len(ids),
                      f"ids/external/{arm}__{cohort}.tsv", url])
        n_ext += 1

    # ---- externals held as <arm>/cache/<NAME>_surv.tsv (DLBC, LAML) ----
    for p in sorted(glob.glob(f"{DATA}/*/cache/*_surv.tsv")):
        arm = p.split(os.sep)[-3]
        cohort = os.path.basename(p)[:-len("_surv.tsv")]
        if cohort == CACHE_TRAIN.get(arm) or any(f in cohort.upper() for f in FORBIDDEN):
            continue
        ids = read_col(p, "sample") or read_col(p, "")
        if not ids:
            print(f"  ! {arm}/{cohort}: no usable sample IDs -- skipped", file=sys.stderr)
            continue
        safe = cohort.replace("/", "-")
        with open(f"{OUT}/external/{arm}__{safe}.tsv", "w", encoding="utf-8") as fh:
            fh.write("sample_id\n"); fh.writelines(f"{i}\n" for i in ids)
        src, acc, url = source_for(cohort)
        index.append([arm, cohort, "external validation", src, acc, len(ids),
                      f"ids/external/{arm}__{safe}.tsv", url])
        n_ext += 1

    # ---- one-off external layouts ----
    ONEOFF = [
      ("ALL",        "mp2prt",  f"{DATA}/ALL/external/mp2prt/clinical.tsv",             "case",       "\t"),
      ("TARGET_ALL", "mp2prt",  f"{DATA}/TARGET_ALL/external/mp2prt/clinical.tsv",      "case",       "\t"),
      ("MESO",       "Blum",    f"{DATA}/MESO/external_data/survival_blum_external.tsv","sample",     "\t"),
      ("MESO",       "NCI2023", f"{DATA}/MESO/external_data/NCI2023_clinical.csv",      "Patient_ID", ","),
    ]
    for arm, cohort, path, col, delim in ONEOFF:
        if not os.path.exists(path):
            continue
        with open(path, newline="", encoding="utf-8-sig") as fh:
            ids = [r[col] for r in csv.DictReader(fh, delimiter=delim) if r.get(col)]
        if not ids:
            continue
        with open(f"{OUT}/external/{arm}__{cohort}.tsv", "w", encoding="utf-8") as fh:
            fh.write("sample_id\n"); fh.writelines(f"{i}\n" for i in ids)
        src, acc, url = source_for(cohort)
        index.append([arm, cohort, "external validation", src, acc, len(ids),
                      f"ids/external/{arm}__{cohort}.tsv", url])
        n_ext += 1

    index.sort(key=lambda r: (r[0], r[2], r[1]))
    with open(f"{OUT}/COHORT_INDEX.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["arm", "cohort", "role", "source_db", "accession", "n", "id_file", "url"])
        w.writerows(index)

    print(f"wrote {n_split} split files, {n_ext} external cohort files, "
          f"{len(index)} index rows -> ids/")


if __name__ == "__main__":
    main()
