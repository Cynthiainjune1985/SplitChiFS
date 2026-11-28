"""Cohort loaders for the two arms whose external data is not in the standard layout.

MESO keeps Blum and NCI2023 as flat files rather than per-cohort directories, and ALL /
TARGET_ALL key MP2PRT expression on file UUIDs while its clinical table keys on case. The
shared `_arm_io.load_arm` finds neither, so both arms silently returned no external cohorts
until these were written.

NCARD is access-restricted, is not staged, and must never appear in any output.
"""
import os, json
import numpy as np
import pandas as pd

SRC = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def is_internal(cohort, arm):
    """True for an arm's OWN TCGA data, however the source table spells it.

    Lives here so every consumer applies one rule. Three arms label their training cohort
    `TCGA-<ARM>` rather than `TCGA-unseen` (MESO, DLBC, LAML), which the literal `UNSEEN` sets
    elsewhere in the package did not match -- so the training cohort was being averaged into
    "mean external C" for those arms.
    """
    c = str(cohort)
    return (c.upper() == f"TCGA-{str(arm).upper()}"
            or c.lower().replace("_", "-") in ("held-out", "heldout", "unseen", "tcga-unseen",
                                               "merged-heldout"))


def meso_cohorts():
    D = f"{SRC}/data/MESO/external_data"
    out = []
    try:
        E = pd.read_csv(f"{D}/expression_blum_external.tsv.gz", sep="\t", index_col=0)
        E = E[~E.index.duplicated(keep="first")]; E.columns = E.columns.astype(str)
        cl = pd.read_csv(f"{D}/survival_blum_external.tsv", sep="\t").set_index("sample")
        cl.index = cl.index.astype(str)
        ss = [x for x in cl.index if x in E.columns]
        if len(ss) >= 10:
            out.append(("Blum", E, ss, cl.loc[ss, "months"].values.astype(float),
                        cl.loc[ss, "event"].astype(int).values))
    except Exception as ex:
        print(f"  [Blum] {ex}")

    # NCI2023 -- the arm's SECOND publication-safe external cohort, previously unread. The docstring
    # above always said "Blum and NCI2023", but only Blum was returned, so every MESO external
    # number in this package rested on one cohort.
    #
    # The file is Table S3 of the NCI paper, and `read_excel(..., index_col=0)` returns nothing
    # usable: sheet `b_expr_processed` carries three junk rows above the real header, so the
    # header must be read at row 3. That is why earlier attempts matched 0 samples and gave up.
    # 15,086 genes x 100 samples; 99 match the clinical table with usable overall survival.
    # `Overall survival` is in DAYS -- converted to months here to match Blum's `months`.
    try:
        X = pd.ExcelFile(f"{D}/NCI2023_expr.xlsx")
        E = X.parse("b_expr_processed", header=3)
        E = E.rename(columns={E.columns[0]: "gene"}).set_index("gene")
        E = E[~E.index.duplicated(keep="first")]
        E.columns = [str(c).strip() for c in E.columns]
        cl = pd.read_csv(f"{D}/NCI2023_clinical.csv", encoding="utf-8-sig")
        cl["Patient_ID"] = cl["Patient_ID"].astype(str).str.strip()
        cl = cl.set_index("Patient_ID")
        ev = pd.to_numeric(cl["live/dead (1 = dead, 0 = alive at last contact)"], errors="coerce")
        tm = pd.to_numeric(cl["Overall survival"], errors="coerce") / 30.4375
        ss = [s for s in cl.index if s in E.columns
              and np.isfinite(tm.get(s, np.nan)) and np.isfinite(ev.get(s, np.nan))]
        if len(ss) >= 10:
            out.append(("NCI2023", E, ss, tm.loc[ss].values.astype(float),
                        ev.loc[ss].astype(int).values))
    except Exception as ex:
        print(f"  [NCI2023] {ex}")
    return out


def mp2prt_cohort(arm):
    """expr_bench_log2.tsv carries ~1,035 genes, not the transcriptome; panel genes outside it
    are imputed at rank 0.5. That applies equally to every panel and to the random draws, so
    within-arm comparisons stay fair while the absolute C is not comparable across arms."""
    D = f"{SRC}/data/{arm}/external/mp2prt"
    try:
        f2c = json.load(open(f"{D}/file2case.json"))
        E = pd.read_csv(f"{D}/expr_bench_log2.tsv", sep="\t", index_col=0)
        E = E[~E.index.duplicated(keep="first")]
        E.columns = [str(f2c.get(str(c), c)) for c in E.columns]
        E = E.loc[:, ~pd.Index(E.columns).duplicated()]
        cl = pd.read_csv(f"{D}/clinical.tsv", sep="\t").set_index("case")
        cl.index = cl.index.astype(str)
        ss = [x for x in cl.index if x in E.columns]
        if len(ss) < 10:
            return []
        return [("MP2PRT", E, ss, cl.loc[ss, "os_mo"].values.astype(float),
                 cl.loc[ss, "event"].astype(int).values)]
    except Exception as ex:
        print(f"  [mp2prt {arm}] {ex}")
        return []
