"""Rebuild the two GEO expression matrices for PAAD.

Survival is NOT rebuilt: all three cohorts' `clinical_os.tsv` survived on disk and match the
manuscript exactly (125/84, 65/49, 90/58). GSE71729's series matrix carries no survival fields
at all (only "sample type"), so its OS could not be regenerated from GEO in any case.

  GSE71729 (Moffitt 2015, custom Agilent) -- series-matrix row IDs are ALREADY gene symbols.
  GSE62452 (Affymetrix GPL6244)           -- probe -> symbol via the platform .annot
                                             (GEO SOFT: locate the real `ID` header explicitly).
"""
import gzip, sys
import pandas as pd


def series_matrix(path):
    rows, hdr = [], None
    with gzip.open(path, "rt", errors="replace") as f:
        in_tbl = False
        for ln in f:
            if ln.startswith("!series_matrix_table_begin"):
                in_tbl = True; continue
            if ln.startswith("!series_matrix_table_end"):
                break
            if in_tbl:
                c = [x.strip('"') for x in ln.rstrip("\n").split("\t")]
                if hdr is None: hdr = c[1:]
                else: rows.append(c)
    ex = pd.DataFrame(rows).set_index(0)
    ex.columns = hdr
    return ex.apply(pd.to_numeric, errors="coerce")


def probe2gene(path):
    p2g, hdr, gi = {}, None, None
    with gzip.open(path, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith(("^", "!", "#")) or not ln.strip(): continue
            c = ln.rstrip("\n").split("\t")
            if hdr is None and c[0] == "ID":
                hdr = c; gi = hdr.index("Gene symbol"); continue
            if hdr is not None and len(c) > gi and c[gi] and c[gi] != "-":
                p2g[c[0]] = c[gi].split("///")[0].strip()
    if not p2g: sys.exit(f"probe->symbol map empty for {path}")
    return p2g


def finish(ex, tag):
    cl = pd.read_csv(f"{tag}/clinical_os.tsv", sep="\t", index_col=0)
    cl.index = cl.index.astype(str)
    keep = [s for s in cl.index if s in ex.columns]
    ex = ex[keep]; ex.index.name = "gene"
    ex.to_csv(f"{tag}/expr_symbol.tsv", sep="\t")
    print(f"{tag}: {ex.shape[0]} genes x {len(keep)}/{len(cl)} samples matched to preserved clinical")


# GSE71729 -- row IDs already symbols
ex = series_matrix("GSE71729/GSE71729_series_matrix.txt.gz")
ex = ex.groupby(level=0).mean()
finish(ex, "GSE71729")

# GSE62452 -- probe -> symbol
ex = series_matrix("GSE62452/GSE62452_series_matrix.txt.gz")
p2g = probe2gene("GSE62452/GPL6244.annot.gz")
ex = ex.loc[[p for p in ex.index if p in p2g]]
ex.index = [p2g[p] for p in ex.index]
ex = ex.groupby(level=0).mean()
finish(ex, "GSE62452")
