"""Rebuild the three GEO expression matrices for STAD.

Survival is NOT rebuilt: all three `clinical_os.tsv` survived and match the manuscript exactly
(269/138, 192/95, 433/209). GSE62254's OS is not in GEO at all (per SOURCES.md it came from a
curated ACRG table), so reusing the preserved file is the only faithful option.

  GSE62254 / GSE15459 -- Affymetrix GPL570
  GSE84437            -- Illumina GPL6947
Probe->symbol via the platform .annot (GEO SOFT: the real header is the line starting `ID`;
parsing naively maps to gene TITLES and silently yields zero coverage, so it is located
explicitly and an empty map raises). Multi-probe genes mean-collapsed.
"""
import gzip, sys
import pandas as pd


def series_matrix(path):
    rows, hdr, in_tbl = [], None, False
    with gzip.open(path, "rt", errors="replace") as f:
        for ln in f:
            if ln.startswith("!series_matrix_table_begin"): in_tbl = True; continue
            if ln.startswith("!series_matrix_table_end"): break
            if in_tbl:
                c = [x.strip('"') for x in ln.rstrip("\n").split("\t")]
                if hdr is None: hdr = c[1:]
                else: rows.append(c)
    ex = pd.DataFrame(rows).set_index(0); ex.columns = hdr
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


for tag, annot in (("GSE62254", "GPL570.annot.gz"),
                   ("GSE15459", "GPL570.annot.gz"),
                   ("GSE84437", "GPL6947.annot.gz")):
    ex = series_matrix(f"{tag}/m.txt.gz")
    p2g = probe2gene(annot)
    ex = ex.loc[[p for p in ex.index if p in p2g]]
    ex.index = [p2g[p] for p in ex.index]
    ex = ex.groupby(level=0).mean()
    cl = pd.read_csv(f"{tag}/clinical_os.tsv", sep="\t", index_col=0); cl.index = cl.index.astype(str)
    keep = [s for s in cl.index if s in ex.columns]
    ex = ex[keep]; ex.index.name = "gene"
    ex.to_csv(f"{tag}/expr_symbol.tsv", sep="\t")
    print(f"{tag}: {ex.shape[0]} genes x {len(keep)}/{len(cl)} samples matched")
