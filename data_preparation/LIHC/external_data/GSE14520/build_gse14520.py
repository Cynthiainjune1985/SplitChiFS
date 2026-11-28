"""Assemble GSE14520 (Roessler 2010, HCC China) -> expr_symbol.tsv + clinical_os.tsv.

Per external_data/SOURCES.md: Affymetrix HT_HG-U133A (GPL3921) series matrix, log2.
Probe->symbol via the GPL3921 annotation, multi-probe genes mean-collapsed.
Tumour samples only. OS is NOT in the series matrix -- it comes from the GEO
supplement (Survival months / Survival status), joined on the supplement's Affy_GSM.
"""
import gzip
import numpy as np
import pandas as pd

# ---- series matrix -> probe x GSM ----
rows, gsms = [], None
with gzip.open("GSE14520-GPL3921_series_matrix.txt.gz", "rt", errors="replace") as f:
    in_tbl = False
    for ln in f:
        if ln.startswith("!series_matrix_table_begin"):
            in_tbl = True
            continue
        if ln.startswith("!series_matrix_table_end"):
            break
        if in_tbl:
            c = ln.rstrip("\n").split("\t")
            c = [x.strip('"') for x in c]
            if gsms is None:
                gsms = c[1:]
            else:
                rows.append(c)
ex = pd.DataFrame(rows).set_index(0)
ex.columns = gsms
ex = ex.apply(pd.to_numeric, errors="coerce")
print(f"series matrix: {ex.shape[0]} probes x {ex.shape[1]} samples")

# ---- probe -> symbol ----
# GPL3921.annot.gz is GEO SOFT format: ^/!/# lines precede the real header,
# which is the row beginning with "ID". Using the wrong column silently maps to
# gene TITLES rather than symbols, so the header is located explicitly.
p2g = {}
with gzip.open("GPL3921.annot.gz", "rt", errors="replace") as f:
    hdr = None
    for ln in f:
        if ln.startswith(("^", "!", "#")) or not ln.strip():
            continue
        c = ln.rstrip("\n").split("\t")
        if hdr is None and c[0] == "ID":
            hdr = c
            gi = hdr.index("Gene symbol")
            continue
        if hdr is not None and len(c) > gi and c[gi] and c[gi] != "-":
            p2g[c[0]] = c[gi].split("///")[0].strip()
if not p2g:
    raise SystemExit("probe->symbol map empty -- annotation header not found")
ex = ex.loc[[p for p in ex.index if p in p2g]]
ex.index = [p2g[p] for p in ex.index]
ex = ex.groupby(level=0).mean()          # mean-collapse multi-probe genes
print(f"symbol matrix: {ex.shape[0]} genes")

# ---- supplement -> tumour samples + OS ----
sup = pd.read_csv("GSE14520_Extra_Supplement.txt.gz", sep="\t", dtype=str)
sup.columns = [c.strip() for c in sup.columns]
sup = sup[sup["Tissue Type"].astype(str).str.strip().str.lower() == "tumor"]
tcol = [c for c in sup.columns if c.lower().startswith("survival months")][0]
scol = [c for c in sup.columns if c.lower().startswith("survival status")][0]
sup["time"] = pd.to_numeric(sup[tcol], errors="coerce")
sup["event"] = pd.to_numeric(sup[scol], errors="coerce")
sup = sup.dropna(subset=["time", "event", "Affy_GSM"])
sup = sup[sup["time"] > 0]
sup = sup[sup["Affy_GSM"].isin(ex.columns)].drop_duplicates("Affy_GSM")

cl = pd.DataFrame({"time": sup["time"].values, "event": sup["event"].astype(int).values},
                  index=sup["Affy_GSM"].values)
cl.index.name = "sample"
ex = ex[list(cl.index)]
ex.index.name = "gene"
ex.to_csv("expr_symbol.tsv", sep="\t")
cl.to_csv("clinical_os.tsv", sep="\t")
print(f"tumours with expression+OS: n={len(cl)} deaths={int(cl.event.sum())} median FU={cl.time.median():.1f} mo")
