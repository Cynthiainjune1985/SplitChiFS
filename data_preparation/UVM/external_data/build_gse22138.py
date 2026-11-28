"""GSE22138 (Laurent 2011, uveal melanoma, Institut Curie) -> expr_symbol.tsv + clinical_os.tsv.

Endpoint is METASTASIS-free survival: `months to endpoint` + `metastasis` (yes/no) from the
series-matrix characteristics -- this is the external endpoint the manuscript uses for UVM.
Affymetrix GPL570; probe->symbol via the platform .annot (GEO SOFT: the real header is the
line starting `ID`; parsing naively maps to gene TITLES and yields zero coverage silently).
"""
import gzip, sys
import pandas as pd

rows, hdr, gsms, chars, in_tbl = [], None, None, {}, False
with gzip.open("GSE22138/m.txt.gz", "rt", errors="replace") as f:
    for ln in f:
        if ln.startswith("!Sample_geo_accession"):
            gsms = [x.strip('"') for x in ln.rstrip("\n").split("\t")[1:]]
        elif ln.startswith("!Sample_characteristics_ch1"):
            vals = [x.strip().strip('"') for x in ln.rstrip("\n").split("\t")[1:]]
            if vals and ":" in vals[0]:
                key = vals[0].split(":", 1)[0].strip().lower()
                chars.setdefault(key, [v.split(":", 1)[1].strip() if ":" in v else "" for v in vals])
        elif ln.startswith("!series_matrix_table_begin"): in_tbl = True
        elif ln.startswith("!series_matrix_table_end"): break
        elif in_tbl:
            c = [x.strip('"') for x in ln.rstrip("\n").split("\t")]
            if hdr is None: hdr = c[1:]
            else: rows.append(c)
ex = pd.DataFrame(rows).set_index(0); ex.columns = hdr
ex = ex.apply(pd.to_numeric, errors="coerce")

p2g, h, gi = {}, None, None
with gzip.open("GSE22138/GPL570.annot.gz", "rt", errors="replace") as f:
    for ln in f:
        if ln.startswith(("^", "!", "#")) or not ln.strip(): continue
        c = ln.rstrip("\n").split("\t")
        if h is None and c[0] == "ID":
            h = c; gi = h.index("Gene symbol"); continue
        if h is not None and len(c) > gi and c[gi] and c[gi] != "-":
            p2g[c[0]] = c[gi].split("///")[0].strip()
if not p2g: sys.exit("probe->symbol map empty")
ex = ex.loc[[p for p in ex.index if p in p2g]]
ex.index = [p2g[p] for p in ex.index]
ex = ex.groupby(level=0).mean()

t = pd.to_numeric(pd.Series(chars["months to endpoint"], index=gsms), errors="coerce")
e = pd.Series(chars["metastasis"], index=gsms).astype(str).str.strip().str.lower().map({"yes": 1, "no": 0})
cl = pd.DataFrame({"time": t, "event": e}).dropna()
cl = cl[cl.time > 0]
cl = cl.loc[[s for s in cl.index if s in ex.columns]]
cl.index.name = "sample"
ex = ex[list(cl.index)]; ex.index.name = "gene"
ex.to_csv("GSE22138/expr_symbol.tsv", sep="\t")
cl.astype({"event": int}).to_csv("GSE22138/clinical_os.tsv", sep="\t")
print(f"GSE22138: {ex.shape[0]} genes x n={len(cl)}  metastasis events={int(cl.event.sum())}  medFU={cl.time.median():.1f} mo")
