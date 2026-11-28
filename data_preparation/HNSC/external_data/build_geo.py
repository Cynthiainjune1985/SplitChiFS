"""Assemble the two HNSC external cohorts from GEO series matrices.

  GSE65858 (Wichmann 2015, Illumina GPL10558) -- OS from `os` (days) + `os_event`
  GSE41613 (oral SCC, Affymetrix GPL570)      -- OS from `fu time` (months) + `vital`

Probe -> symbol via the platform .annot (GEO SOFT: ^/!/# preamble precedes the real
`ID` header -- parsing it naively maps to gene TITLES and silently yields 0 coverage,
so the header is located explicitly and an empty map raises).
Multi-probe genes are mean-collapsed. Output: expr_symbol.tsv + clinical_os.tsv
"""
import gzip, sys
import numpy as np, pandas as pd


def series_matrix(path):
    rows, gsms, chars = [], None, {}
    with gzip.open(path, "rt", errors="replace") as f:
        in_tbl = False
        for ln in f:
            if ln.startswith("!Sample_geo_accession"):
                gsms = [x.strip('"') for x in ln.rstrip("\n").split("\t")[1:]]
            elif ln.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip().strip('"') for x in ln.rstrip("\n").split("\t")[1:]]
                if vals and ":" in vals[0]:
                    key = vals[0].split(":", 1)[0].strip().lower()
                    chars.setdefault(key, [v.split(":", 1)[1].strip() if ":" in v else "" for v in vals])
            elif ln.startswith("!series_matrix_table_begin"):
                in_tbl = True
            elif ln.startswith("!series_matrix_table_end"):
                break
            elif in_tbl:
                c = [x.strip('"') for x in ln.rstrip("\n").split("\t")]
                rows.append(c)
    hdr = rows[0][1:]
    ex = pd.DataFrame(rows[1:]).set_index(0)
    ex.columns = hdr
    return ex.apply(pd.to_numeric, errors="coerce"), gsms, chars


def probe2gene(path):
    p2g, hdr, gi = {}, None, None
    with gzip.open(path, "rt", errors="replace") as f:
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
        sys.exit(f"probe->symbol map empty for {path}")
    return p2g


def collapse(ex, p2g):
    ex = ex.loc[[p for p in ex.index if p in p2g]]
    ex.index = [p2g[p] for p in ex.index]
    return ex.groupby(level=0).mean()


# ---------------- GSE65858 ----------------
ex, gsms, ch = series_matrix("GSE65858/GSE65858_series_matrix.txt.gz")
ex.columns = gsms
ex = collapse(ex, probe2gene("GSE65858/GPL10558.annot.gz"))
t = pd.to_numeric(pd.Series(ch["os"], index=gsms), errors="coerce") / 30.4375   # days -> months
# os_event is TRUE/FALSE text, not 0/1 -- to_numeric would silently NaN the whole column
_ev = pd.Series(ch["os_event"], index=gsms).astype(str).str.strip().str.upper()
e = _ev.map({"TRUE": 1, "FALSE": 0, "1": 1, "0": 0})
cl = pd.DataFrame({"time": t, "event": e}).dropna()
cl = cl[cl.time > 0]
cl = cl.loc[[s for s in cl.index if s in ex.columns]]
cl.index.name = "sample"
ex[list(cl.index)].rename_axis("gene").to_csv("GSE65858/expr_symbol.tsv", sep="\t")
cl.astype({"event": int}).to_csv("GSE65858/clinical_os.tsv", sep="\t")
print(f"GSE65858: {ex.shape[0]} genes, n={len(cl)} deaths={int(cl.event.sum())} medFU={cl.time.median():.1f} mo")

# ---------------- GSE41613 ----------------
ex, gsms, ch = series_matrix("GSE41613/GSE41613_series_matrix.txt.gz")
ex.columns = gsms
ex = collapse(ex, probe2gene("GSE41613/GPL570.annot.gz"))
t = pd.to_numeric(pd.Series(ch["fu time"], index=gsms), errors="coerce")        # already months
vital = pd.Series(ch["vital"], index=gsms).astype(str).str.lower()
e = vital.str.startswith("dead").astype(int)                                    # any death = OS event
cl = pd.DataFrame({"time": t, "event": e}).dropna()
cl = cl[cl.time > 0]
cl = cl.loc[[s for s in cl.index if s in ex.columns]]
cl.index.name = "sample"
ex[list(cl.index)].rename_axis("gene").to_csv("GSE41613/expr_symbol.tsv", sep="\t")
cl.astype({"event": int}).to_csv("GSE41613/clinical_os.tsv", sep="\t")
print(f"GSE41613: {ex.shape[0]} genes, n={len(cl)} deaths={int(cl.event.sum())} medFU={cl.time.median():.1f} mo")
