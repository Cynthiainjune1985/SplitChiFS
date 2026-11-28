"""
Build EORTC 22033-26033 (GSE107850) into the same shape as the other LGG
external cohorts: expr_symbol.tsv (gene x sample) + clinical_os.tsv
(sample/time/event, time in MONTHS to match CGGA/Rembrandt/Gravendeel).

Platform GPL14951 (Illumina HT-12 WG-DASL v4), values already log2.  Probes are
collapsed to gene symbols by MAX MEAN EXPRESSION, the usual choice for Illumina
where multiple probes per gene differ mainly in hybridisation efficiency.

Endpoint is PROGRESSION-FREE survival, not overall survival.  That is a real
difference from the other cohorts and must not be silently pooled with them --
it is written to clinical_os.tsv for format compatibility but the endpoint is
recorded in cohort_meta.json so downstream code cannot forget.

idh.status is carried through separately: it is the variable needed to test
whether LGG's interaction inflation is latent-subtype structure.
"""
import gzip
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = f"{HERE}/GSE107850_series_matrix.txt.gz"
OUT = os.path.dirname(HERE) + "/EORTC_GSE107850"
os.makedirs(OUT, exist_ok=True)

# ---- characteristics --------------------------------------------------------
chars, samples = [], None
with gzip.open(SRC, "rt") as f:
    for line in f:
        if line.startswith("!Sample_geo_accession"):
            samples = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            chars.append([x.strip('"') for x in line.rstrip("\n").split("\t")[1:]])
        elif line.startswith("!series_matrix_table_begin"):
            break

meta = {}
for row in chars:
    keys = {v.split(":", 1)[0].strip() for v in row if ":" in v}
    if len(keys) != 1:
        continue
    k = keys.pop()
    meta[k] = [v.split(":", 1)[1].strip() if ":" in v else np.nan for v in row]
print(f"samples={len(samples)}  characteristic fields: {sorted(meta)}")

pfs_ev = next(k for k in meta if "event" in k.lower())
pfs_tm = next(k for k in meta if "pfs" in k.lower() and "day" in k.lower())
idh_k = next((k for k in meta if "idh" in k.lower()), None)

time_days = pd.to_numeric(pd.Series(meta[pfs_tm]), errors="coerce")
event = pd.Series(meta[pfs_ev]).str.strip().str.lower().map(
    {"yes": 1, "no": 0, "1": 1, "0": 0})
clin = pd.DataFrame({"sample": samples,
                     "time": time_days / 30.4375,      # days -> months
                     "event": event})
if idh_k:
    clin["idh"] = pd.Series(meta[idh_k]).str.strip().str.lower()
clin = clin.dropna(subset=["time", "event"])
clin["event"] = clin["event"].astype(int)
print(f"usable survival: n={len(clin)}  events={int(clin.event.sum())}  "
      f"median PFS={clin.time.median():.1f} months")
if idh_k:
    print("  idh:", clin.idh.value_counts().to_dict())

# ---- expression -------------------------------------------------------------
X = pd.read_csv(SRC, sep="\t", comment="!", index_col=0, low_memory=False)
X = X.apply(pd.to_numeric, errors="coerce").dropna(how="all")
X.index = X.index.astype(str).str.strip('"')
X.columns = [c.strip('"') for c in X.columns]
print(f"expression matrix: {X.shape[0]} probes x {X.shape[1]} samples")

p2s = pd.read_csv(f"{HERE}/probe2symbol.tsv", sep="\t", header=None,
                  names=["probe", "symbol"], dtype=str)
p2s = p2s[p2s.symbol.notna() & (p2s.symbol != "") & (p2s.symbol != "Symbol")]
p2s = p2s[~p2s.symbol.str.startswith("ERCC-")]
sym = p2s.set_index("probe")["symbol"]

X = X.loc[X.index.isin(sym.index)]
X = X.assign(_sym=sym.reindex(X.index).values)
X = X.loc[X._sym.notna()]
# collapse probes -> gene by max mean expression
order = X.drop(columns="_sym").mean(axis=1).sort_values(ascending=False).index
X = X.loc[order]
X = X[~X._sym.duplicated(keep="first")].set_index("_sym")
X.index.name = "gene"
X = X[[c for c in clin["sample"] if c in X.columns]]
clin = clin[clin["sample"].isin(X.columns)]
print(f"collapsed: {X.shape[0]} genes x {X.shape[1]} samples")

X.to_csv(f"{OUT}/expr_symbol.tsv", sep="\t")
clin[["sample", "time", "event"]].to_csv(f"{OUT}/clinical_os.tsv",
                                         sep="\t", index=False)
if idh_k:
    clin[["sample", "idh"]].to_csv(f"{OUT}/idh_status.tsv", sep="\t", index=False)
json.dump({"cohort": "EORTC_GSE107850", "accession": "GSE107850",
           "platform": "GPL14951 Illumina HT-12 WG-DASL v4",
           "endpoint": "progression-free survival (PFS)",
           "endpoint_warning": "PFS, NOT overall survival -- do not pool "
                               "naively with the OS cohorts",
           "time_units": "months", "n": int(len(clin)),
           "events": int(clin.event.sum()), "n_genes": int(X.shape[0]),
           "has_idh": bool(idh_k)},
          open(f"{OUT}/cohort_meta.json", "w"), indent=2)
print(f"[written] {OUT}/expr_symbol.tsv, clinical_os.tsv, cohort_meta.json")
