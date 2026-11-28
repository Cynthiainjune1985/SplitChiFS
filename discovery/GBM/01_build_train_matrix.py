"""STEP 1 -- top-1000-variance tertile matrix, TRAIN ONLY.

Mirrors the original `00_build_bueno_matrix.py` tertile-matrix builder, with the
leakage firewall made explicit: variance ranking and tertile (33.33/66.67)
thresholds are computed on the 256 TRAIN cases ONLY.  The 65 unseen cases are
never read here, so they cannot influence which genes are kept or where the
tertile cut-points fall.

Output:
  blca_train_matrix.tsv   rows=train cases, cols = time, event, EXP_<label>
                          EXP features are tertile 0/1/2 of log2(TPM+1).
  gene_label_map.tsv      EXP label -> gene_id, gene_name  (for later resolution)
"""
import os
import numpy as np, pandas as pd

DIR = os.path.dirname(os.path.abspath(__file__))
TOPK = 1000

clin = pd.read_csv(f"{DIR}/blca_clinical.tsv", sep="\t", index_col=0)
split = pd.read_csv(f"{DIR}/split_ids.tsv", sep="\t")
train_ids = split.loc[split.split == "train", "case_submitter_id"].tolist()

ex = pd.read_csv(f"{DIR}/blca_log2tpm.tsv", sep="\t")

# unique, stable gene label: prefer gene_name; fallback to gene_id when the name
# is empty or duplicated (same rule as the Bueno matrix builder)
ex["label"] = ex["gene_name"].fillna("").astype(str)
dup = ex["label"].duplicated(keep=False) | (ex["label"].str.len() == 0)
ex.loc[dup, "label"] = ex.loc[dup, "gene_id"]
label_map = ex[["label", "gene_id", "gene_name"]].copy()

# samples x genes (log2 TPM already), TRAIN ONLY
expL = ex.set_index("label")[train_ids].astype(float).T   # rows=train cases
expL = expL.loc[:, ~expL.columns.duplicated(keep="first")]
print(f"train cases={expL.shape[0]}  genes={expL.shape[1]}")

# top-1000 variance genes -- variance computed on TRAIN ONLY
var = expL.var(axis=0)
top = var.nlargest(TOPK).index.tolist()
expL = expL[top]
print(f"selected top-{TOPK} variance genes (train-derived)")

# per-gene tertile thresholds from TRAIN ONLY
tert = pd.DataFrame(index=expL.index, columns=expL.columns, dtype=int)
thr_rows = []
for g in expL.columns:
    v = expL[g].values
    q1, q2 = np.nanpercentile(v, [33.33, 66.67])
    tert[g] = np.where(v <= q1, 0, np.where(v <= q2, 1, 2))
    thr_rows.append({"label": g, "q1_33": q1, "q2_67": q2})
tert.columns = [f"EXP_{g}" for g in tert.columns]

X = pd.concat([clin.loc[train_ids, ["time", "event"]], tert], axis=1)
print(f"train matrix: {X.shape}  events={int(X.event.sum())}")
X.to_csv(f"{DIR}/blca_train_matrix.tsv", sep="\t", index_label="case_submitter_id")

label_map[label_map.label.isin(top)].to_csv(f"{DIR}/gene_label_map.tsv", sep="\t", index=False)
pd.DataFrame(thr_rows).to_csv(f"{DIR}/train_tertile_thresholds.tsv", sep="\t", index=False)
print("saved -> blca_train_matrix.tsv, gene_label_map.tsv, train_tertile_thresholds.tsv")
