"""STEP 0 -- TCGA-BLCA prep + leakage-free 80/20 split.

Single-cohort adaptation of the MESOMICS/Bueno "epi" flow:
  - 80% TRAIN  = discovery + feature selection + model training
  - 20% UNSEEN = locked aside here, never touched until final validation

This script ONLY:
  1. Builds overall survival (OS) from the GDC clinical table.
  2. Builds a samples x genes log2(TPM+1) expression frame (Primary Tumor only,
     one aliquot per case), keyed by case_submitter_id.
  3. Restricts to cases with BOTH survival and expression.
  4. Does ONE stratified 80/20 split (by death event, seed=42) and writes the
     split IDs.  Nothing downstream re-derives this split.

It performs NO variance ranking, NO tertile binning, NO ranking -- those are
done later on TRAIN ONLY, so the unseen 20% cannot leak into any fitted
quantity.

Outputs (in this folder):
  blca_clinical.tsv      case_submitter_id, time(months), event(0/1)
  blca_log2tpm.tsv       genes x cases, log2(TPM+1)  (gene_id, gene_name, + cases)
  split_ids.tsv          case_submitter_id, split in {train, unseen}
"""
import os
import numpy as np, pandas as pd

DIR  = os.path.dirname(os.path.abspath(__file__))
BLCA = "/mnt/data/cynthia/data/data/tcga_brca/processed"
SEED = 42

# ---------------- clinical -> OS ----------------
cl = pd.read_csv(f"{BLCA}/clinical.tsv", sep="\t", dtype=str)
cl["event"] = (cl["vital_status"].str.strip() == "Dead").astype(int)
d2d = pd.to_numeric(cl["days_to_death"], errors="coerce")
d2f = pd.to_numeric(cl["days_to_last_follow_up"], errors="coerce")
days = np.where(cl["event"].values == 1, d2d, d2f)
cl["days"] = days
cl = cl.dropna(subset=["days"])
cl = cl[cl["days"] > 0].copy()
cl["time"]  = cl["days"].astype(float) / 30.4375           # days -> months
clin = (cl[["case_submitter_id", "time", "event"]]
        .drop_duplicates("case_submitter_id")
        .set_index("case_submitter_id"))
print(f"clinical with usable OS: n={len(clin)}  deaths={int(clin.event.sum())}")

# ---------------- expression -> samples x genes log2(TPM+1) ----------------
ex = pd.read_csv(f"{BLCA}/tpm_unstranded.tsv", sep="\t")
meta_cols = ["gene_id", "gene_name", "gene_type"]
samp_cols = [c for c in ex.columns if c.startswith("TCGA")]
# Primary Tumor only = sample-type code "01" (4th hyphen field, e.g. ...-01A)
pt_cols = [c for c in samp_cols if c.split("-")[3][:2] == "01"]
print(f"expression columns: total={len(samp_cols)}  primary-tumor(01)={len(pt_cols)}")

# case id = first 3 TCGA fields; keep ONE aliquot per case (first occurrence)
def case_of(col): return "-".join(col.split("-")[:3])
case_to_col = {}
for c in pt_cols:
    cid = case_of(c)
    if cid not in case_to_col:        # deterministic: first column wins
        case_to_col[cid] = c
print(f"unique primary-tumor cases: {len(case_to_col)}")

# log2(TPM+1) per chosen aliquot, indexed by case id (built in one concat)
log_block = {cid: np.log2(pd.to_numeric(ex[col], errors="coerce").astype(float) + 1.0)
             for cid, col in case_to_col.items()}
expr = pd.concat([ex[meta_cols], pd.DataFrame(log_block)], axis=1)

# ---------------- intersect ----------------
case_cols = list(case_to_col.keys())
common = sorted(set(case_cols) & set(clin.index))
print(f"cases with survival AND expression: n={len(common)}")
clin = clin.loc[common]
expr = expr[meta_cols + common]

# ---------------- ONE stratified 80/20 split (by event), seed=42 ----------------
# Same stratified-shuffle logic used throughout the original flow (split_8020).
rng = np.random.default_rng(SEED)
idx = clin.index.to_numpy()
ev  = clin["event"].to_numpy()
ipos = np.where(ev == 1)[0]; ineg = np.where(ev == 0)[0]
rng.shuffle(ipos); rng.shuffle(ineg)
n_pos_tr = int(0.8 * len(ipos)); n_neg_tr = int(0.8 * len(ineg))
tr = np.concatenate([ipos[:n_pos_tr], ineg[:n_neg_tr]])
te = np.concatenate([ipos[n_pos_tr:], ineg[n_neg_tr:]])
rng.shuffle(tr); rng.shuffle(te)
train_ids = [idx[i] for i in tr]
unseen_ids = [idx[i] for i in te]
assert set(train_ids).isdisjoint(unseen_ids), "LEAK: train/unseen overlap!"
print(f"TRAIN  n={len(train_ids)}  deaths={int(clin.loc[train_ids,'event'].sum())}")
print(f"UNSEEN n={len(unseen_ids)} deaths={int(clin.loc[unseen_ids,'event'].sum())}")

# ---------------- write ----------------
clin.to_csv(f"{DIR}/blca_clinical.tsv", sep="\t", index_label="case_submitter_id")
expr.to_csv(f"{DIR}/blca_log2tpm.tsv", sep="\t", index=False)
pd.DataFrame(
    [{"case_submitter_id": s, "split": "train"} for s in train_ids] +
    [{"case_submitter_id": s, "split": "unseen"} for s in unseen_ids]
).to_csv(f"{DIR}/split_ids.tsv", sep="\t", index=False)
print("saved -> blca_clinical.tsv, blca_log2tpm.tsv, split_ids.tsv")
