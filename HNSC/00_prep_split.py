"""STEP 0 -- TCGA-OV prep + leakage-free 80/20 split (same flow as BRCA).

TCGA-OV processed TPM matrix columns are already one Primary-Tumor aliquot per
case (case_submitter_id), so no aliquot/sample-type parsing is needed here.
Builds OS, intersects expression+survival, and makes ONE stratified 80/20 split
(by death event, seed 42). Everything downstream uses train only.

Outputs: blca_clinical.tsv, blca_log2tpm.tsv, split_ids.tsv  (blca_ prefix kept
only because steps 01-05 reference these names; they hold OV data here).
"""
import os
import numpy as np, pandas as pd

DIR = os.path.dirname(os.path.abspath(__file__))
OV = os.path.join(DIR, "_build")   # regenerated from GDC (original cynthia path deleted)
SEED = 42

# ---- clinical -> OS ----
cl = pd.read_csv(f"{OV}/clinical.tsv", sep="\t", dtype=str)
cl["event"] = (cl["vital_status"].str.strip() == "Dead").astype(int)
d2d = pd.to_numeric(cl["days_to_death"], errors="coerce")
d2f = pd.to_numeric(cl["days_to_last_follow_up"], errors="coerce")
cl["days"] = np.where(cl["event"].values == 1, d2d, d2f)
cl = cl.dropna(subset=["days"]); cl = cl[cl["days"] > 0].copy()
cl["time"] = cl["days"].astype(float) / 30.4375
clin = cl[["case_submitter_id", "time", "event"]].drop_duplicates("case_submitter_id").set_index("case_submitter_id")
print(f"clinical with usable OS: n={len(clin)}  deaths={int(clin.event.sum())}")

# ---- expression -> log2(TPM+1), columns are case ids ----
ex = pd.read_csv(f"{OV}/tpm_unstranded.tsv", sep="\t")
meta = ["gene_id", "gene_name", "gene_type"]
case_cols = [c for c in ex.columns if c.startswith("TCGA")]
log_block = {c: np.log2(pd.to_numeric(ex[c], errors="coerce").astype(float) + 1.0) for c in case_cols}
expr = pd.concat([ex[meta], pd.DataFrame(log_block)], axis=1)
print(f"expression cases: {len(case_cols)}")

common = sorted(set(case_cols) & set(clin.index))
clin = clin.loc[common]; expr = expr[meta + common]
print(f"cases with survival AND expression: n={len(common)}  events={int(clin.event.sum())}")

# ---- one stratified 80/20 split (by event, seed 42) ----
rng = np.random.default_rng(SEED)
idx = clin.index.to_numpy(); ev = clin["event"].to_numpy()
ipos = np.where(ev == 1)[0]; ineg = np.where(ev == 0)[0]
rng.shuffle(ipos); rng.shuffle(ineg)
ntp = int(0.8 * len(ipos)); ntn = int(0.8 * len(ineg))
tr = np.concatenate([ipos[:ntp], ineg[:ntn]]); te = np.concatenate([ipos[ntp:], ineg[ntn:]])
rng.shuffle(tr); rng.shuffle(te)
train_ids = [idx[i] for i in tr]; unseen_ids = [idx[i] for i in te]
assert set(train_ids).isdisjoint(unseen_ids)
print(f"TRAIN  n={len(train_ids)}  deaths={int(clin.loc[train_ids,'event'].sum())}")
print(f"UNSEEN n={len(unseen_ids)} deaths={int(clin.loc[unseen_ids,'event'].sum())}")

clin.to_csv(f"{DIR}/blca_clinical.tsv", sep="\t", index_label="case_submitter_id")
expr.to_csv(f"{DIR}/blca_log2tpm.tsv", sep="\t", index=False)
pd.DataFrame([{"case_submitter_id": s, "split": "train"} for s in train_ids] +
             [{"case_submitter_id": s, "split": "unseen"} for s in unseen_ids]
             ).to_csv(f"{DIR}/split_ids.tsv", sep="\t", index=False)
print("saved -> blca_clinical.tsv, blca_log2tpm.tsv, split_ids.tsv")
