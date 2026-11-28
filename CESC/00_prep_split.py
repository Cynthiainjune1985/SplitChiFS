"""STEP 00 -- stratified 80/20 split (seed 42), CESC.

REPOINTED: the manuscript version read GDC STAR-Counts TPM from
/mnt/data/cynthia/data/data/tcga_cesc/processed (deleted with the MS data loss).
This version consumes the rebuilt matrix written by 00_build_data.py
(blca_clinical.tsv + blca_log2tpm.tsv, UCSC-Xena TCGA-CESC) and applies the
IDENTICAL split logic: stratify by event, np.random.default_rng(42), 80/20.
"""
import os
import numpy as np, pandas as pd

DIR = os.path.dirname(os.path.abspath(__file__))
SEED = 42

clin = pd.read_csv(f"{DIR}/blca_clinical.tsv", sep="\t", index_col=0)
print(f"clinical with usable OS: n={len(clin)}  deaths={int(clin.event.sum())}")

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

pd.DataFrame([{"case_submitter_id": s, "split": "train"} for s in train_ids] +
             [{"case_submitter_id": s, "split": "unseen"} for s in unseen_ids]
             ).to_csv(f"{DIR}/split_ids.tsv", sep="\t", index=False)
print("saved -> split_ids.tsv")
