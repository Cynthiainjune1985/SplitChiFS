"""STEP 0 -- MESOMICS prep + leakage-free 80/20 split (de-leak experiment).

Reproduces the MESOMICS cohort through the SAME strict single-cohort pipeline
used for BLCA/BRCA, so its held-out 20% (`UNSEEN`) is directly comparable to the
original flow's `MESOMICS_unseen` (C=0.782) -- but with the encoding/selection
leak removed (variance + tertiles + discovery + LASSO + CGB all train-only).

Emits the standardized intermediates the rest of the pipeline consumes:
  blca_clinical.tsv   case_submitter_id, time(months), event
  blca_log2tpm.tsv    gene_id, gene_name, + samples  (log2(TPM+1))
  split_ids.tsv       case_submitter_id, split in {train, unseen}
(filenames keep the blca_ prefix only because steps 01-05 reference them.)
"""
import os
import numpy as np, pandas as pd

DIR = os.path.dirname(os.path.abspath(__file__))
MESO = "/mnt/data/cynthia/MESOMICS_data"
GEOUR = f"{MESO}/ge-our_expression"
SEED = 42

# ---- clinical (time months, event) from the MESOMICS matrix used by run_model ----
clin_src = pd.read_csv(f"{MESO}/test/mesomics_matrix.tsv", sep="\t", index_col=0)[["time", "event"]].copy()
clin_src.index = clin_src.index.astype(str)
clin_src = clin_src[clin_src["time"] > 0]
print(f"clinical rows: {len(clin_src)}  events={int(clin_src.event.sum())}")

# ---- expression: salmon merged gene TPM -> log2(TPM+1) ----
ex = pd.read_csv(f"{GEOUR}/MESOMICS/salmon.merged.gene_tpm.tsv", sep="\t")
samp_cols = [c for c in ex.columns if c not in ("gene_id", "gene_name")]
log_block = {c: np.log2(pd.to_numeric(ex[c], errors="coerce").astype(float) + 1.0) for c in samp_cols}
expr = pd.concat([ex[["gene_id", "gene_name"]], pd.DataFrame(log_block)], axis=1)
print(f"expression samples: {len(samp_cols)}")

# ---- intersect ----
common = sorted(set(samp_cols) & set(clin_src.index))
clin = clin_src.loc[common]
expr = expr[["gene_id", "gene_name"] + common]
print(f"cases with survival AND expression: n={len(common)}  events={int(clin.event.sum())}")

# ---- one stratified 80/20 split (by event, seed=42) -- same logic as the flow ----
rng = np.random.default_rng(SEED)
idx = clin.index.to_numpy(); ev = clin["event"].to_numpy()
ipos = np.where(ev == 1)[0]; ineg = np.where(ev == 0)[0]
rng.shuffle(ipos); rng.shuffle(ineg)
n_pos_tr = int(0.8 * len(ipos)); n_neg_tr = int(0.8 * len(ineg))
tr = np.concatenate([ipos[:n_pos_tr], ineg[:n_neg_tr]])
te = np.concatenate([ipos[n_pos_tr:], ineg[n_neg_tr:]])
rng.shuffle(tr); rng.shuffle(te)
train_ids = [idx[i] for i in tr]; unseen_ids = [idx[i] for i in te]
assert set(train_ids).isdisjoint(unseen_ids)
print(f"TRAIN  n={len(train_ids)}  events={int(clin.loc[train_ids,'event'].sum())}")
print(f"UNSEEN n={len(unseen_ids)} events={int(clin.loc[unseen_ids,'event'].sum())}")

clin.to_csv(f"{DIR}/blca_clinical.tsv", sep="\t", index_label="case_submitter_id")
expr.to_csv(f"{DIR}/blca_log2tpm.tsv", sep="\t", index=False)
pd.DataFrame([{"case_submitter_id": s, "split": "train"} for s in train_ids] +
             [{"case_submitter_id": s, "split": "unseen"} for s in unseen_ids]
             ).to_csv(f"{DIR}/split_ids.tsv", sep="\t", index=False)
print("saved -> blca_clinical.tsv, blca_log2tpm.tsv, split_ids.tsv")
