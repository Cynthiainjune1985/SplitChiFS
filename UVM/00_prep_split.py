"""STEP 0 -- TCGA-UVM prep + leakage-free 80/20 split.

Follows the manuscript: "TCGA expression from the GDC and survival from the TCGA-CDR
(PFI for UVM)". UVM has very few deaths, so PFI (progression-free interval) is the
endpoint -- matching the external endpoint (metastasis on GSE22138).

Outputs: blca_clinical.tsv, blca_log2tpm.tsv, split_ids.tsv
(blca_ prefix kept only because steps 01-05 reference these names.)
"""
import os
import numpy as np, pandas as pd

DIR = os.path.dirname(os.path.abspath(__file__))
CDR = "/UPSTREAM/MS/_recovery/TCGA_CDR_survival_all_cancers.txt"
SEED = 42

cdr = pd.read_csv(CDR, sep="\t", dtype=str, low_memory=False)
cdr.columns = [c.strip() for c in cdr.columns]
u = cdr[cdr["cancer type abbreviation"] == "UVM"].copy()
u["time"] = pd.to_numeric(u["PFI.time"], errors="coerce") / 30.4375     # days -> months
u["event"] = pd.to_numeric(u["PFI"], errors="coerce")
u = u.dropna(subset=["time", "event"])
u = u[u["time"] > 0]
clin = (u[["_PATIENT", "time", "event"]].rename(columns={"_PATIENT": "case_submitter_id"})
        .drop_duplicates("case_submitter_id").set_index("case_submitter_id"))
clin["event"] = clin["event"].astype(int)
print(f"TCGA-CDR UVM with usable PFI: n={len(clin)}  events={int(clin.event.sum())}")

ex = pd.read_csv(f"{DIR}/_build/tpm_unstranded.tsv", sep="\t")
meta = ["gene_id", "gene_name", "gene_type"]
case_cols = [c for c in ex.columns if c.startswith("TCGA")]
log_block = {c: np.log2(pd.to_numeric(ex[c], errors="coerce").astype(float) + 1.0) for c in case_cols}
expr = pd.concat([ex[meta], pd.DataFrame(log_block)], axis=1)
print(f"expression cases: {len(case_cols)}")

common = sorted(set(case_cols) & set(clin.index))
clin = clin.loc[common]; expr = expr[meta + common]
print(f"cases with PFI AND expression: n={len(common)}  events={int(clin.event.sum())}")

rng = np.random.default_rng(SEED)
idx = clin.index.to_numpy(); ev = clin["event"].to_numpy()
ipos = np.where(ev == 1)[0]; ineg = np.where(ev == 0)[0]
rng.shuffle(ipos); rng.shuffle(ineg)
ntp, ntn = int(0.8 * len(ipos)), int(0.8 * len(ineg))
tr = np.concatenate([ipos[:ntp], ineg[:ntn]]); te = np.concatenate([ipos[ntp:], ineg[ntn:]])
rng.shuffle(tr); rng.shuffle(te)
train_ids = [idx[i] for i in tr]; unseen_ids = [idx[i] for i in te]
print(f"TRAIN  n={len(train_ids)}  events={int(clin.loc[train_ids,'event'].sum())}")
print(f"UNSEEN n={len(unseen_ids)} events={int(clin.loc[unseen_ids,'event'].sum())}")

clin.to_csv(f"{DIR}/blca_clinical.tsv", sep="\t", index_label="case_submitter_id")
expr.to_csv(f"{DIR}/blca_log2tpm.tsv", sep="\t", index=False)
pd.DataFrame([{"case_submitter_id": s, "split": "train"} for s in train_ids] +
             [{"case_submitter_id": s, "split": "unseen"} for s in unseen_ids]
             ).to_csv(f"{DIR}/split_ids.tsv", sep="\t", index=False)
print("saved -> blca_clinical.tsv, blca_log2tpm.tsv, split_ids.tsv")
