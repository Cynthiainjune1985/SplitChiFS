#!/usr/bin/env python
"""STEP 0 -- build TCGA-BLCA discovery inputs from recovered UCSC-Xena RNA-seq + TCGA-CDR OS.
Mirrors Rep/KIRC/discovery_ours setup. seed-42 stratified 80/20 train/unseen split.
Outputs (in this dir): split_ids.tsv, blca_clinical.tsv, blca_log2tpm.tsv
"""
import os
import numpy as np, pandas as pd
DIR=os.path.dirname(os.path.abspath(__file__))
XENA=f"{DIR}/../tcga_blca_xena"
SEED=42
# --- survival from TCGA-CDR (BLCA) ---
cdr=pd.read_csv("/UPSTREAM/MS/_recovery/TCGA_CDR_survival_all_cancers.txt",sep="\t")
b=cdr[cdr["cancer type abbreviation"]=="BLCA"][["sample","OS","OS.time"]].dropna()
b=b[b["OS.time"]>0]
b["time"]=b["OS.time"]/30.44; b["event"]=b["OS"].astype(int)
clin=b.set_index("sample")[["time","event"]]
# --- expression (Xena HiSeqV2 = log2(norm_count+1), symbol x sample) ---
ex=pd.read_csv(f"{XENA}/TCGA_BLCA_HiSeqV2_expression.txt.gz",sep="\t",index_col=0)
ex.index.name="gene_name"
# primary tumors only (-01), intersect with survival
tumor=[c for c in ex.columns if c.endswith("-01")]
samples=[s for s in tumor if s in clin.index]
ex=ex[samples]
clin=clin.loc[samples]
print(f"BLCA: {len(samples)} primary tumors with OS | events={int(clin.event.sum())}")
# --- seed-42 stratified 80/20 split ---
rng=np.random.default_rng(SEED)
def strat_split(clin,frac=0.2):
    unseen=[]
    for ev in [0,1]:
        ids=clin.index[clin.event==ev].tolist(); rng.shuffle(ids)
        k=int(round(len(ids)*frac)); unseen+=ids[:k]
    unseen=set(unseen)
    return ["unseen" if s in unseen else "train" for s in clin.index]
clin=clin.copy(); split=strat_split(clin)
sp=pd.DataFrame({"case_submitter_id":clin.index,"split":split})
sp.to_csv(f"{DIR}/split_ids.tsv",sep="\t",index=False)
ntr=(sp.split=="train").sum(); nun=(sp.split=="unseen").sum()
etr=int(clin.loc[sp[sp.split=='train'].case_submitter_id,'event'].sum())
print(f"train n={ntr} (events {etr})  unseen n={nun} (events {int(clin.event.sum())-etr})")
# --- write clinical + log2 expression matrix (gene_id, gene_name, samples...) ---
clin.to_csv(f"{DIR}/blca_clinical.tsv",sep="\t",index_label="case_submitter_id")
out=ex.copy()
out.insert(0,"gene_name",out.index)
out.insert(0,"gene_id",out.index)
out.reset_index(drop=True).to_csv(f"{DIR}/blca_log2tpm.tsv",sep="\t",index=False)
print(f"expr matrix: {ex.shape[0]} genes x {len(samples)} samples")
# --- landmark balance check ---
for T in [24,36,48,60]:
    y=np.where((clin.event==1)&(clin.time<=T),1,np.where(clin.time>T,0,np.nan))
    m=~np.isnan(y); tr=[s for s in sp[sp.split=='train'].case_submitter_id]
    ytr=y[[list(clin.index).index(s) for s in tr]]
    poor=int(np.nansum(ytr==1)); good=int(np.nansum(ytr==0))
    print(f"  landmark {T}mo (train): poor={poor} good={good} (labeled={poor+good})")
