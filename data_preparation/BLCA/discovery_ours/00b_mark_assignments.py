"""Materialize the exact sample assignments so the pipeline is fully replicable:
  * split         : train / unseen  (from 00_prep_split.py, stratified 80/20, seed 42)
  * landmark_label: poor / good / NA (60-mo landmark on TRAIN, from 02_4split_discovery.py)
  * discovery_fold: A / B / C / D / NA  (the FOUR discovery splits = stratified quarters
                    of the landmark-train set, np.random.default_rng(42), from 02_*)

Reproduces 02_4split_discovery.py's partition EXACTLY (same case order from
blca_train_matrix.tsv, same seed, same split4). Output: sample_assignments.tsv
"""
import os
import numpy as np, pandas as pd
SRC=os.path.dirname(os.path.abspath(__file__)); OUT=SRC
SEED=42; LANDMARK=24.0

split=pd.read_csv(f"{SRC}/split_ids.tsv",sep="\t")                 # case_submitter_id, split
clin=pd.read_csv(f"{SRC}/blca_clinical.tsv",sep="\t",index_col=0)  # time, event
M=pd.read_csv(f"{SRC}/blca_train_matrix.tsv",sep="\t",index_col=0) # TRAIN cases, in 02's order
train_order=list(M.index)                                         # exact ordering 02 sees

# ---- 60-mo landmark on the train cases (same as 02) ----
def landmark(t,e,T=LANDMARK):
    y=np.full(len(t),np.nan); y=np.where((e==1)&(t<=T),1,y); y=np.where(t>T,0,y); return y
t=M["time"].values; e=M["event"].values
y_lm=landmark(t,e)
mask=~np.isnan(y_lm); tr_lm_idx=np.where(mask)[0]; y_tr_lm=y_lm[mask].astype(int)

# ---- stratified 4-quarter partition (identical to 02_4split_discovery.py) ----
rng=np.random.default_rng(SEED)
ipos2=np.where(y_tr_lm==1)[0]; ineg2=np.where(y_tr_lm==0)[0]
rng.shuffle(ipos2); rng.shuffle(ineg2)
def split4(a):
    n=len(a); q=n//4; return a[:q],a[q:2*q],a[2*q:3*q],a[3*q:]
ipA,ipB,ipC,ipD=split4(ipos2); inA,inB,inC,inD=split4(ineg2)
quarters={"A":np.concatenate([ipA,inA]),"B":np.concatenate([ipB,inB]),
          "C":np.concatenate([ipC,inC]),"D":np.concatenate([ipD,inD])}
# map: position-in-landmark-train -> quarter label
lm_pos_to_fold={}
for lab,arr in quarters.items():
    for p in arr: lm_pos_to_fold[int(p)]=lab
# position-in-landmark-train -> case id (tr_lm_idx indexes into train_order)
fold_of_case={}
lmlabel_of_case={}
for lm_pos,mat_row in enumerate(tr_lm_idx):
    cid=train_order[mat_row]
    fold_of_case[cid]=lm_pos_to_fold.get(lm_pos,"NA")
    lmlabel_of_case[cid]="poor" if y_tr_lm[lm_pos]==1 else "good"

# ---- assemble per-sample table ----
rows=[]
for _,r in split.iterrows():
    cid=r["case_submitter_id"]; sp=r["split"]
    rows.append(dict(case_submitter_id=cid, split=sp,
                     time_months=round(float(clin.loc[cid,"time"]),3) if cid in clin.index else np.nan,
                     event=int(clin.loc[cid,"event"]) if cid in clin.index else np.nan,
                     landmark_label=lmlabel_of_case.get(cid,"NA") if sp=="train" else "NA",
                     discovery_fold=fold_of_case.get(cid,"NA") if sp=="train" else "NA"))
out=pd.DataFrame(rows)
out.to_csv(f"{OUT}/sample_assignments.tsv",sep="\t",index=False)

# ---- report ----
tr=out[out.split=="train"]; un=out[out.split=="unseen"]
print(f"TRAIN  n={len(tr)}  events={int(tr.event.sum())}")
print(f"UNSEEN n={len(un)}  events={int(un.event.sum())}")
print(f"landmark-train (with 24-mo label): n={(tr.landmark_label!='NA').sum()} "
      f"(poor={int((tr.landmark_label=='poor').sum())} good={int((tr.landmark_label=='good').sum())})")
print("\ndiscovery folds (the 4 splits):")
print(tr[tr.discovery_fold!='NA'].groupby(['discovery_fold','landmark_label']).size().unstack(fill_value=0))
print("\nsaved -> sample_assignments.tsv")
