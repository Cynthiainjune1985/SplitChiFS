#!/usr/bin/env python
"""Build CPTAC-CCRCC external cohort from GDC STAR-Counts + GDC clinical.
Expression: log2(TPM+1), gene_name collapse by max variance. Survival: OS (vital_status + days)."""
import json,glob,os
import numpy as np, pandas as pd
D=os.path.dirname(os.path.abspath(__file__))
case2file=json.load(open(f"{D}/case2file.json"))   # {case_submitter_id: gdc_file_id}
file2case={v:k for k,v in case2file.items()}       # map file_id -> case
cols={}
for path in glob.glob(f"{D}/raw/*/*.augmented_star_gene_counts.tsv"):
    fid=os.path.basename(os.path.dirname(path))
    case=file2case.get(fid)
    if case is None: continue
    df=pd.read_csv(path,sep="\t",comment="#",header=0)
    df=df[~df.gene_name.isna() & df.gene_id.str.startswith("ENSG")]
    s=df.groupby("gene_name")["tpm_unstranded"].max()  # collapse dup gene_names by max
    cols[case]=np.log2(s+1)
expr=pd.DataFrame(cols)
expr=expr.dropna(how="all")
expr.to_csv(f"{D}/expr_symbol.tsv",sep="\t")
print("expr:",expr.shape)
# clinical
cl=json.load(open(f"{D}/clinical.json"))
rows=[]
for h in cl:
    cid=h["submitter_id"]
    demo=h.get("demographic",{}); dx=(h.get("diagnoses") or [{}])[0]
    vs=demo.get("vital_status");
    dtd=demo.get("days_to_death"); dfu=dx.get("days_to_last_follow_up")
    if vs=="Dead" and dtd is not None: t=dtd; e=1
    elif vs=="Alive" and dfu is not None: t=dfu; e=0
    else: continue
    if t is None or t<=0: continue
    rows.append((cid,t/30.44,e))
cldf=pd.DataFrame(rows,columns=["sample","OS.months","OS"]).drop_duplicates("sample")
cldf=cldf[cldf["sample"].isin(expr.columns)]
cldf.to_csv(f"{D}/clinical_os.tsv",sep="\t",index=False)
print("clinical:",cldf.shape,"events:",int(cldf.OS.sum()))
