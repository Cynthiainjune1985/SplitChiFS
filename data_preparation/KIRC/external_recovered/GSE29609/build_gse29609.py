#!/usr/bin/env python
"""GSE29609 (Edeline, ccRCC, GPL1708 Agilent). Expression already normalized; within-cohort rank
neutralizes. Survival: 'death (1=yes, 0=no)' + 'survival time' (months). Per-sample field search
because characteristics rows are not column-aligned."""
import gzip,re,os
import numpy as np, pandas as pd
D=os.path.dirname(os.path.abspath(__file__))
raw=gzip.open(f"{D}/GSE29609_series_matrix.txt.gz","rt").read().splitlines()
# --- sample ids + characteristics ---
gsm=None; char_rows=[]
for ln in raw:
    if ln.startswith("!Sample_geo_accession"): gsm=[x.strip('"') for x in ln.split("\t")[1:]]
    if ln.startswith("!Sample_characteristics_ch1"): char_rows.append([x.strip('"') for x in ln.split("\t")[1:]])
n=len(gsm)
def field(i,key):
    for row in char_rows:
        v=row[i]
        if v.lower().startswith(key): return v.split(":",1)[1].strip()
    return None
rows=[]
for i in range(n):
    d=field(i,"death (1=yes"); t=field(i,"survival time")
    if d is None or t is None or t=="" : continue
    try: t=float(t); e=int(float(d))
    except: continue
    if t<=0: continue
    rows.append((gsm[i],t,e))
cl=pd.DataFrame(rows,columns=["sample","OS.months","OS"])
cl.to_csv(f"{D}/clinical_os.tsv",sep="\t",index=False)
print("clinical:",cl.shape,"events:",int(cl.OS.sum()))
# --- expression ---
# GPL1708 map: ID -> GENE_SYMBOL
gmap={}
intable=False
for ln in open(f"{D}/GPL1708.txt"):
    if ln.startswith("!platform_table_begin"): intable=True; hdr=None; continue
    if ln.startswith("!platform_table_end"): break
    if intable:
        p=ln.rstrip("\n").split("\t")
        if hdr is None: hdr=p; gi=hdr.index("GENE_SYMBOL"); continue
        if len(p)>gi and p[gi] and p[gi]!="": gmap[p[0]]=p[gi]
# data
lines=raw
start=[i for i,l in enumerate(lines) if l.startswith("!series_matrix_table_begin")][0]+1
end=[i for i,l in enumerate(lines) if l.startswith("!series_matrix_table_end")][0]
from io import StringIO
dat=pd.read_csv(StringIO("\n".join(lines[start:end])),sep="\t")
dat=dat.rename(columns={dat.columns[0]:"ID"})
dat["ID"]=dat["ID"].astype(str)
dat["gene"]=dat["ID"].map(gmap)
dat=dat.dropna(subset=["gene"])
sc=[c for c in dat.columns if c.startswith("GSM")]
dat["_var"]=dat[sc].var(axis=1)
dat=dat.sort_values("_var").drop_duplicates("gene",keep="last")
expr=dat.set_index("gene")[sc]
expr.to_csv(f"{D}/expr_symbol.tsv",sep="\t")
print("expr:",expr.shape,"| overlap w/ survival:",len(set(sc)&set(cl['sample'])))
