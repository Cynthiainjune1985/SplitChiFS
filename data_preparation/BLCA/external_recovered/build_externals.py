#!/usr/bin/env python
"""Build 3 external BLCA cohorts from GEO series matrices → expr_symbol.tsv + clinical_os.tsv each.
  GSE13507  GPL6102 Illumina HumanRef-8 v2  | OS: 'overall survival'(death/survival)+'survival month'
  GSE31684  GPL570  Affy HG-U133 Plus 2      | OS: 'survival.months'+'last known status'(DOD/DOC=death)
  GSE32894  GPL6947 Illumina HumanHT-12 v3   | DSS: 'time_to_dod_(months)'+'dod_event_(yes/no)'
Probes→genes via platform table (Symbol col), max-variance collapse; per-sample field search for survival.
"""
import os,gzip,re
import numpy as np, pandas as pd
from io import StringIO
D=os.path.dirname(os.path.abspath(__file__))

def platform_map(gpl):
    """probe_id -> gene symbol from a GEO platform table."""
    lines=open(f"{D}/{gpl}.txt",encoding="latin-1").read().splitlines()
    s=[i for i,l in enumerate(lines) if l.startswith("!platform_table_begin")][0]+1
    e=[i for i,l in enumerate(lines) if l.startswith("!platform_table_end")][0]
    hdr=lines[s].split("\t")
    # pick symbol column
    cand=[c for c in hdr if c.lower() in ("symbol","gene symbol","ilmn_gene","gene_symbol")]
    if not cand: cand=[c for c in hdr if "symbol" in c.lower()]
    sym=cand[0]; gi=hdr.index(sym); idc=0
    m={}
    for l in lines[s+1:e]:
        p=l.split("\t")
        if len(p)>gi and p[gi] and p[gi] not in ("","---"): m[p[idc]]=p[gi].split("///")[0].strip()
    return m

def read_matrix(gse):
    raw=gzip.open(f"{D}/{gse}_series_matrix.txt.gz","rt",encoding="latin-1").read().splitlines()
    gsm=[x.strip('"') for l in raw if l.startswith("!Sample_geo_accession") for x in l.split("\t")[1:]]
    char=[[x.strip('"') for x in l.split("\t")[1:]] for l in raw if l.startswith("!Sample_characteristics_ch1")]
    s=[i for i,l in enumerate(raw) if l.startswith("!series_matrix_table_begin")][0]+1
    e=[i for i,l in enumerate(raw) if l.startswith("!series_matrix_table_end")][0]
    dat=pd.read_csv(StringIO("\n".join(raw[s:e])),sep="\t")
    dat=dat.rename(columns={dat.columns[0]:"ID"}); dat["ID"]=dat["ID"].astype(str)
    return gsm,char,dat

def field(char,i,key):
    for row in char:
        v=row[i]
        if v.lower().startswith(key.lower()): return v.split(":",1)[1].strip()
    return None

def build(gse,gpl,parse_surv):
    gsm,char,dat=read_matrix(gse)
    # survival
    rows=[]
    for i,g in enumerate(gsm):
        r=parse_surv(char,i)
        if r is not None: rows.append((g,r[0],r[1]))
    cl=pd.DataFrame(rows,columns=["sample","time","event"]).dropna()
    cl=cl[cl.time>0]
    # expression probe->gene
    m=platform_map(gpl)
    dat["gene"]=dat["ID"].map(m); dat=dat.dropna(subset=["gene"])
    sc=[c for c in dat.columns if c.startswith("GSM")]
    dat[sc]=dat[sc].apply(pd.to_numeric,errors="coerce")
    dat["_v"]=dat[sc].var(axis=1)
    dat=dat.sort_values("_v").drop_duplicates("gene",keep="last")
    expr=dat.set_index("gene")[sc]
    # log2 if looks linear (Illumina often linear intensities)
    if np.nanmedian(expr.values)>50: expr=np.log2(expr.clip(lower=1)+1)
    outdir=f"{D}/{gse}"; os.makedirs(outdir,exist_ok=True)
    expr.to_csv(f"{outdir}/expr_symbol.tsv",sep="\t")
    cl=cl[cl["sample"].isin(expr.columns)]
    cl.to_csv(f"{outdir}/clinical_os.tsv",sep="\t",index=False)
    print(f"{gse}: expr {expr.shape} | clinical {cl.shape[0]} events {int(cl.event.sum())}")

# --- per-cohort survival parsers (return (time_months, event) or None) ---
def surv_13507(char,i):
    st=field(char,i,"overall survival"); mo=field(char,i,"survival month")
    if st is None or mo is None: return None
    try: return (float(mo), 1 if "death" in st.lower() else 0)
    except: return None
def surv_31684(char,i):
    mo=field(char,i,"survival.months"); st=field(char,i,"last known status")
    if mo is None or st is None: return None
    try: return (float(mo), 1 if st.strip().upper() in ("DOD","DOC","DEAD") else 0)
    except: return None
def surv_32894(char,i):
    mo=field(char,i,"time_to_dod_(months)"); ev=field(char,i,"dod_event_(yes/no)")
    if mo is None or ev is None: return None
    try: return (float(mo), 1 if ev.strip().lower()=="yes" else 0)
    except: return None

build("GSE13507","GPL6102",surv_13507)
build("GSE31684","GPL570",surv_31684)
build("GSE32894","GPL6947",surv_32894)
