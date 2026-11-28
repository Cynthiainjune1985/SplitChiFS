"""Parse each AML (LAML) cohort ONCE into gene-symbol expression + OS survival, caching TSVs.
Train = TCGA-LAML (Xena symbols). Externals = GSE37642 (GPL570+GPL96), GSE12417 (GPL570+GPL96),
GSE71014 (GPL570). Probe->gene = max-variance probe per symbol (GPL570/GPL96 annotations).
Endpoint OS (months). Output: cache/<cohort>_expr.tsv.gz + _surv.tsv
"""
import os, re, gzip, numpy as np, pandas as pd
R="/UPSTREAM/MS/Rep/LAML"; E=f"{R}/external"; C=f"{R}/cache"; os.makedirs(C,exist_ok=True)

def annot_map(path):
    m={}
    with gzip.open(path,"rt",errors="ignore") as f:
        on=False
        for line in f:
            if line.startswith("!platform_table_begin"): on=True; hdr=next(f).rstrip("\n").split("\t"); gi=hdr.index("Gene symbol"); continue
            if line.startswith("!platform_table_end"): break
            if on:
                c=line.rstrip("\n").split("\t")
                if len(c)>gi and c[gi]: m[c[0]]=c[gi].split("///")[0].strip()
    return m
def illumina_map(tbl):
    m={}; hdr=None
    for line in open(f"{E}/{tbl}",errors="ignore"):
        c=line.rstrip("\n").split("\t")
        if c[0]=="ID": hdr=c; si=hdr.index("Symbol"); continue
        if hdr and c[0].startswith("ILMN_") and len(c)>si and c[si] and c[si]!="": m[c[0]]=c[si].strip()
    return m
def parse_series(path):
    gsms,chars=[],[]; rows=[]; in_tab=False; hdr=None; op=gzip.open(path,"rt",errors="ignore")
    for line in op:
        if line.startswith("!Sample_geo_accession"): gsms=[x.strip().strip('"') for x in line.rstrip().split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"): chars.append([x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]])
        elif line.startswith("!series_matrix_table_begin"): in_tab=True; hdr=[x.strip().strip('"') for x in next(op).rstrip().split("\t")]
        elif line.startswith("!series_matrix_table_end"): in_tab=False
        elif in_tab:
            c=line.rstrip("\n").split("\t"); rows.append([c[0].strip('"')]+[np.nan if v.strip('"') in("","null","NA") else float(v.strip('"')) for v in c[1:]])
    op.close()
    expr=pd.DataFrame(rows,columns=hdr).set_index(hdr[0]); expr.columns=hdr[1:]
    meta={g:{"__raw__":[]} for g in gsms}
    for cr in chars:
        for i,val in enumerate(cr):
            if i>=len(gsms) or not val: continue
            meta[gsms[i]]["__raw__"].append(val)
            if ":" in val: k,v=val.split(":",1); meta[gsms[i]][k.strip().lower()]=v.strip()
    return meta,expr
def collapse(expr,p2g):
    sym=pd.Series({p:p2g.get(p) for p in expr.index}); keep=sym.dropna()
    sub=expr.loc[keep.index].copy(); sub["__g__"]=keep.values
    sub["__v__"]=sub.drop(columns="__g__").var(axis=1)
    sub=sub.sort_values("__v__",ascending=False).drop_duplicates("__g__").set_index("__g__").drop(columns="__v__"); return sub
def save(name,expr,surv):
    expr.to_csv(f"{C}/{name}_expr.tsv.gz",sep="\t"); surv.to_csv(f"{C}/{name}_surv.tsv",sep="\t")
    print(f"  {name}: genes={expr.shape[0]} n={len(surv)} events={int(surv.event.sum())}")

g570=annot_map(f"{E}/GPL570.annot.gz"); g96=annot_map(f"{E}/GPL96.annot.gz"); g10558=illumina_map("GPL10558.tbl.txt")
print(f"maps: GPL570={len(g570)} GPL96={len(g96)}")

# ---- TCGA-LAML (train; symbols; OS/OS.time days) ----
tx=pd.read_csv(f"{R}/TCGA_LAML_HiSeqV2.txt.gz",sep="\t",index_col=0); tx=tx[~tx.index.duplicated(keep="first")]
cdr=pd.read_csv(f"{R}/TCGA_LAML_survival.tsv",sep="\t")
cdr["time"]=pd.to_numeric(cdr["OS.time"],errors="coerce")/30.44; cdr["event"]=pd.to_numeric(cdr["OS"],errors="coerce")
cdr=cdr.dropna(subset=["time","event"]); cdr=cdr[cdr["time"]>0].set_index("sample")
ss=[s for s in cdr.index if s in tx.columns]; save("TCGA-LAML",tx[ss],cdr.loc[ss,["time","event"]])

def geo_os(name,pmap,time_key,status_key,dead_val=None,time_div=1.0):
    meta,expr=parse_series(f"{E}/{name}.txt.gz"); rec={}
    for g in expr.columns:
        m=meta[g]; t=m.get(time_key); e=m.get(status_key)
        if t in(None,"","NA") or e in(None,"","NA"): continue
        try: t=float(t)/time_div
        except: continue
        if t<=0: continue
        ev=(1 if dead_val in str(e).lower() else 0) if dead_val else int(float(e))
        rec[g]=(t,ev)
    save(name,collapse(expr,pmap),pd.DataFrame(rec,index=["time","event"]).T)

# GSE37642: "overall survival (days)" + "life status: dead/alive"
geo_os("GSE37642-GPL570",g570,"overall survival (days)","life status",dead_val="dead",time_div=30.44)
geo_os("GSE37642-GPL96", g96, "overall survival (days)","life status",dead_val="dead",time_div=30.44)
# GSE71014: "overall survival (months)" + "event (1: dead, 0:alive)" (nested colons -> raw parse)
def gse71014(pmap):
    meta,expr=parse_series(f"{E}/GSE71014.txt.gz"); rec={}
    for g in expr.columns:
        t=e=None
        for s in meta[g].get("__raw__",[]):
            sl=s.lower()
            if "overall survival" in sl:
                try: t=float(s.split(":")[-1].strip())
                except: pass
            elif sl.startswith("event"):
                try: e=int(float(s.split(":")[-1].strip()))
                except: pass
        if t is not None and e is not None and t>0: rec[g]=(t,e)
    save("GSE71014",collapse(expr,pmap),pd.DataFrame(rec,index=["time","event"]).T)
gse71014(g10558)

# GSE12417: survival embedded in one combined characteristic string
def gse12417(name,pmap):
    meta,expr=parse_series(f"{E}/{name}.txt.gz"); rec={}
    for g in expr.columns:
        s=" ".join(meta[g].get("__raw__",[]))
        md=re.search(r"OS\s*=\s*([\d.]+)\s*days",s); ms=re.search(r"status\s*\([^)]*\)\s*:\s*([01])",s)
        if md and ms:
            t=float(md.group(1))/30.44
            if t>0: rec[g]=(t,int(ms.group(1)))
    save(name,collapse(expr,pmap),pd.DataFrame(rec,index=["time","event"]).T)
gse12417("GSE12417-GPL570",g570)
gse12417("GSE12417-GPL96",g96)
print("DONE cache")
