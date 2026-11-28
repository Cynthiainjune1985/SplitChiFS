"""Parse each DLBCL cohort ONCE into gene-symbol expression + OS survival, caching small TSVs.
Platforms: Illumina GPL14951 (GSE181063 train), GPL8432 (GSE32918), Affy GPL570 (GSE10846, GSE87371),
symbols (TCGA-DLBC). Probe->gene = max-variance probe per symbol. Endpoint OS (months).
Output: cache/<cohort>_expr.tsv.gz + cache/<cohort>_surv.tsv
"""
import os, gzip, re, numpy as np, pandas as pd
R="/UPSTREAM/MS/Rep/DLBC"; E=f"{R}/external"; C=f"{R}/cache"; os.makedirs(C,exist_ok=True)

# ---------- probe -> symbol maps ----------
def gpl570_map():
    m={}
    with gzip.open(f"{E}/GPL570.annot.gz","rt",errors="ignore") as f:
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

# ---------- series-matrix parser ----------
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
            if ":" not in val: continue
            k,v=val.split(":",1); meta[gsms[i]][k.strip().lower()]=v.strip()
    return meta,expr
def raw_field(m,label):
    """extract nested 'Clinical info: Follow up status: DEAD' style fields by label substring."""
    lab=label.lower()
    for s in m.get("__raw__",[]):
        if lab in s.lower(): return s.split(":")[-1].strip()
    return None

def collapse(expr,p2g):
    sym=pd.Series({p:p2g.get(p) for p in expr.index}); keep=sym.dropna()
    sub=expr.loc[keep.index].copy(); sub["__g__"]=keep.values
    var=sub.drop(columns="__g__").var(axis=1)
    sub["__v__"]=var; sub=sub.sort_values("__v__",ascending=False).drop_duplicates("__g__")  # max-variance probe/gene
    sub=sub.set_index("__g__").drop(columns="__v__"); return sub

def save(name,expr,surv):
    expr.to_csv(f"{C}/{name}_expr.tsv.gz",sep="\t"); surv.to_csv(f"{C}/{name}_surv.tsv",sep="\t")
    print(f"  {name}: genes={expr.shape[0]} samples_with_surv={len(surv)} events={int(surv.event.sum())}")

g570=gpl570_map(); g14951=illumina_map("GPL14951.tbl.txt"); g8432=illumina_map("GPL8432.tbl.txt")
print(f"maps: GPL570={len(g570)} GPL14951={len(g14951)} GPL8432={len(g8432)}")

# ===== GSE181063 (TRAIN, Illumina GPL14951; DLBCL subset; os_status, os_followup_y) =====
meta,expr=parse_series(f"{E}/GSE181063_series_matrix.txt.gz")
dlbcl=[g for g in expr.columns if "diffuse large b-cell" in meta.get(g,{}).get("case_diagnostic_subtype_icdo3","").lower()]
rec={}
for g in dlbcl:
    m=meta[g]; st=m.get("os_status"); fu=m.get("os_followup_y")
    if st in("0","1") and fu not in(None,"","NA"):
        try: t=float(fu)*12.0
        except: continue
        if t>0: rec[g]=(t,int(st))
surv=pd.DataFrame(rec,index=["time","event"]).T
save("GSE181063",collapse(expr[dlbcl],g14951),surv)

# ===== GSE10846 (GPL570; Follow up status, Follow up years) =====
meta,expr=parse_series(f"{E}/GSE10846_series_matrix.txt.gz")
rec={}
for g in expr.columns:
    m=meta[g]; st=raw_field(m,"Follow up status"); fu=raw_field(m,"Follow up years")
    if st and fu not in(None,"","NA"):
        try: t=float(fu)*12.0
        except: continue
        if t>0: rec[g]=(t,1 if "dead" in st.lower() else 0)
save("GSE10846",collapse(expr,g570),pd.DataFrame(rec,index=["time","event"]).T)

# ===== GSE87371 (GPL570; os_time [months], cens_os) =====
meta,expr=parse_series(f"{E}/GSE87371_series_matrix.txt.gz")
rec={}
for g in expr.columns:
    m=meta[g]; t=m.get("os_time"); e=m.get("cens_os")
    if t not in(None,"","NA") and e not in(None,"","NA"):
        try: t=float(t); e=int(float(e))
        except: continue
        if t>0: rec[g]=(t,1-e)   # cens_os=1 means censored -> event=1-cens_os
save("GSE87371",collapse(expr,g570),pd.DataFrame(rec,index=["time","event"]).T)

# ===== GSE32918 (GPL8432 Illumina; follow-up status, follow-up years) =====
meta,expr=parse_series(f"{E}/GSE32918_series_matrix.txt.gz")
rec={}
for g in expr.columns:
    m=meta[g]; st=m.get("follow-up status"); fu=m.get("follow-up years")
    if st and fu not in(None,"","NA"):
        try: t=float(fu)*12.0
        except: continue
        if t>0: rec[g]=(t,1 if "dead" in st.lower() else 0)
save("GSE32918",collapse(expr,g8432),pd.DataFrame(rec,index=["time","event"]).T)

# ===== TCGA-DLBC (symbols; OS, OS.time days) =====
tx=pd.read_csv(f"{R}/TCGA_DLBC_HiSeqV2.txt.gz",sep="\t",index_col=0); tx=tx[~tx.index.duplicated(keep="first")]
cdr=pd.read_csv(f"{R}/TCGA_DLBC_survival.tsv",sep="\t")
cdr["time"]=pd.to_numeric(cdr["OS.time"],errors="coerce")/30.44; cdr["event"]=pd.to_numeric(cdr["OS"],errors="coerce")
cdr=cdr.dropna(subset=["time","event"]); cdr=cdr[cdr["time"]>0].set_index("sample")
ss=[s for s in cdr.index if s in tx.columns]
save("TCGA-DLBC",tx[ss],cdr.loc[ss,["time","event"]])
print("DONE cache")
