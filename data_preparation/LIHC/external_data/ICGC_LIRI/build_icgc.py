"""Assemble ICGC LIRI-JP -> expr_symbol.tsv + clinical_os.tsv (per external_data/SOURCES.md).

release_28 shards are headerless; columns follow the ICGC exp_seq / donor specs:
  exp_seq : 1 icgc_donor_id .. 5 submitted_sample_id, 8 gene_id, 9 normalized_read_count (FPKM)
  donor   : 1 icgc_donor_id, 6 donor_vital_status, 17 donor_survival_time (days)
Tumour samples only (submitted_sample_id contains '_Cancer'), pivoted gene x donor.
"""
import glob, gzip
import pandas as pd

recs = {}
for f in glob.glob("parts/*exp_seq*"):
    with gzip.open(f, "rt", errors="replace") as fh:
        for ln in fh:
            c = ln.rstrip("\n").split("\t")
            if len(c) < 9 or "_Cancer" not in c[4]:
                continue
            try:
                v = float(c[8])
            except ValueError:
                continue
            # 9 donors contribute >1 _Cancer specimen; average their replicates
            # rather than letting the last shard read win.
            a = recs.setdefault(c[7], {}).setdefault(c[0], [0.0, 0])
            a[0] += v; a[1] += 1
recs = {g: {d: t[0] / t[1] for d, t in dd.items()} for g, dd in recs.items()}
ex = pd.DataFrame(recs).T.sort_index()
ex.index.name = "gene"
ex.to_csv("expr_symbol.tsv", sep="\t")
print(f"expression: {ex.shape[0]} genes x {ex.shape[1]} donors")

rows = {}
for f in glob.glob("parts/*donor*"):
    with gzip.open(f, "rt", errors="replace") as fh:
        for ln in fh:
            c = ln.rstrip("\n").split("\t")
            if len(c) < 17:
                continue
            try:
                t = float(c[16]) / 30.4375
            except ValueError:
                continue
            rows[c[0]] = (t, int(c[5].strip().lower() == "deceased"))
cl = pd.DataFrame(rows, index=["time", "event"]).T
cl = cl[cl.time > 0]
cl.index.name = "sample"
cl = cl.loc[[d for d in cl.index if d in ex.columns]]
cl.to_csv("clinical_os.tsv", sep="\t")
print(f"clinical: n={len(cl)} deaths={int(cl.event.sum())} median FU={cl.time.median():.1f} mo")
