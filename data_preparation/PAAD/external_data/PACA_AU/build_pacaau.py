"""Assemble ICGC PACA-AU -> expr_symbol.tsv (per external_data/SOURCES.md).

release_28 shards are headerless; ICGC exp_seq columns:
  1 icgc_donor_id .. 5 submitted_sample_id, 8 gene_id (ENSG here), 9 normalized_read_count (FPKM).
Gene IDs are Ensembl, so they are mapped to symbols with the GENCODE annotation that ships in the
TCGA STAR files (_build/tpm_unstranded.tsv), keeping the two cohorts on one symbol vocabulary.
Donors with >1 sample are averaged. Survival is the preserved clinical_os.tsv (90 donors/58 deaths).
"""
import glob, gzip, os
import pandas as pd

D = os.path.dirname(os.path.abspath(__file__))
BUILD = os.path.abspath(f"{D}/../../_build")

ann = pd.read_csv(f"{BUILD}/tpm_unstranded.tsv", sep="\t", usecols=["gene_id", "gene_name"])
ann["ensg"] = ann["gene_id"].astype(str).str.split(".").str[0]
e2s = dict(zip(ann["ensg"], ann["gene_name"]))
print(f"ENSG->symbol map: {len(e2s)}")

cl = pd.read_csv(f"{D}/clinical_os.tsv", sep="\t", index_col=0)
want = set(cl.index.astype(str))

acc = {}
for f in glob.glob(f"{D}/parts/*exp_seq*"):
    with gzip.open(f, "rt", errors="replace") as fh:
        for ln in fh:
            c = ln.rstrip("\n").split("\t")
            if len(c) < 9 or c[0] not in want:
                continue
            g = e2s.get(c[7].split(".")[0])
            if not g:
                continue
            try:
                v = float(c[8])
            except ValueError:
                continue
            a = acc.setdefault(g, {}).setdefault(c[0], [0.0, 0])
            a[0] += v; a[1] += 1

ex = pd.DataFrame({g: {d: t[0] / t[1] for d, t in dd.items()} for g, dd in acc.items()}).T
ex = ex.sort_index()
ex.index.name = "gene"
ex.to_csv(f"{D}/expr_symbol.tsv", sep="\t")
print(f"PACA_AU: {ex.shape[0]} genes x {ex.shape[1]}/{len(cl)} donors matched to preserved clinical")
