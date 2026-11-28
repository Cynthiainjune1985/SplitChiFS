"""STAR gene-count files -> gene_id x case log2? NO: raw TPM matrix in the manuscript's
format (gene_id, gene_name, gene_type, + one column per case), matching the
tpm_unstranded.tsv that 00_prep_split.py originally consumed."""
import json, os
import pandas as pd
B = os.path.dirname(os.path.abspath(__file__))
f2c = json.load(open(f"{B}/file2case.json"))
COLS = ["gene_id","gene_name","gene_type","unstranded","stranded_first","stranded_second",
        "tpm_unstranded","fpkm_unstranded","fpkm_uq_unstranded"]
cols, meta = {}, None
for uuid, case in f2c.items():
    d = os.path.join(B, "bundle", uuid)
    if not os.path.isdir(d): continue
    hits = [f for f in os.listdir(d) if "star_gene_counts" in f]
    if not hits: continue
    df = pd.read_csv(os.path.join(d, hits[0]), sep="\t", comment="#", header=0)
    df = df[~df["gene_id"].astype(str).str.startswith("N_")]
    if meta is None:
        meta = df[["gene_id","gene_name","gene_type"]].reset_index(drop=True)
    cols[case] = df["tpm_unstranded"].values
ex = pd.concat([meta, pd.DataFrame(cols)], axis=1)
ex.to_csv(f"{B}/tpm_unstranded.tsv", sep="\t", index=False)
print(f"assembled: {ex.shape[0]} genes x {len(cols)} cases")
