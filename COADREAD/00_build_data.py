"""STEP 00a (COADREAD) -- build all inputs for the TCGA-COADREAD arm from public sources.

The manuscript reports a COADREAD arm (Table 1: null/weak, external C **0.463** -- the worst of
all seventeen tumour types), and its discussion singles colorectal out as instructive: "the
curated commercial signatures (Oncotype-colon, proliferation) did validate, but our data-driven
panel did not transfer". None of that arm's data survived, so this is an INDEPENDENT REBUILD
from public sources, using the same substitute source as Rep/CESC, Rep/KIRC and Rep/LUSC.

  * TCGA-COADREAD discovery matrix <- UCSC-Xena TCGA.COADREAD.sampleMap/HiSeqV2
    (log2(norm_count+1)) + OS from Xena `survival/COADREAD_survival.txt` (TCGA-CDR, Liu 2018)
    -> blca_log2tpm.tsv (gene_id, gene_name, <case cols>), blca_clinical.tsv (case, time, event)
    -> split_ids.tsv  (ONE stratified 80/20 split by death event, seed 42)

  * Two external colorectal cohorts with OVERALL SURVIVAL (built from raw GEO series matrices
    in /tmp/geo):
      GSE39582 (Marisa/CIT, Affy GPL570, 566 tumours) -- 'os.event' + 'os.delay (months)';
               the 19 'Non Tumoral' samples are dropped.
      GSE17536 (Smith/Moffitt, Affy GPL570, 177)      -- 'overall_event' + 'overall survival
               follow-up time' (months).
    probe -> symbol via the GEO GPL570 .annot table; max-variance probe per gene.

  * DELIBERATELY EXCLUDED: GSE14333 (n=290, GPL570). It carries only DFS_Time/DFS_Cens --
    disease-free, not overall survival -- so including it would mix endpoints. Same reasoning
    Rep/LUAD used to exclude GSE31210.

NOTE this is a *rebuild*, not a bit-copy: Xena HiSeqV2 (20,530 well-annotated symbols) is a
different gene universe from the GDC STAR-Counts TPM (~60k features) the manuscript discovered
on -- see Rep/CESC's README for how much that can move a result.

LIMITATION: both externals are Affymetrix GPL570, so this arm has no cross-platform check (LUSC
had Affy + Agilent). Any platform-specific artefact would be shared.

Env: python
"""
import os, gzip, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
D = os.path.dirname(os.path.abspath(__file__)); GEO = "/tmp/geo"; SEED = 42

# ==================== TCGA-COADREAD (Xena) ====================
print("== TCGA-COADREAD from Xena ==")
ex = pd.read_csv(f"{D}/TCGA_COADREAD_HiSeqV2.txt.gz", sep="\t", index_col=0)
ex = ex[~ex.index.duplicated(keep="first")]
ex = ex[[c for c in ex.columns if c.endswith("-01")]]              # primary tumours only
ex.columns = [c[:12] for c in ex.columns]                          # sample -> patient barcode
ex = ex.loc[:, ~pd.Index(ex.columns).duplicated(keep="first")]
print(f"  expression: {ex.shape[0]} genes x {ex.shape[1]} primary tumours")

sv = pd.read_csv(f"{D}/TCGA_COADREAD_survival.tsv", sep="\t")
scol = "xena_sample" if "xena_sample" in sv.columns else sv.columns[0]
sv = sv[sv[scol].astype(str).str.endswith("-01")].copy()
if "Redaction" in sv.columns: sv = sv[sv["Redaction"].isna()]
clin = pd.DataFrame({"time": pd.to_numeric(sv["OS.time"], errors="coerce").values / 30.4375,
                     "event": pd.to_numeric(sv["OS"], errors="coerce").values},
                    index=sv["_PATIENT"].astype(str).values)
clin = clin.dropna(); clin = clin[clin["time"] > 0]
clin["event"] = clin["event"].astype(int)
clin = clin[~clin.index.duplicated(keep="first")]

common = sorted(set(ex.columns) & set(clin.index))
ex = ex[common]; clin = clin.loc[common]
print(f"  cases with OS AND expression: n={len(common)}  events={int(clin.event.sum())}")

out = pd.DataFrame({"gene_id": ex.index, "gene_name": ex.index})   # Xena rows are already symbols
out = pd.concat([out.reset_index(drop=True), ex.reset_index(drop=True)], axis=1)
out.to_csv(f"{D}/blca_log2tpm.tsv", sep="\t", index=False)
clin.to_csv(f"{D}/blca_clinical.tsv", sep="\t", index_label="case_submitter_id")

# ---- ONE stratified 80/20 split (by death event, seed 42) ----
rng = np.random.default_rng(SEED)
idx = clin.index.to_numpy(); evv = clin["event"].to_numpy()
ipos = np.where(evv == 1)[0]; ineg = np.where(evv == 0)[0]
rng.shuffle(ipos); rng.shuffle(ineg)
ntp = int(0.8 * len(ipos)); ntn = int(0.8 * len(ineg))
tr = np.concatenate([ipos[:ntp], ineg[:ntn]]); te = np.concatenate([ipos[ntp:], ineg[ntn:]])
rng.shuffle(tr); rng.shuffle(te)
train_ids = [idx[i] for i in tr]; unseen_ids = [idx[i] for i in te]
assert set(train_ids).isdisjoint(unseen_ids)
print(f"  TRAIN  n={len(train_ids)}  deaths={int(clin.loc[train_ids,'event'].sum())}")
print(f"  UNSEEN n={len(unseen_ids)} deaths={int(clin.loc[unseen_ids,'event'].sum())}")
pd.DataFrame([{"case_submitter_id": s, "split": "train"} for s in train_ids] +
             [{"case_submitter_id": s, "split": "unseen"} for s in unseen_ids]
             ).to_csv(f"{D}/split_ids.tsv", sep="\t", index=False)
print("  saved -> blca_log2tpm.tsv, blca_clinical.tsv, split_ids.tsv")

# ==================== GEO colorectal externals ====================
def parse_matrix(p):
    gsm = None; ch = []; tab = []; intab = False
    for ln in gzip.open(p, "rt", errors="ignore"):
        if ln.startswith("!Sample_geo_accession"): gsm = [x.strip().strip('"') for x in ln.rstrip().split("\t")[1:]]
        elif ln.startswith("!Sample_characteristics_ch1"): ch.append([x.strip().strip('"') for x in ln.rstrip().split("\t")[1:]])
        elif ln.startswith("!series_matrix_table_begin"): intab = True; continue
        elif ln.startswith("!series_matrix_table_end"): intab = False; continue
        elif intab: tab.append(ln.rstrip("\n"))
    cols = [c.strip().strip('"') for c in tab[0].split("\t")]
    df = pd.DataFrame([r.split("\t") for r in tab[1:] if r and not r.startswith("!")], columns=cols).set_index(cols[0])
    df.index = [i.strip().strip('"') for i in df.index]
    return df.apply(pd.to_numeric, errors="coerce"), ch, gsm

def cval(ch, gsm, key):
    for row in ch:
        if row and any(v.lower().startswith(key.lower()) for v in row if v):
            return dict(zip(gsm, [v.split(":", 1)[1].strip() if ":" in v else "" for v in row]))
    return None

def annot_map(gz):
    rows = []; header = None; idi = syi = None
    for ln in gzip.open(gz, "rt", errors="ignore"):
        if header is None:
            if ln.startswith("ID\t"):
                header = ln.rstrip("\n").split("\t"); idi = header.index("ID"); syi = header.index("Gene symbol")
            continue
        if ln[0] in "!^#": continue
        p = ln.rstrip("\n").split("\t")
        if len(p) > syi: rows.append((p[idi], p[syi]))
    return {p: s for p, s in rows if s and s != "---"}

def collapse(df, p2s):
    df = df[df.index.isin(p2s)]
    sym = pd.Series([p2s[p] for p in df.index], index=df.index)
    order = df.var(axis=1).sort_values(ascending=False).index
    seen = set(); keep = []
    for p in order:
        if sym[p] not in seen: seen.add(sym[p]); keep.append(p)
    o = df.loc[keep].copy(); o.index = [sym[p] for p in keep]; o.index.name = "gene"; return o

def sf(x):
    try: return float(x)
    except Exception: return np.nan

print("\n== GEO colorectal externals ==")
GPL570 = annot_map(f"{GEO}/GPL570.annot.gz")

def build_39582():
    """GSE39582 -- 'os.event' 0/1, 'os.delay (months)' in MONTHS; drop the 19 Non Tumoral."""
    df, ch, gsm = parse_matrix(f"{GEO}/crc_GSE39582.txt.gz"); e = collapse(df, GPL570)
    ds = cval(ch, gsm, "dataset"); oe = cval(ch, gsm, "os.event"); od = cval(ch, gsm, "os.delay")
    keep = [g for g in gsm if (ds.get(g, "") or "").strip().lower() != "non tumoral"]
    ev = [sf(oe[g]) for g in gsm]; t = [sf(od[g]) for g in gsm]
    return e, pd.DataFrame({"time": t, "event": ev}, index=gsm).loc[keep].dropna()

def build_17536():
    """GSE17536 -- 'overall_event' death/no death, 'overall survival follow-up time' in MONTHS."""
    df, ch, gsm = parse_matrix(f"{GEO}/crc_GSE17536.txt.gz"); e = collapse(df, GPL570)
    oe = cval(ch, gsm, "overall_event"); ot = cval(ch, gsm, "overall survival follow-up time")
    ev = [1.0 if (oe[g] or "").strip().lower() == "death" else (0.0 if oe[g] else np.nan) for g in gsm]
    t = [sf(ot[g]) for g in gsm]
    return e, pd.DataFrame({"time": t, "event": ev}, index=gsm).dropna()

for nm, b in [("GSE39582", build_39582), ("GSE17536", build_17536)]:
    e, cl = b()
    cl = cl[cl.time > 0]
    common = [s for s in cl.index if s in e.columns]
    cl = cl.loc[common]; e = e[common]
    cl["event"] = cl["event"].astype(int)
    os.makedirs(f"{D}/external_data/{nm}", exist_ok=True)
    e.to_csv(f"{D}/external_data/{nm}/expr_symbol.tsv", sep="\t")
    cl.to_csv(f"{D}/external_data/{nm}/clinical_os.tsv", sep="\t", index_label="sample")
    print(f"  {nm}: genes={e.shape[0]} n={len(common)} events={int(cl.event.sum())} "
          f"median_fu={cl.time.median():.1f}mo")

print("\nDONE -> blca_log2tpm.tsv, blca_clinical.tsv, split_ids.tsv, external_data/*/")
