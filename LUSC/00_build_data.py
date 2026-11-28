"""STEP 00a (LUSC) -- build all inputs for the TCGA-LUSC arm from public sources.

The manuscript DOES report a LUSC arm (Table 1: null/weak, external C 0.572), but unlike Rep/LUAD
-- whose manuscript data survived -- LUSC's training matrix, split and cohort list did not. So this
is an INDEPENDENT REBUILD of that arm from public sources, using the same substitute source as
Rep/CESC and Rep/KIRC. It reproduces the manuscript's verdict, not its exact numbers.

  * TCGA-LUSC discovery matrix <- UCSC-Xena TCGA.LUSC.sampleMap/HiSeqV2 (log2(norm_count+1))
    + OS from the Xena `survival/LUSC_survival.txt` curated endpoint file (TCGA-CDR, Liu 2018)
    -> blca_log2tpm.tsv (gene_id, gene_name, <case cols>), blca_clinical.tsv (case, time, event)
    -> split_ids.tsv  (ONE stratified 80/20 split by death event, seed 42)

  * Three SQUAMOUS external cohorts (built from raw GEO series matrices in /tmp/geo):
      GSE30219 (SQC subset, n=61,  Affy GPL570)  -- same series Rep/LUAD used for its ADC subset
      GSE37745 (squamous subset,   Affy GPL570)  -- Botling/Micke NSCLC cohort
      GSE73403 (all 69 LSQC,       Agilent GPL6480) -- second platform family
    probe -> symbol via the GEO platform .annot tables; max-variance probe per gene.

NOTE this is a *build*, not a replication: Xena HiSeqV2 (20,530 well-annotated symbols) is a
different gene universe from the GDC STAR-Counts TPM (~60k features) the manuscript's other arms
discovered on. Panels here cannot carry the RNA-seq-specific non-coding/Ig transcripts that the
GDC arms could -- see Rep/CESC's README for why that matters.

Env: python
"""
import os, gzip, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
D = os.path.dirname(os.path.abspath(__file__)); GEO = "/tmp/geo"; SEED = 42

# ==================== TCGA-LUSC (Xena) ====================
print("== TCGA-LUSC from Xena ==")
ex = pd.read_csv(f"{D}/TCGA_LUSC_HiSeqV2.txt.gz", sep="\t", index_col=0)
ex = ex[~ex.index.duplicated(keep="first")]
ex = ex[[c for c in ex.columns if c.endswith("-01")]]              # primary tumours only
ex.columns = [c[:12] for c in ex.columns]                          # sample -> patient barcode
ex = ex.loc[:, ~pd.Index(ex.columns).duplicated(keep="first")]
print(f"  expression: {ex.shape[0]} genes x {ex.shape[1]} primary tumours")

sv = pd.read_csv(f"{D}/TCGA_LUSC_survival.tsv", sep="\t")
sv = sv[sv["xena_sample"].astype(str).str.endswith("-01")].copy()
sv["case"] = sv["_PATIENT"].astype(str)
sv = sv[sv["Redaction"].isna()] if "Redaction" in sv.columns else sv
clin = pd.DataFrame({"time": pd.to_numeric(sv["OS.time"], errors="coerce").values / 30.4375,
                     "event": pd.to_numeric(sv["OS"], errors="coerce").values}, index=sv["case"].values)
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

# ---- ONE stratified 80/20 split (by death event, seed 42) -- identical logic to LUAD 00 ----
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

# ==================== GEO squamous externals ====================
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

print("\n== GEO squamous externals ==")
GPL570 = annot_map(f"{GEO}/GPL570.annot.gz")
GPL6480 = annot_map(f"{GEO}/GPL6480.annot.gz")

def build_30219():
    """GSE30219 SQC subset -- 'status' ALIVE/DEAD, 'follow-up time' already in MONTHS."""
    df, ch, gsm = parse_matrix(f"{GEO}/GSE30219.txt.gz"); e = collapse(df, GPL570)
    st = cval(ch, gsm, "status"); fu = cval(ch, gsm, "follow-up time"); hist = cval(ch, gsm, "histology")
    keep = [g for g in gsm if (hist.get(g, "") or "").strip().upper() == "SQC"]
    ev = [1.0 if "dead" in (st[g] or "").lower() else (0.0 if st[g] else np.nan) for g in gsm]
    t = [sf(fu[g]) for g in gsm]
    return e, pd.DataFrame({"time": t, "event": ev}, index=gsm).loc[keep].dropna()

def build_37745():
    """GSE37745 squamous subset -- 'dead: yes/no', 'days to determined death status' in DAYS."""
    df, ch, gsm = parse_matrix(f"{GEO}/lusc_GSE37745.txt.gz"); e = collapse(df, GPL570)
    dead = cval(ch, gsm, "dead"); dd = cval(ch, gsm, "days to determined death status")
    hist = cval(ch, gsm, "histology")
    keep = [g for g in gsm if (hist.get(g, "") or "").strip().lower() == "squamous"]
    ev = [1.0 if (dead[g] or "").strip().lower() in ("yes", "1", "dead") else (0.0 if dead[g] else np.nan) for g in gsm]
    t = [sf(dd[g]) / 30.4375 for g in gsm]
    return e, pd.DataFrame({"time": t, "event": ev}, index=gsm).loc[keep].dropna()

def build_73403():
    """GSE73403 -- all 69 are LSQC. 'survival (year)' in YEARS, 'events (death = 1, alive = 0)'."""
    df, ch, gsm = parse_matrix(f"{GEO}/lusc_GSE73403.txt.gz"); e = collapse(df, GPL6480)
    surv = cval(ch, gsm, "survival (year)"); ev_ = cval(ch, gsm, "events")
    ev = [sf(ev_[g]) for g in gsm]
    t = [sf(surv[g]) * 12.0 for g in gsm]
    return e, pd.DataFrame({"time": t, "event": ev}, index=gsm).dropna()

for nm, b in [("GSE30219_SQC", build_30219), ("GSE37745_SQC", build_37745), ("GSE73403", build_73403)]:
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
