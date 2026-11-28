"""Compute the LUSC-style functional metrics (frac_dep, n_enriched, KEGG support) for the arms
that never had them.

Identical method to `LUSC/lusc_pathway4split_function.py`:
  * DepMap CRISPR: frac_dep = fraction of mapped panel genes with mean Chronos gene-effect < -0.5,
    computed pan-cancer and in that tumour's OncotreeLineage.
  * KEGG ORA: hypergeometric per pathway, BH-adjusted; n_enriched = pathways at q<0.10;
    biological_support = |panel ∩ (enriched ∪ cancer-pathway genes ∪ drivers)| / |panel|.

Panels come from each arm's existing *panels.json — the SAME gene sets already benchmarked, so the
new columns line up with the existing C/AUC/HR rows.

Two documented compromises:
  1. UNIVERSE. ORA needs a background gene space. Arms with a local expression matrix use their own
     (as LUSC does). BLCA, LAML and MESO have no matrix in their folder, so they fall back to the
     Xena HiSeqV2 universe (20,530 symbols, from LUSC). Flagged per-arm in the output as
     `universe_source`; ORA counts are NOT strictly comparable between the two groups.
  2. DRIVERS. Per-tumour driver sets below are curated from the TCGA marker papers / standard
     references. They are hand-entered, not machine-verified against a source file, and they feed
     `biological_support` (not n_enriched, which is pure ORA). Treat n_enriched as the harder number.

Output: <ARM>/<arm>_functional.tsv per arm, and a combined _functional_all.tsv
Env: python
"""
import os, json, glob, warnings
import numpy as np, pandas as pd
from scipy.stats import hypergeom
warnings.filterwarnings("ignore")

D = os.path.dirname(os.path.abspath(__file__))
DM = "/UPSTREAM/fs/depmap"
GMT = "/UPSTREAM/MS/biomarkerRep/DrugAnchored/pathway/kegg_hsa.gmt"

# generic cancer-pathway KEGG ids (same core set LUSC uses) + a tumour-specific id per arm
CORE_KEGG = ("hsa05200", "hsa05202", "hsa04010", "hsa04151", "hsa04115", "hsa04110",
             "hsa04310", "hsa04350", "hsa04520", "hsa04068", "hsa04210")

ARMS = {
  "ALL":        dict(lineage="Lymphoid", kegg=("hsa05202",),
                     drivers={"ETV6","RUNX1","PAX5","IKZF1","CDKN2A","CRLF2","JAK2","NRAS","KRAS",
                              "FLT3","TP53","CREBBP","NT5C2","EBF1","BTG1","ERG","TCF3","PBX1"}),
  "BLCA":       dict(lineage="Bladder/Urinary Tract", kegg=("hsa05219",),
                     drivers={"FGFR3","TP53","RB1","PIK3CA","KDM6A","ARID1A","KMT2D","STAG2",
                              "ERBB2","ERCC2","TSC1","CDKN2A","ELF3","CREBBP","EP300","NFE2L2"}),
  "LAML":       dict(lineage="Myeloid", kegg=("hsa05221",),
                     drivers={"FLT3","NPM1","DNMT3A","IDH1","IDH2","TET2","RUNX1","TP53","CEBPA",
                              "NRAS","KIT","WT1","ASXL1","SRSF2","U2AF1","SF3B1","PHF6","STAG2"}),
  "MESO":       dict(lineage="Pleura", kegg=(),
                     drivers={"BAP1","NF2","CDKN2A","TP53","SETD2","LATS2","LATS1","DDX3X","SETDB1"}),
  "LIHC":       dict(lineage="Liver", kegg=("hsa05225",),
                     drivers={"TP53","CTNNB1","AXIN1","ARID1A","ARID2","TERT","NFE2L2","KEAP1",
                              "RB1","CDKN2A","ALB","APOB","RPS6KA3"}),
  "PAAD":       dict(lineage="Pancreas", kegg=("hsa05212",),
                     drivers={"KRAS","TP53","SMAD4","CDKN2A","ARID1A","RNF43","TGFBR2","GNAS",
                              "ATM","KDM6A","MLL3","BRCA2"}),
  "LGG":        dict(lineage="CNS/Brain", kegg=("hsa05214",),
                     drivers={"IDH1","IDH2","TP53","ATRX","CIC","FUBP1","TERT","EGFR","PTEN","NF1",
                              "PIK3CA","PIK3R1","RB1","CDKN2A","NOTCH1","ARID1A","SETD2"}),
  "CESC":       dict(lineage="Cervix", kegg=("hsa05203",),
                     drivers={"PIK3CA","EP300","FBXW7","HLA-B","PTEN","NFE2L2","ARID1A","KRAS",
                              "TP53","STK11","MAPK1","ERBB3","CASP8","SHKBP1"}),
  "DLBC":       dict(lineage="Lymphoid", kegg=("hsa05202",),
                     drivers={"MYD88","CD79B","CARD11","EZH2","CREBBP","EP300","BCL2","BCL6","MYC",
                              "TP53","B2M","CD58","TNFAIP3","PRDM1","KMT2D","SOCS1","STAT6"}),
  "KIRC":       dict(lineage="Kidney", kegg=("hsa05211",),
                     drivers={"VHL","PBRM1","SETD2","BAP1","KDM5C","MTOR","PTEN","TP53","TCEB1",
                              "TSC1","TSC2","ARID1A","NFE2L2","SMARCA4"}),
  "SKCM":       dict(lineage="Skin", kegg=("hsa05218",),
                     drivers={"BRAF","NRAS","NF1","TP53","CDKN2A","PTEN","RAC1","KIT","ARID2",
                              "PPP6C","IDH1","RB1","MAP2K1","TERT"}),
  "BRCA":       dict(lineage="Breast", kegg=("hsa05224",),
                     drivers={"PIK3CA","TP53","GATA3","CDH1","MAP3K1","MAP2K4","PTEN","RB1","AKT1",
                              "ERBB2","ESR1","NF1","ARID1A","KMT2C","FOXA1","RUNX1","CBFB"}),
  "TARGET_ALL": dict(lineage="Lymphoid", kegg=("hsa05202",),
                     drivers={"ETV6","RUNX1","PAX5","IKZF1","CDKN2A","CRLF2","JAK2","NRAS","KRAS",
                              "FLT3","TP53","CREBBP","NT5C2","EBF1","BTG1","ERG","TCF3","PBX1"}),
}

sets = {}
for ln in open(GMT):
    c = ln.rstrip("\n").split("\t"); sets[c[0]] = set(g for g in c[2:] if g and g != "NA")

def universe_for(arm):
    for f in (f"{D}/{arm}/blca_log2tpm.tsv", *sorted(glob.glob(f"{D}/{arm}/*log2tpm.tsv"))):
        if os.path.exists(f):
            col = pd.read_csv(f, sep="\t", nrows=0).columns
            gc = "gene_name" if "gene_name" in col else col[0]
            u = set(str(x) for x in pd.read_csv(f, sep="\t", usecols=[gc])[gc] if str(x) != "nan")
            if len(u) > 5000: return u, f"own ({os.path.basename(f)})"
    f = f"{D}/LUSC/blca_log2tpm.tsv"     # documented fallback background
    u = set(str(x) for x in pd.read_csv(f, sep="\t", usecols=["gene_name"]).gene_name if str(x) != "nan")
    return u, "fallback (Xena HiSeqV2 via LUSC)"

def panels_for(arm):
    out, src = {}, []
    for f in sorted(glob.glob(f"{D}/{arm}/*panels.json")):
        try:
            p = json.load(open(f))
            if isinstance(p, dict) and p:
                out.update({k: list(dict.fromkeys(v)) for k, v in p.items() if v})
                src.append(os.path.basename(f)); break
        except Exception: pass
    # the deployed panel, from final_panel.tsv in the arm or its discovery_*/ subfolder
    # (MESO's lives in Cancer/MESO -- handled by the explicit fallback below)
    for r in [f"{D}/{arm}"] + sorted(glob.glob(f"{D}/{arm}/discovery_*")) + [f"{D}/../Cancer/{arm}"]:
        fp = f"{r}/final_panel.tsv"
        if os.path.exists(fp):
            try: g = pd.read_csv(fp, sep="\t").iloc[:, 0].dropna().astype(str).tolist()
            except Exception: g = []
            if g and not any(k.startswith("ours") for k in out):
                out[f"ours-{len(g)}"] = list(dict.fromkeys(g)); src.append("final_panel.tsv")
            break
    # ALWAYS add the arm's pathway-4split panels -- several arms only ever ran ORA on the
    # 20-gene variant, so the 10-gene one had no n_enriched at all.
    for f in sorted(glob.glob(f"{D}/{arm}/*pathway4split*panel*.tsv")):
        try:
            g = pd.read_csv(f).iloc[:, 0].dropna().astype(str).tolist()
        except Exception:
            continue
        if not g: continue
        tag = "".join(ch for ch in os.path.basename(f).split("panel")[-1] if ch.isdigit()) or "20"
        out[f"pathway-4split-{tag}"] = list(dict.fromkeys(g))
        src.append(os.path.basename(f))
    return (out or None), (", ".join(src) if src else None)

hdr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", nrows=0); idx = hdr.columns[0]
col_of = {c.split(" (")[0]: c for c in hdr.columns[1:]}
mod = pd.read_csv(f"{DM}/Model.csv")
mid = [c for c in mod.columns if c in ("ModelID", "depmap_id")][0]
mod = mod.set_index(mid)

allrows = []
for arm, cfg in ARMS.items():
    PAN, pjs = panels_for(arm)
    if not PAN:
        print(f"  [skip] {arm}: no panels json"); continue
    universe, usrc = universe_for(arm)
    cancer_ids = tuple(CORE_KEGG) + tuple(cfg["kegg"])
    cancer_genes = set().union(*[gs for nm, gs in sets.items() if nm.split("_")[0] in cancer_ids]) & universe
    genes_all = sorted(set(g for v in PAN.values() for g in v))
    cols = [idx] + [col_of[g] for g in genes_all if g in col_of]
    cr = pd.read_csv(f"{DM}/CRISPRGeneEffect.csv", usecols=cols, index_col=idx)
    cr.columns = [c.split(" (")[0] for c in cr.columns]
    lin = mod.index[mod["OncotreeLineage"] == cfg["lineage"]]

    def ora(gl):
        G = set(gl) & universe; M_ = len(universe); N = len(G); rows = []
        for nm, gs in sets.items():
            s = gs & universe; k = len(G & s)
            if k < 2: continue
            rows.append((nm, hypergeom.sf(k - 1, M_, len(s), N), G & s))
        if not rows: return 0, set()
        rows.sort(key=lambda x: x[1]); mm = len(rows)
        q = np.minimum.accumulate([r[1] * mm / (i + 1) for i, r in enumerate(rows)][::-1])[::-1].clip(0, 1)
        enr = set(); n = 0
        for (nm, pv, ov), qq in zip(rows, q):
            if qq < 0.10: n += 1; enr |= ov
        return n, enr

    for name, gl in PAN.items():
        sub = [g for g in gl if g in cr.columns]
        pan_eff = cr[sub].mean(0).dropna() if sub else pd.Series(dtype=float)
        lin_eff = cr.reindex(lin)[sub].mean(0).dropna() if sub else pd.Series(dtype=float)
        n_enr, enr = ora(gl)
        sup = set(gl) & (enr | cancer_genes | cfg["drivers"])
        allrows.append(dict(arm=arm, panel=name, n=len(gl), mapped=len(pan_eff),
                            frac_dep_pan=round(float((pan_eff < -0.5).mean()), 3) if len(pan_eff) else np.nan,
                            frac_dep_lineage=round(float((lin_eff < -0.5).mean()), 3) if len(lin_eff) else np.nan,
                            mean_effect_pan=round(float(pan_eff.mean()), 3) if len(pan_eff) else np.nan,
                            n_enriched=n_enr,
                            n_drivers=len(set(gl) & cfg["drivers"]),
                            biological_support=round(len(sup) / max(1, len(gl)), 3),
                            lineage=cfg["lineage"], universe_source=usrc, panels_json=pjs))
    out = pd.DataFrame([r for r in allrows if r["arm"] == arm])
    out.to_csv(f"{D}/{arm}/{arm.lower()}_functional.tsv", sep="\t", index=False)
    print(f"  {arm:<12} {len(out):>2} panels | lineage={cfg['lineage']:<22} universe={usrc}")

A = pd.DataFrame(allrows)
A.to_csv(f"{D}/_functional_all.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(f"\n{len(A)} panels across {A.arm.nunique()} arms -> _functional_all.tsv")
print(A[["arm", "panel", "n", "mapped", "frac_dep_pan", "frac_dep_lineage", "n_enriched",
         "biological_support"]].to_string(index=False))
