"""STEP 6 -- EXTERNAL validation of the frozen TCGA-BRCA model.

Applies the frozen 20-gene Componentwise GB model (model.pkl, trained on the
TCGA-BRCA 80% train) to two independent non-TCGA breast cohorts:

  METABRIC  (microarray, ~1900 pts)   tcga_brca/external/METABRIC
  SCAN-B    (RNA-seq,   ~3273 pts)     tcga_brca/external/SCAN_B_GSE96058

These cohorts played NO part in discovery/selection/training -> truly external.
Encoding = within-cohort quantile RANK [0,1] of expression (platform-invariant,
rank is monotone-invariant so microarray intensity vs RNA-seq log2 is fine).
Panel genes absent on a platform -> imputed to rank 0.5 (same as the original
flow's build_feats). KM split uses the FROZEN train-median cutoff.

Outputs: external_metrics.tsv, external_km.png
"""
import os, re, gzip, pickle, warnings
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")

DIR = os.path.dirname(os.path.abspath(__file__))
EXT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "external_data")

M = pickle.load(open(f"{DIR}/model.pkl", "rb"))
mdl, panel, CUT = M["model"], M["panel"], M["cut_value"]
print(f"frozen model: {len(panel)} genes, train-median cutoff={CUT:.4f}")

def rank_vec(v):
    v = np.asarray(v, float); out = np.full(len(v), 0.5); keep = ~np.isnan(v)
    if keep.sum() < 3: return out
    r = pd.Series(v[keep]).rank(method="average").values
    out[keep] = (r - 1.0) / (len(r) - 1.0) if len(r) > 1 else 0.5
    return out
def feats_from(expr_by_sym, samples):
    """rank-encode panel genes within this cohort; missing gene -> 0.5."""
    cols = {}; miss = []
    for g in panel:
        if g in expr_by_sym.index:
            cols[g] = pd.Series(rank_vec(pd.to_numeric(expr_by_sym.loc[g, samples], errors="coerce").astype(float).values), index=samples)
        else:
            miss.append(g); cols[g] = pd.Series(np.full(len(samples), 0.5), index=samples)
    return pd.DataFrame(cols)[panel], miss
def landmark_y(t, e, T):
    y = np.full(len(t), np.nan); y = np.where((e == 1) & (t <= T), 1, y); y = np.where(t > T, 0, y); return y
def auc_at(t, e, s, T):
    y = landmark_y(t, e, T); k = ~np.isnan(y); yy = y[k].astype(int)
    return roc_auc_score(yy, s[k]) if len(set(yy)) >= 2 else np.nan
def evaluate(name, expr_by_sym, clin):
    samples = [s for s in clin.index if s in expr_by_sym.columns]
    F, miss = feats_from(expr_by_sym, samples)
    s = mdl.predict(F.loc[samples, panel].values)
    tt = clin.loc[samples, "time"].values.astype(float); ee = clin.loc[samples, "event"].astype(int).values
    C = concordance_index(tt, -s, ee)
    sz = (s - s.mean()) / (s.std() if s.std() > 0 else 1.0)
    rc = CoxPHFitter().fit(pd.DataFrame({"s": sz, "time": tt, "event": ee}), "time", "event").summary.loc["s"]
    HRc, clo, chh, pc = (float(rc["exp(coef)"]), float(rc["exp(coef) lower 95%"]),
                         float(rc["exp(coef) upper 95%"]), float(rc["p"]))
    hi = (s >= CUT).astype(int)
    if hi.sum() and (1 - hi).sum():
        rb = CoxPHFitter().fit(pd.DataFrame({"hi": hi, "time": tt, "event": ee}), "time", "event").summary.loc["hi"]
        HRb, pb = float(rb["exp(coef)"]), float(rb["p"])
        kmp = logrank_test(tt[hi == 1], tt[hi == 0], ee[hi == 1], ee[hi == 0]).p_value
    else:
        HRb = pb = kmp = np.nan
    print(f"  {name:<10} n={len(samples)} ev={int(ee.sum())} miss={len(miss)}  C={C:.3f}  "
          f"HR/SD={HRc:.2f}[{clo:.2f},{chh:.2f}] p={pc:.2g}  HRb={HRb:.2f} p={pb:.2g}  "
          f"AUC60={auc_at(tt,ee,s,60):.3f}  KM_p={kmp:.2g}")
    return dict(cohort=name, n=len(samples), events=int(ee.sum()), missing_genes=len(miss),
                C=round(C, 3), HR_perSD=round(HRc, 2), HR_perSD_lo=round(clo, 2), HR_perSD_hi=round(chh, 2),
                HR_perSD_p=pc, HRb=round(HRb, 2), HRb_p=pb,
                AUC36=round(auc_at(tt, ee, s, 36), 3), AUC60=round(auc_at(tt, ee, s, 60), 3),
                AUC120=round(auc_at(tt, ee, s, 120), 3), KM_p=kmp), (name, s, tt, ee, hi)

# ================= METABRIC =================
mb_dir = f"{EXT}/METABRIC"
mb_cl = pd.read_csv(f"{mb_dir}/data_clinical_patient.txt", sep="\t", comment="#")
mb_cl = mb_cl[mb_cl["OS_STATUS"].notna() & (mb_cl["OS_STATUS"].astype(str).str.strip() != "")]
mb_cl["event"] = mb_cl["OS_STATUS"].astype(str).str.contains("DECEASED").astype(int)
mb_cl["time"] = pd.to_numeric(mb_cl["OS_MONTHS"], errors="coerce")
mb_cl = mb_cl.dropna(subset=["time"]); mb_cl = mb_cl[mb_cl["time"] > 0].set_index("PATIENT_ID")
mb_ex = pd.read_csv(f"{mb_dir}/data_mrna_illumina_microarray.txt", sep="\t")
mb_ex = mb_ex.drop(columns=["Entrez_Gene_Id"]).set_index("Hugo_Symbol")
mb_ex = mb_ex[~mb_ex.index.duplicated(keep="first")]
print(f"METABRIC: clinical {len(mb_cl)}, expr genes {mb_ex.shape[0]} x samples {mb_ex.shape[1]}")

# ================= SCAN-B =================
sb_dir = f"{EXT}/SCAN_B_GSE96058"
def parse_series(path):
    titles = None; days = None; ev = None
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                if vals and vals[0].lower().startswith("overall survival days"):
                    days = [v.split(":", 1)[1].strip() if ":" in v else "" for v in vals]
                elif vals and vals[0].lower().startswith("overall survival event"):
                    ev = [v.split(":", 1)[1].strip() if ":" in v else "" for v in vals]
    return pd.DataFrame({"title": titles, "days": days, "event": ev})
sb_meta = pd.concat([parse_series(f"{sb_dir}/GSE96058-GPL11154_series_matrix.txt.gz"),
                     parse_series(f"{sb_dir}/GSE96058-GPL18573_series_matrix.txt.gz")], ignore_index=True)
sb_meta["time"] = pd.to_numeric(sb_meta["days"], errors="coerce") / 30.4375
sb_meta["event"] = pd.to_numeric(sb_meta["event"], errors="coerce")
sb_meta = sb_meta.dropna(subset=["time", "event"]); sb_meta = sb_meta[sb_meta["time"] > 0]
sb_clin = sb_meta.drop_duplicates("title").set_index("title")[["time", "event"]]
# expression: rows=symbol, cols=F-labels; drop replicate cols
sb_ex = pd.read_csv(f"{sb_dir}/GSE96058_gene_expression.csv.gz", index_col=0)
sb_ex = sb_ex.loc[:, ~sb_ex.columns.str.contains("repl")]
sb_ex = sb_ex[~sb_ex.index.duplicated(keep="first")]
print(f"SCAN-B: clinical {len(sb_clin)}, expr genes {sb_ex.shape[0]} x samples {sb_ex.shape[1]}")

# ================= run =================
print("\nEXTERNAL VALIDATION (frozen TCGA-BRCA 20-gene CGB):")
rows = []; plots = []
r, p = evaluate("METABRIC", mb_ex, mb_cl); rows.append(r); plots.append(p)
r, p = evaluate("SCAN-B", sb_ex, sb_clin); rows.append(r); plots.append(p)
out = pd.DataFrame(rows); out.to_csv(f"{DIR}/external_metrics.tsv", sep="\t", index=False)

fig, axes = plt.subplots(1, 2, figsize=(12, 5.2))
for ax, (name, s, tt, ee, hi) in zip(axes, plots):
    C = concordance_index(tt, -s, ee)
    for grp, col, lab in [(hi == 1, "#cc2222", "high"), (hi == 0, "#4a6a99", "low")]:
        if grp.sum():
            KaplanMeierFitter().fit(tt[grp], ee[grp], label=f"{lab} (n={int(grp.sum())})").plot_survival_function(ax=ax, color=col, ci_show=True)
    rr = out[out.cohort == name].iloc[0]
    ax.set_title(f"{name}  n={len(tt)} ev={int(ee.sum())}\nC={C:.3f}  HR/SD={rr.HR_perSD:.2f} p={rr.HR_perSD_p:.2g}  KM p={rr.KM_p:.2g}", fontsize=10)
    ax.set_xlabel("Time (months)"); ax.set_ylabel("Survival"); ax.grid(alpha=0.3); ax.set_ylim(-0.02, 1.05)
plt.suptitle("TCGA-BRCA 20-gene CGB -- EXTERNAL validation (frozen model, train-median split)", fontsize=13, weight="bold", y=1.03)
plt.tight_layout(); plt.savefig(f"{DIR}/external_km.png", dpi=140, bbox_inches="tight", facecolor="white"); plt.close()

print("\n" + out.to_string(index=False))
print("\nsaved -> external_metrics.tsv, external_km.png")
