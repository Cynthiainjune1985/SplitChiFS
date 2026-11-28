"""STEP 4 -- LASSO-Cox distillation of the candidate pool (TRAIN ONLY).

Port of redo_feature_selection/13gene_LASSO_distillation/02_select_validation_v3.py,
single-cohort:

  candidate pool = discovery FULL set (35)  U  bootstrap-stable genes (freq>=0.20)
                   -- the analog of "MESOMICS Full-48 U Bueno-stable-21".

  Features for selection = tertile (0/1/2) encoding, taken straight from
  blca_train_matrix.tsv (already train-derived).  LASSO-penalised Cox with a
  penalizer/l1_ratio sweep + 5-fold CV, all on the 256 TRAIN cases ONLY.
  The unseen 20% is never read here.  Active (non-zero) coefficients define the
  final panel handed to the CGB step.

Outputs:
  lasso_sweep.tsv, final_panel.tsv, candidate_pool.tsv
"""
import os, importlib.util, warnings
import numpy as np, pandas as pd
from sklearn.model_selection import KFold
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
warnings.filterwarnings("ignore")

DIR = os.path.dirname(os.path.abspath(__file__))
STABLE_FREQ = 0.20

# ---- candidate pool ----
spec = importlib.util.spec_from_file_location("sig", f"{DIR}/.signature_lists.py")
sig = importlib.util.module_from_spec(spec); spec.loader.exec_module(sig)
full_set = sig.FULL_SET
st = pd.read_csv(f"{DIR}/stability_table.tsv", sep="\t")
stable = st.loc[st["freq_full_union"] >= STABLE_FREQ, "gene"].astype(str).tolist()
pool = sorted(set(full_set) | set(stable))
overlap = sorted(set(full_set) & set(stable))
print(f"discovery FULL set: {len(full_set)}")
print(f"bootstrap-stable (freq>={STABLE_FREQ}): {len(stable)} -> {stable}")
print(f"candidate pool (union): {len(pool)}  (overlap={overlap})")

# ---- tertile features from train matrix (train-derived) ----
M = pd.read_csv(f"{DIR}/blca_train_matrix.tsv", sep="\t", index_col=0)
exp_cols = {c[4:]: c for c in M.columns if c.startswith("EXP_")}
pool_present = [g for g in pool if g in exp_cols]
missing = [g for g in pool if g not in exp_cols]
if missing: print(f"NOTE: {len(missing)} pool genes not in top-1000 train matrix (dropped): {missing}")

short = lambda g: "g_" + "".join(ch if ch.isalnum() else "_" for ch in g)
sn = {g: short(g) for g in pool_present}
df = pd.DataFrame({sn[g]: M[exp_cols[g]].astype(float).values for g in pool_present}, index=M.index)
# drop genes constant on train (uninformative for Cox)
const = [g for g in pool_present if df[sn[g]].nunique() < 2]
for g in const: df.drop(columns=[sn[g]], inplace=True)
genes = [g for g in pool_present if g not in const]
sn_all = [sn[g] for g in genes]
if const: print(f"dropped constant-on-train: {const}")
df["time"] = M["time"].values; df["event"] = M["event"].astype(int).values
print(f"LASSO design: n_train={len(df)}  n_candidate_genes={len(genes)}")

# ---- LASSO sweep + 5-fold CV (train only) ----
print("\n--- LASSO sweep ---")
sweeps = []
# NOTE: BRCA signal is weaker than meso/BLCA, so lifelines' elastic-net collapses
# all coefficients to exactly 0 at penalizer >= ~0.05. The grid is extended
# downward (0.001..0.05) so meaningful sparse panels are reachable; the original
# 0.1..8.0 range is kept on top. CV-C with n_active>=2 still picks the winner.
for pen in [0.001, 0.005, 0.01, 0.02, 0.03, 0.05, 0.1, 0.3, 0.5, 0.8, 1.0]:
    for l1 in [0.5, 0.7, 0.9, 0.95, 0.99]:
        try:
            m = CoxPHFitter(penalizer=pen, l1_ratio=l1).fit(df, duration_col="time", event_col="event")
        except Exception:
            sweeps.append(dict(penalizer=pen, l1_ratio=l1, n_active=np.nan, train_C=np.nan, cv_C=np.nan)); continue
        coefs = m.params_
        active = [c for c in sn_all if abs(coefs.get(c, 0)) > 1e-6]
        kf = KFold(n_splits=5, shuffle=True, random_state=42); cvs = []
        for tri, tei in kf.split(df):
            d_tr = df.iloc[tri]; d_te = df.iloc[tei]
            try:
                mc = CoxPHFitter(penalizer=pen, l1_ratio=l1).fit(d_tr, duration_col="time", event_col="event")
                r = mc.predict_partial_hazard(d_te).values
                cvs.append(concordance_index(d_te["time"].values, -r, d_te["event"].values))
            except Exception:
                cvs.append(np.nan)
        cv_C = float(np.nanmean(cvs)) if np.any(~np.isnan(cvs)) else np.nan
        sweeps.append(dict(penalizer=pen, l1_ratio=l1, n_active=len(active),
                           train_C=float(m.concordance_index_), cv_C=cv_C))
sw = pd.DataFrame(sweeps)
# pick best CV-C among configs that keep >=2 active genes (avoid empty panel)
sw_valid = sw[(sw.n_active >= 2) & sw.cv_C.notna()].sort_values("cv_C", ascending=False)
sw.sort_values("cv_C", ascending=False).to_csv(f"{DIR}/lasso_sweep.tsv", sep="\t", index=False)
print(sw_valid.head(12).to_string(index=False))
best = sw_valid.iloc[0]
pen_b, l1_b = float(best.penalizer), float(best.l1_ratio)
print(f"\nBest by CV-C (>=2 genes): pen={pen_b}, l1={l1_b}, n_active={int(best.n_active)}, "
      f"train_C={best.train_C:.3f}, CV_C={best.cv_C:.3f}")

# ---- final fit -> active panel ----
cph = CoxPHFitter(penalizer=pen_b, l1_ratio=l1_b).fit(df, duration_col="time", event_col="event")
coefs = cph.params_
short_to_gene = {sn[g]: g for g in genes}
active_short = [c for c in sn_all if abs(coefs.get(c, 0)) > 1e-6]
panel = [short_to_gene[c] for c in active_short]
print(f"\nFinal panel ({len(panel)} genes):")
for g, c in zip(panel, active_short):
    src = "discovery+stable" if (g in full_set and g in stable) else ("discovery" if g in full_set else "stable")
    print(f"  {g:<16} coef={coefs[c]:+.4f}  HR={np.exp(coefs[c]):.3f}  ({src})")

pd.DataFrame({"gene": pool, "in_discovery": [g in full_set for g in pool],
              "in_stable": [g in stable for g in pool]}).to_csv(f"{DIR}/candidate_pool.tsv", sep="\t", index=False)
pd.DataFrame([{"gene": g, "coef": float(coefs[sn[g]]), "HR": float(np.exp(coefs[sn[g]])),
               "source": ("discovery+stable" if (g in full_set and g in stable) else ("discovery" if g in full_set else "stable"))}
             for g in panel]).to_csv(f"{DIR}/final_panel.tsv", sep="\t", index=False)
print(f"\nsaved -> candidate_pool.tsv, lasso_sweep.tsv, final_panel.tsv")
