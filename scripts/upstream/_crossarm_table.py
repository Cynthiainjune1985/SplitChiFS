"""ONE TABLE PER CANCER — every panel, every arm in Rep/.

Each table carries the FULL competitor set for that cancer: the deployed `ours-*`, the
pathway-4split panel, ALL SIX feature-selection methods (LASSO-Cox, Univariate-Cox,
Random-Forest, RFE, FBED, SES) and ALL published signatures — on identical columns:

    panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enriched | frac_dep

The arms were written at different times and their outputs use three different layouts, so this
reads whichever exists per arm:
  * LONG   benchmark:  panel,kind,cohort,...,C,AUC*,HR_perSD,p        (one row per panel x cohort)
  * WIDE   benchmark:  panel,n_genes,C_<cohort>,AUC*_<cohort>,HR_<cohort>,p_<cohort>
  * MERGED  *_pathway_vs_methods.tsv (already joins frac_dep + kegg_support + methods)
plus, where present, *depmap*.tsv (frac_dep_pan), *pathway*.tsv (n_enriched, biological_support)
and *_pathway4split_ranking.tsv for the pathway panel row.

"External" = every cohort except the held-out TCGA fold (unseen / UNSEEN / TCGA-unseen / TCGA_unseen).

Outputs: pathway4split_crossarm.tsv (tidy, all arms) and markdown to stdout.
Env: python
"""
import os, glob, re, json, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")

D = os.path.dirname(os.path.abspath(__file__))
SKIP_DIRS = {"MSrep", "BIRC5_CEP55", "TARGET_ALL_P2"}
UNSEEN = {"unseen", "UNSEEN", "TCGA-unseen", "TCGA_unseen", "TCGA-UNSEEN", "tcga_unseen"}
FS_NAMES = {"LASSO-Cox", "Univariate-Cox", "Random-Forest", "RFE", "FBED", "SES"}
OUT = ["arm", "panel", "kind", "n", "meanC_ext", "meanAUC_ext", "meanHR_ext", "meanP_ext",
       "sig_ext", "biological_support", "n_enriched", "frac_dep_pan"]


def classify(panel, kind=None):
    p = str(panel)
    if p.startswith("pathway-4split") or p.lower().startswith("pathway4split"): return "pathway-4split"
    if p.startswith("ours") or p.lower() == "ours": return "deployed"
    # several arms suffix the panel size onto the method name ("LASSO-Cox-12", "RFE-20")
    base = re.sub(r"-\d+$", "", p)
    if p in FS_NAMES or base in FS_NAMES: return "FS-method"
    if base.lower() in ("naive", "random", "random-control"): return "null-control"
    if isinstance(kind, str) and kind.strip() and kind.strip().lower() not in ("nan",):
        k = kind.strip()
        if k in ("FS-method", "published", "deployed", "pathway-4split"): return k
    if p.lower().startswith("random-"): return "null-control"
    return "published"


def pick(paths):
    for p in paths:
        if os.path.exists(p): return p
    return None


def from_long(df):
    """panel,kind,cohort,...,C,AUC*,HR_perSD,p -> per-panel means over external cohorts."""
    auc = next((c for c in df.columns if c.startswith("AUC")), None)
    hr = next((c for c in df.columns if c.lower().startswith("hr")), None)
    # NB: in a LONG table "n" is the COHORT size, not the panel size -- only trust n_genes/genes
    ng = next((c for c in ("n_genes", "genes") if c in df.columns), None)
    e = df[~df.cohort.astype(str).isin(UNSEEN)]
    if not len(e): return None
    agg = {"meanC_ext": ("C", "mean")}
    if auc: agg["meanAUC_ext"] = (auc, "mean")
    if hr: agg["meanHR_ext"] = (hr, "mean")
    if "p" in df.columns:
        agg["nsig"] = ("p", lambda s: int((pd.to_numeric(s, errors="coerce") < 0.05).sum()))
        agg["meanP_ext"] = ("p", lambda s: float(pd.to_numeric(s, errors="coerce").mean()))
    keys = ["panel"] + (["kind"] if "kind" in df.columns else [])
    g = e.groupby(keys).agg(**agg).reset_index()
    g["ncoh"] = e.groupby(keys).size().values
    if ng: g = g.merge(e.groupby(keys)[ng].first().rename("n").reset_index(), on=keys, how="left")
    return g


def from_wide(df):
    """panel,n_genes,C_<cohort>,AUC*_<cohort>,HR_<cohort>,p_<cohort> -> means over external cohorts."""
    if "C_external" in df.columns:          # already averaged over that arm's externals
        g = pd.DataFrame({"panel": df["panel"],
                          "meanC_ext": pd.to_numeric(df["C_external"], errors="coerce")})
        a = next((c for c in ("AUC24_ext", "AUC36_ext", "AUC60_ext", "AUC12_ext", "AUC_ext")
                  if c in df.columns), None)
        if a: g["meanAUC_ext"] = pd.to_numeric(df[a], errors="coerce")
        h = next((c for c in ("HR_external", "HR_ext", "HR_perSD_ext") if c in df.columns), None)
        if h: g["meanHR_ext"] = pd.to_numeric(df[h], errors="coerce")
        if "p_external" in df.columns:
            pe = pd.to_numeric(df["p_external"], errors="coerce")
            g["nsig"] = (pe < 0.05).astype(int); g["meanP_ext"] = pe
        g["ncoh"] = 1          # the source pooled its externals; sig is x/1 on the pooled fit
        for c in ("n_genes", "n"):
            if c in df.columns: g["n"] = pd.to_numeric(df[c], errors="coerce"); break
        if "kind" in df.columns: g["kind"] = df["kind"].values
        return g
    cs = [c for c in df.columns if c.startswith("C_")]
    coh = [c[2:] for c in cs if c[2:] not in UNSEEN and c[2:].lower() not in ("external", "ext")]
    if not coh: return None
    def mean_of(prefix_opts, c):
        for pre in prefix_opts:
            col = f"{pre}_{c}"
            if col in df.columns: return pd.to_numeric(df[col], errors="coerce")
        return None
    Cm = pd.concat([pd.to_numeric(df[f"C_{c}"], errors="coerce") for c in coh], axis=1).mean(axis=1)
    aucs = [x for x in (mean_of(["AUC24", "AUC36", "AUC60", "AUC12", "AUC18", "AUC"], c) for c in coh) if x is not None]
    hrs = [x for x in (mean_of(["HR", "HR_perSD"], c) for c in coh) if x is not None]
    ps = [x for x in (mean_of(["p"], c) for c in coh) if x is not None]
    g = pd.DataFrame({"panel": df["panel"], "meanC_ext": Cm})
    if aucs: g["meanAUC_ext"] = pd.concat(aucs, axis=1).mean(axis=1)
    if hrs: g["meanHR_ext"] = pd.concat(hrs, axis=1).mean(axis=1)
    if ps:
        P = pd.concat(ps, axis=1)
        g["nsig"] = (P < 0.05).sum(axis=1); g["meanP_ext"] = P.mean(axis=1)
    g["ncoh"] = len(coh)
    for c in ("n_genes", "n"):
        if c in df.columns: g["n"] = pd.to_numeric(df[c], errors="coerce"); break
    if "kind" in df.columns: g["kind"] = df["kind"].values
    return g


def load_arm(arm):
    p = f"{D}/{arm}"
    low = arm.lower()
    core = None

    # 1) merged pathway_vs_methods (HNSC / LIHC / PAAD) -- already wide with frac_dep + kegg_support
    m = pick(sorted(glob.glob(f"{p}/*pathway_vs_methods*.tsv")))
    if m is not None:
        df = pd.read_csv(m, sep="\t")
        core = from_wide(df)
        if core is not None:
            if "frac_dep" in df.columns: core["frac_dep_pan"] = pd.to_numeric(df["frac_dep"], errors="coerce").values
            if "kegg_support" in df.columns: core["biological_support"] = pd.to_numeric(df["kegg_support"], errors="coerce").values

    # 2) a featsel/benchmark table
    if core is None:
        cand = ([f"{p}/{low}_featsel_benchmark.tsv", f"{p}/featsel_benchmark_full.tsv",
                 f"{p}/featsel_benchmark.tsv", f"{p}/{low}_benchmark.tsv"]
                + sorted(glob.glob(f"{p}/*featsel_benchmark*.tsv"))
                + sorted(glob.glob(f"{p}/*_benchmark.tsv")))
        b = pick(cand)
        if b:
            df = pd.read_csv(b, sep="\t")
            core = from_long(df) if "cohort" in df.columns else from_wide(df)

    if core is None: return None
    core = core.copy()

    # 3) frac_dep + n_enriched / support from the functional tables
    # merge EVERY depmap table in the folder -- one arm may split panels across several files
    # (e.g. LGG keeps FS/published rows in depmap_panels.tsv and the pathway rows in
    #  lgg_pathway4split_depmap.tsv); taking only the first silently drops the pathway panels.
    for dmf in dict.fromkeys([f"{p}/depmap_panels.tsv"]
                             + sorted(glob.glob(f"{p}/*depmap*.tsv"))):
        if not os.path.exists(dmf): continue
        dm = pd.read_csv(dmf, sep="\t")
        if "panel" not in dm.columns: continue
        if "n_genes" in dm.columns:
            core = core.merge(dm[["panel", "n_genes"]].drop_duplicates("panel"), on="panel", how="left")
            core["n"] = core["n"].fillna(core.pop("n_genes")) if "n" in core.columns else core.pop("n_genes")
        if "frac_dep_pan" in dm.columns:
            core = core.merge(dm[["panel", "frac_dep_pan"]].drop_duplicates("panel"), on="panel",
                              how="left", suffixes=("", "_dm"))
            if "frac_dep_pan_dm" in core.columns:
                core["frac_dep_pan"] = core["frac_dep_pan"].fillna(core.pop("frac_dep_pan_dm"))
    for pwf in dict.fromkeys([f"{p}/pathway_panels.tsv"]
                             + sorted(glob.glob(f"{p}/*pathway*.tsv"))):
        if not os.path.exists(pwf) or "enrichment" in os.path.basename(pwf): continue
        try: pw = pd.read_csv(pwf, sep="\t")
        except Exception: continue
        if "panel" not in pw.columns: continue
        keep = [c for c in ("panel", "n_enriched", "biological_support") if c in pw.columns]
        if len(keep) > 1:
            core = core.merge(pw[keep].drop_duplicates("panel"), on="panel", how="left",
                              suffixes=("", "_pw"))
            for c in ("n_enriched", "biological_support"):
                if f"{c}_pw" in core.columns:
                    core[c] = core[c].fillna(core.pop(f"{c}_pw")) if c in core.columns else core.pop(f"{c}_pw")

    # 3b) newly-computed functional metrics for arms that never had them (_compute_functional.py)
    fa = f"{D}/_functional_all.tsv"
    if os.path.exists(fa):
        F = pd.read_csv(fa, sep="\t")
        F = F[F.arm == arm][["panel", "frac_dep_pan", "n_enriched", "biological_support"]]
        if len(F):
            # arms spell the pathway panels differently ("pathway4split-10" vs "pathway-4split-10"),
            # so match on a normalised key rather than the literal name
            norm = lambda x: str(x).lower().replace("-", "").replace("_", "")
            F = F.assign(_k=F.panel.map(norm)).drop(columns="panel").drop_duplicates("_k")
            core["_k"] = core.panel.map(norm)
            core = core.merge(F, on="_k", how="left", suffixes=("", "_fx")).drop(columns="_k")
            for c in ("frac_dep_pan", "n_enriched", "biological_support"):
                if f"{c}_fx" in core.columns:
                    core[c] = core[c].fillna(core.pop(f"{c}_fx")) if c in core.columns else core.pop(f"{c}_fx")

    # 4) the pathway-4split row, from the arm's ranking table
    rk = pick(sorted(glob.glob(f"{p}/*pathway4split*ranking*.tsv")))
    if rk:
        R = pd.read_csv(rk, sep="\t")
        fd = next((c for c in R.columns if c.startswith("frac_dep_") and c != "frac_dep_pan"), None)
        sub = R[R.panel.astype(str).str.startswith("pathway-4split")]
        for _, r in sub.iterrows():
            row = {"panel": r["panel"], "kind": "pathway-4split", "n": r.get("n", np.nan),
                   "meanC_ext": r.get("meanC_ext", np.nan),
                   "meanAUC_ext": r.get("meanAUC_ext", np.nan),
                   "meanHR_ext": r.get("meanHR_ext", np.nan),
                   "biological_support": r.get("biological_support", np.nan),
                   "n_enriched": r.get("n_enriched", np.nan),
                   "frac_dep_pan": r.get("frac_dep_pan", np.nan)}
            pcols = [c for c in R.columns if c.startswith("p_")]
            if pcols:
                pv = pd.to_numeric(pd.Series([r[c] for c in pcols]), errors="coerce")
                if pv.notna().any(): row["meanP_ext"] = float(pv.mean())
            if "sig_ext" in R.columns and isinstance(r.get("sig_ext"), str):
                row["sig_ext"] = r["sig_ext"]
            core = core[core.panel != r["panel"]]
            core = pd.concat([core, pd.DataFrame([row])], ignore_index=True)
    # pre-summarised pathway tables (MESO: pathway_full_summary.tsv) -- carries mean_external_C,
    # frac_dep and kegg_*_support for the pathway panels but no AUC/HR/p.
    for pf in sorted(glob.glob(f"{p}/pathway_full_summary.tsv")):
        PF = pd.read_csv(pf, sep="\t")
        if "panel" not in PF.columns: continue
        # ⚠ NCARD is access-restricted (see MESO/INTERNAL_NCARD_NOTICE.txt) and must NOT appear in
        # anything publication-facing. pathway_full_summary.tsv's mean_external_C INCLUDES it, so
        # recompute the mean from the publication-safe external cohorts only.
        SAFE = [c for c in ("Blum", "NCI2023") if c in PF.columns]
        if SAFE:
            PF = PF.drop(columns=[c for c in PF.columns if c.upper() == "NCARD"], errors="ignore")
            PF["mean_external_C"] = PF[SAFE].mean(axis=1).round(3)
        cc = next((c for c in ("mean_external_C", "meanC_ext", "meanC") if c in PF.columns), None)
        if not cc: continue
        ks = next((c for c in PF.columns if c.startswith("kegg") and "support" in c), None)
        sub = PF[PF.panel.astype(str).str.lower().str.replace("-", "").str.startswith("pathway4split")]
        for _, r in sub.iterrows():
            nm = str(r["panel"])
            if nm in set(core.panel.astype(str)): continue
            core = pd.concat([core, pd.DataFrame([{
                "panel": nm, "kind": "pathway-4split",
                "n": r.get("n", np.nan),
                "meanC_ext": round(float(r[cc]), 3) if pd.notna(r[cc]) else np.nan,
                "biological_support": r.get(ks, np.nan) if ks else np.nan,
                "frac_dep_pan": r.get("frac_dep", np.nan)}])], ignore_index=True)

    # BRCA's pathway panel lives in its own metrics file
    cm = f"{p}/ccng2_metrics.tsv"
    if os.path.exists(cm):
        c = pd.read_csv(cm, sep="\t").iloc[0]
        core = core[~core.panel.astype(str).str.startswith("pathway-4split")]
        core = pd.concat([core, pd.DataFrame([dict(
            panel="pathway-4split-20", kind="pathway-4split", n=c["n"], meanC_ext=c["meanC_ext"],
            meanAUC_ext=c["meanAUC_ext"], meanHR_ext=c["meanHR_ext"], sig_ext=c["sig_ext"],
            biological_support=1.0, n_enriched=np.nan, frac_dep_pan=0.0)])], ignore_index=True)

    # newly-scored panels (_score_missing_panels.py) -- fills C/AUC/HR/sig for pathway panels
    # whose *_pathway4split_function.py only ever emitted DepMap/KEGG tables.
    scf = f"{D}/{arm}/{arm.lower()}_scored_panels.tsv"
    if os.path.exists(scf):
        S2 = pd.read_csv(scf, sep="\t")
        e2 = S2[S2.cohort != "held-out"]
        if len(e2):
            g2 = (e2.groupby("panel").agg(meanC_ext=("C", "mean"), meanAUC_ext=("AUC36", "mean"),
                  meanHR_ext=("HR_perSD", "mean"),
                  nsig=("p", lambda x: int((pd.to_numeric(x, errors="coerce") < 0.05).sum())),
                  ncoh=("C", "size"), n=("n_genes", "first")).reset_index())
            g2["sig_ext"] = g2.nsig.astype(str) + "/" + g2.ncoh.astype(str)
            for c in ("meanC_ext", "meanAUC_ext"): g2[c] = g2[c].round(3)
            g2["meanHR_ext"] = g2.meanHR_ext.round(2)
            def norm(x):
                t = str(x).lower().replace("-", "").replace("_", "")
                return "ours" if t.startswith("ours") else t
            g2 = g2.assign(_k=g2.panel.map(norm)).drop(columns=["panel", "nsig", "ncoh"]).drop_duplicates("_k")
            core["_k"] = core.panel.map(norm)
            missing = g2[~g2._k.isin(set(core._k))]
            if len(missing):
                add = missing.rename(columns={"_k": "panel"}).copy()
                add["panel"] = [str(x) for x in missing._k]
                # recover the printable name from the source file
                nm_of = {norm(x): x for x in S2.panel.unique()}
                add["panel"] = add.panel.map(lambda k: nm_of.get(k, k))
                add["kind"] = [classify(x) for x in add.panel]
                core = pd.concat([core, add.drop(columns=[c for c in ("sig_ext",) if c not in core.columns and c not in add.columns])],
                                 ignore_index=True)
                core["_k"] = core.panel.map(norm)
            core = core.merge(g2, on="_k", how="left", suffixes=("", "_sc")).drop(columns="_k")
            for c in ("meanC_ext", "meanAUC_ext", "meanHR_ext", "n"):
                if f"{c}_sc" in core.columns:
                    core[c] = core[c].fillna(core.pop(f"{c}_sc")) if c in core.columns else core.pop(f"{c}_sc")
            if "sig_ext_sc" in core.columns:
                cur = core["sig_ext"] if "sig_ext" in core.columns else pd.Series([np.nan]*len(core))
                core["sig_ext"] = cur.where(cur.notna() & (cur.astype(str) != "—") & (cur.astype(str) != "nan"),
                                            core.pop("sig_ext_sc"))

    # gene counts from a materialised gold-panel json (BRCA: CCP/Prolaris-31, Mammostrat-5,
    # MammaPrint-70 appear in the benchmark but not in depmap/pathway tables, so `n` was blank)
    for gj in sorted(glob.glob(f"{D}/{arm}/*gold_panels.json")):
        try: G = json.load(open(gj))
        except Exception: continue
        import re as _re
        _n = lambda x: _re.sub(r"[^a-z0-9]", "", str(x).lower())   # "CCP/Prolaris-31" -> ccpprolaris31
        nmap = {_n(k): len(v) for k, v in G.items()}
        key = core.panel.map(_n)
        core["n"] = core["n"].fillna(key.map(nmap))

    # re-apply the functional merge LAST: the pathway-4split rows are appended above, after the
    # first merge, so without this they keep NaN support/n_enriched/frac_dep.
    if os.path.exists(f"{D}/_functional_all.tsv"):
        F2 = pd.read_csv(f"{D}/_functional_all.tsv", sep="\t")
        F2 = F2[F2.arm == arm][["panel", "n", "frac_dep_pan", "n_enriched", "biological_support"]]
        if len(F2):
            def norm(x):
                t = str(x).lower().replace("-", "").replace("_", "")
                return "ours" if t.startswith("ours") else t   # ours-13 (used) == ours-27 (selected)
            F2 = F2.assign(_k=F2.panel.map(norm))
            # pathway rows: also key on gene count, since the label suffix (panel20) and the actual
            # panel size (13 genes) disagree in several arms
            pk = {int(r["n"]): r["_k"] for _, r in F2.iterrows()
                  if str(r["_k"]).startswith("pathway") and pd.notna(r["n"])}
            F2 = F2.drop(columns=["panel", "n"]).drop_duplicates("_k")
            core["_k"] = core.panel.map(norm)
            pmask = core._k.astype(str).str.startswith("pathway") & ~core._k.isin(set(F2._k))
            core.loc[pmask, "_k"] = core.loc[pmask].apply(
                lambda r: pk.get(int(r["n"]), r["_k"]) if pd.notna(r["n"]) else r["_k"], axis=1)
            core = core.merge(F2, on="_k", how="left", suffixes=("", "_f2")).drop(columns="_k")
            for c in ("frac_dep_pan", "n_enriched", "biological_support"):
                if f"{c}_f2" in core.columns:
                    core[c] = core[c].fillna(core.pop(f"{c}_f2")) if c in core.columns else core.pop(f"{c}_f2")

    # a pathway panel may exist and be functionally characterised while having NO valid external
    # score (ALL: only 1 of its 16 genes is present in the MP2PRT matrix). Append it anyway so the
    # arm shows the panel it actually has, with the prognostic columns honestly blank.
    fa2 = f"{D}/_functional_all.tsv"
    if os.path.exists(fa2):
        FA = pd.read_csv(fa2, sep="\t")
        FA = FA[(FA.arm == arm) & FA.panel.astype(str).str.lower().str.replace("-", "").str.startswith("pathway4split")]
        # only if the arm has NO pathway row at all -- otherwise the size-suffix variants
        # (pathway4split-13 vs -20, -5 vs -10) would each add a duplicate, metric-less row
        already = core.panel.astype(str).str.lower().str.replace("-", "").str.startswith("pathway4split").any()
        if already: FA = FA.iloc[0:0]
        have = set(core.panel.astype(str).str.lower().str.replace("-", "").str.replace("_", ""))
        for _, r in FA.iterrows():
            k = str(r["panel"]).lower().replace("-", "").replace("_", "")
            if k in have: continue
            core = pd.concat([core, pd.DataFrame([{
                "panel": r["panel"], "kind": "pathway-4split", "n": r.get("n", np.nan),
                "biological_support": r.get("biological_support", np.nan),
                "n_enriched": r.get("n_enriched", np.nan),
                "frac_dep_pan": r.get("frac_dep_pan", np.nan)}])], ignore_index=True)

    if "sig_ext" not in core.columns: core["sig_ext"] = np.nan
    if "nsig" in core.columns:
        need = core.sig_ext.isna()
        core.loc[need, "sig_ext"] = (core.loc[need, "nsig"].astype("Int64").astype(str)
                                     + "/" + core.loc[need, "ncoh"].astype("Int64").astype(str))
    core["sig_ext"] = core.sig_ext.fillna("—").replace("<NA>/<NA>", "—")
    core["kind"] = [classify(pn, kd) for pn, kd in zip(core.panel, core.get("kind", pd.Series([None] * len(core))))]
    core["arm"] = arm
    for c in OUT:
        if c not in core.columns: core[c] = np.nan
    return core[OUT]


arms = sorted([os.path.basename(x) for x in glob.glob(f"{D}/*") if os.path.isdir(x)])
arms = [a for a in arms if a not in SKIP_DIRS]
frames, missing = [], []
for a in arms:
    try:
        t = load_arm(a)
    except Exception as ex:
        t = None; print(f"  [error] {a}: {type(ex).__name__}: {ex}")
    if t is None or not len(t): missing.append(a); continue
    frames.append(t)

T = pd.concat(frames, ignore_index=True)
# gene counts for panels the per-arm tables never carried (BRCA CCP/Prolaris-31, Mammostrat-5,
# MammaPrint-70): take them from any materialised *_gold_panels.json
import re as _re
_n = lambda x: _re.sub(r"[^a-z0-9]", "", str(x).lower())
for gj in sorted(glob.glob(f"{D}/*/*gold_panels.json")):
    a = os.path.basename(os.path.dirname(gj))
    try: G = json.load(open(gj))
    except Exception: continue
    nmap = {_n(k): len(v) for k, v in G.items()}
    m = (T.arm == a) & T["n"].isna()
    T.loc[m, "n"] = T.loc[m, "panel"].map(_n).map(nmap)

one_gene = (T["n"] == 1) & T.n_enriched.isna()
T.loc[one_gene, "n_enriched"] = 0      # ORA undefined for n=1 -> zero enriched sets, not missing
T = T.drop_duplicates(["arm", "panel"]).sort_values(["arm", "meanC_ext"], ascending=[True, False])
T.to_csv(f"{D}/pathway4split_crossarm.tsv", sep="\t", index=False)


def f(v, d=3):
    if v is None or (isinstance(v, float) and np.isnan(v)): return "—"
    try: return f"{float(v):.{d}f}"
    except Exception: return str(v)


lines = []
for arm in sorted(T.arm.unique()):
    s = T[T.arm == arm]
    kc = s.kind.value_counts().to_dict()
    lines.append(f"\n### {arm} — {len(s)} panels "
                 f"({kc.get('published',0)} published, {kc.get('FS-method',0)} FS-method, "
                 f"{kc.get('deployed',0)} deployed, {kc.get('pathway-4split',0)} pathway-4split)\n")
    lines.append("| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |")
    lines.append("|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|")
    for _, r in s.iterrows():
        nm = f"**{r.panel}**" if r.kind in ("deployed", "pathway-4split") else r.panel
        n = "—" if pd.isna(r["n"]) else str(int(r["n"]))
        ne = "—" if pd.isna(r.n_enriched) else str(int(r.n_enriched))
        lines.append(f"| {nm} | {r.kind} | {n} | {f(r.meanC_ext)} | {f(r.meanAUC_ext)} | "
                     f"{f(r.meanHR_ext,2)} | {r.sig_ext} | {f(r.biological_support)} | {ne} | {f(r.frac_dep_pan)} |")
md = "\n".join(lines)
open(f"{D}/_crossarm_tables.md", "w").write(md)
print(md)
if missing:
    print(f"\nNO USABLE BENCHMARK TABLE (excluded): {', '.join(missing)}")
print(f"\n{len(T)} panels across {T.arm.nunique()} cancers -> pathway4split_crossarm.tsv, _crossarm_tables.md")
