"""Compare the log-rank-screened panels with the chi-square-screened ones, arm by arm.

    python compare.py            (after run_arm.sh has run both modes for every arm)

Three panels per arm:
  frozen    the canonical deployed panel the package reports (AgainstRandom/output/deployed_canonical.tsv)
  chi2      the deposited chain re-run here, unmodified (same machine and environment as logrank)
  logrank   the same chain with the screen in stages 02-03 replaced by a log-rank chi-square

The primary contrast is logrank vs chi2: identical code, data, seeds and environment, so the only
difference is how the screen treats time and censoring. frozen vs chi2 shows that the re-run is the
package's pipeline (it should reproduce wherever the deployed panel is the untuned pipeline output).

Performance is measured three ways:
  * held-out C -- the arm's own 20% TCGA fold, from stage 05 (internal, for reference)
  * external C -- every panel scored by the package's own protocol (CGB-on-rank, frozen on the TCGA
    train fold, mean over the arm's external cohorts after the median-C < 0.5 cohort gate), via
    ../../03_patient_level_ci/code/01_score_patients.py
  * a patient-level bootstrap of logrank - chi2 on external C (patients resampled within each
    cohort, the same resample for both panels), per arm and pan-cancer, plus the two-level interval
    that also resamples cancers

Then the paper's headline comparisons are re-run with the logrank panel standing in for the deployed
one, so the question "would any conclusion change?" is answered directly.

Outputs (output/): panels.tsv, external.tsv, summary.tsv, headline_with_logrank.tsv
"""
import os
import re
import sys
import glob
import pickle
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import torch
from scipy.stats import wilcoxon

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
OUT = f"{BASE}/output"
PKG = os.path.abspath(os.path.join(BASE, "..", ".."))
sys.path.insert(0, os.path.join(PKG, "reviewerpush", "03_patient_level_ci", "code"))
sys.path.insert(0, f"{PKG}/scripts")
import importlib.util                                                            # noqa: E402
_spec = importlib.util.spec_from_file_location(
    "score_patients", os.path.join(PKG, "reviewerpush", "03_patient_level_ci", "code", "01_score_patients.py"))
SP = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(SP)
from _arm_io import gene_col                                                     # noqa: E402

B = int(os.environ.get("B", 2000))
SEED = 20261003
DEV = "cuda" if torch.cuda.is_available() else "cpu"
FS = ["LASSO-Cox", "Univariate-Cox", "Random-Forest", "RFE", "FBED", "SES"]
norm = lambda s: (str(s).lower().replace("-", "").replace("_", "")
                  .replace(" ", "").replace("(", "").replace(")", ""))
DC = pd.read_csv(f"{PKG}/AgainstRandom/output/deployed_canonical.tsv", sep="\t")
ARMS = sorted(DC.arm)


def weighted_c(time, event, risks, W):
    """Exact Harrell C (lifelines tie rules) under multiplicity weights; see 03_patient_level_ci/02."""
    t = torch.as_tensor(time, dtype=torch.float64, device=DEV)
    e = torch.as_tensor(event, dtype=torch.float64, device=DEV)
    Wt = torch.as_tensor(W, dtype=torch.float64, device=DEV)
    earlier = (t.view(-1, 1) < t.view(1, -1)) | ((t.view(-1, 1) == t.view(1, -1)) & (e.view(1, -1) == 0))
    A = e.view(-1, 1) * earlier.double()
    den = (Wt * (A @ Wt)).sum(0)
    out = []
    for s in risks:
        s = torch.as_tensor(s, dtype=torch.float64, device=DEV)
        K = (s.view(-1, 1) > s.view(1, -1)).double() + 0.5 * (s.view(-1, 1) == s.view(1, -1)).double()
        out.append(((Wt * ((A * K) @ Wt)).sum(0) / den).cpu().numpy())
    return np.vstack(out)


def pct(x, q):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(np.percentile(x, q)) if len(x) else np.nan


def boot_p(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(min(1.0, max(2 * min((x <= 0).mean(), (x >= 0).mean()), 1 / len(x)))) if len(x) else np.nan


def screen_n(log):
    """(n patients the screen used, events) from a stage-02 log."""
    try:
        m = re.search(r"Landmark train: n=(\d+)\s+poor=(\d+)", open(log).read())
        return (int(m.group(1)), int(m.group(2))) if m else (np.nan, np.nan)
    except Exception:
        return (np.nan, np.nan)


def heldout_c(metrics):
    try:
        M = pd.read_csv(metrics, sep="\t")
        r = M[M.cohort.astype(str).str.startswith("UNSEEN")]
        return float(r.C.iloc[0]) if len(r) else np.nan
    except Exception:
        return np.nan


def panel_of(mode, arm):
    """The panel stage 04 wrote in work/<mode>/<arm>.

    Staging copies the arm's FROZEN final_panel.tsv into the work dir before anything runs, so the
    file exists from the start and only becomes this run's panel when stage 04 finishes. Reading it
    earlier silently returns the frozen panel -- which makes a re-run look like an exact reproduction
    and two different screens look identical. (An earlier version of this comparison did exactly
    that for DLBC, KIRC, LGG and SKCM.) So refuse unless stage 04 has logged its final save, which it
    prints only after writing final_panel.tsv."""
    w = f"{BASE}/work/{mode}/{arm}"
    f, lg = f"{w}/final_panel.tsv", f"{w}/04_lasso_distill.log"
    if not os.path.exists(f):
        return []
    lines = open(lg).read().strip().splitlines() if os.path.exists(lg) else []
    if not (lines and "final_panel.tsv" in lines[-1]):
        raise RuntimeError(f"{mode}/{arm}: stage 04 has not finished -- final_panel.tsv is still the "
                           f"staged frozen copy. Wait for run_arm.sh to complete.")
    return gene_col(f)


def frozen_genes(arm):
    name = DC[DC.arm == arm].panel.iloc[0]
    for k, (nm, g) in SP.panels_for(arm).items():
        if norm(nm) == norm(name):
            return name, g
    return name, []


def _score(arm):
    extra = {}
    for mode in ("chi2", "logrank"):
        g = panel_of(mode, arm)
        if g:
            extra[f"__{mode}__"] = g
    return arm, SP.score_arm(arm, extra_panels=extra, with_random=False)


if __name__ == "__main__":
    # ------------------------------------------------------------------ panels and internal C
    prow = []
    for arm in ARMS:
        fname, fg = frozen_genes(arm)
        cg, lg = panel_of("chi2", arm), panel_of("logrank", arm)
        J = lambda a, b: len(set(a) & set(b)) / len(set(a) | set(b)) if (a or b) else np.nan
        nc, ec = screen_n(f"{BASE}/work/chi2/{arm}/02_discovery.log")
        nl, el = screen_n(f"{BASE}/work/logrank/{arm}/02_discovery.log")
        prow.append(dict(arm=arm, frozen_panel=fname, source=DC[DC.arm == arm].source.iloc[0],
                         n_frozen=len(fg), n_chi2=len(cg), n_logrank=len(lg),
                         chi2_reproduces_frozen=(set(cg) == set(fg)) if cg and fg else False,
                         jaccard_chi2_frozen=J(cg, fg), jaccard_logrank_chi2=J(lg, cg),
                         shared_logrank_chi2=len(set(lg) & set(cg)),
                         screen_n_chi2=nc, screen_events_chi2=ec, screen_n_logrank=nl, screen_events_logrank=el,
                         heldout_C_chi2=heldout_c(f"{BASE}/work/chi2/{arm}/metrics.tsv"),
                         heldout_C_logrank=heldout_c(f"{BASE}/work/logrank/{arm}/metrics.tsv"),
                         chi2_genes=",".join(cg), logrank_genes=",".join(lg)))
    P = pd.DataFrame(prow)
    P.to_csv(f"{OUT}/panels.tsv", sep="\t", index=False)
    print(P[["arm", "source", "n_frozen", "n_chi2", "n_logrank", "chi2_reproduces_frozen",
             "jaccard_logrank_chi2", "screen_n_chi2", "screen_n_logrank",
             "heldout_C_chi2", "heldout_C_logrank"]].round(3).to_string(index=False), flush=True)

    # ------------------------------------------------------------------ external scoring
    with ProcessPoolExecutor(max_workers=int(os.environ.get("NPROC", 10))) as ex:
        scored = dict(ex.map(_score, ARMS))
    with open(f"{OUT}/scored_logrank_chi2.pkl", "wb") as fh:
        pickle.dump(scored, fh)

    X = pd.read_csv(f"{PKG}/output/pathway4split_crossarm.tsv", sep="\t")
    KIND = {(a, norm(p)): k for a, p, k in zip(X.arm, X.panel, X.kind)}
    BIO = pd.read_csv(f"{PKG}/AgainstRandom/output/biology_all_panels.tsv", sep="\t")
    BIOK = {(a, norm(p)) for a, p in zip(BIO.arm, BIO.panel)}
    rng = np.random.default_rng(SEED)
    erow, REPS, HEAD = [], {}, []
    for arm in ARMS:
        R = scored.get(arm)
        if not R:
            continue
        names = list(R["panels"])
        Cpt, Cb = {}, {}
        for cn, co in R["cohorts"].items():
            n = len(co["time"])
            idx = rng.integers(0, n, size=(B, n))
            W = np.bincount((np.arange(B)[:, None] * n + idx).ravel(), minlength=B * n).reshape(B, n)
            W = np.concatenate([np.ones((1, n)), W], 0).T.astype(float)
            risks = [R["panels"][p]["risk"][cn] for p in names]
            Cw = weighted_c(co["time"], co["event"], risks, W)
            for k, p in enumerate(names):
                if np.std(risks[k]) > 0:
                    Cpt[(p, cn)], Cb[(p, cn)] = Cw[k, 0], Cw[k, 1:]
        real = [p for p in names if not p.startswith("__")]
        med = pd.Series({k: v for k, v in Cpt.items() if k[0] in real}).groupby(level=1).median()
        bad = {c for c, v in med.items() if v < 0.5}
        coh = [c for c in R["cohorts"] if c not in bad]
        G = {}
        for p in names:
            cs = [c for c in coh if (p, c) in Cb]
            if cs:
                G[p] = (np.mean([Cpt[(p, c)] for c in cs]), np.mean([Cb[(p, c)] for c in cs], 0))
        fname = DC[DC.arm == arm].panel.iloc[0]
        dep = next((p for p in real if norm(p) == norm(fname)), None)
        row = dict(arm=arm, cohorts=len(coh), gated_out=",".join(sorted(bad)))
        for lab, key in (("frozen", dep), ("chi2", "__chi2__"), ("logrank", "__logrank__")):
            row[f"extC_{lab}"] = G[key][0] if key in G else np.nan
        if "__chi2__" in G and "__logrank__" in G:
            d = G["__logrank__"][1] - G["__chi2__"][1]
            REPS[arm] = d
            row.update(diff_logrank_minus_chi2=G["__logrank__"][0] - G["__chi2__"][0],
                       lo=pct(d, 2.5), hi=pct(d, 97.5), p_boot=boot_p(d))
        erow.append(row)
        # comparator classes, as in 03_patient_level_ci/02 (uniform gate, panels in biology table)
        pub =[p for p in real if (KIND.get((arm, norm(p))) == "published") and (arm, norm(p)) in BIOK and p in G]
        fsm = [p for p in real if (KIND.get((arm, norm(p))) == "FS-method"
                                   or (p.rsplit("-", 1)[0] if p.rsplit("-", 1)[-1].isdigit() else p) in FS)
               and (arm, norm(p)) in BIOK and p in G]
        for lab, key in (("deployed (frozen)", dep), ("chi2 re-run", "__chi2__"), ("logrank", "__logrank__")):
            if key not in G:
                continue
            h = dict(arm=arm, panel=lab, extC=G[key][0])
            if pub:
                h["minus_published_mean"] = G[key][0] - np.mean([G[p][0] for p in pub])
            if fsm:
                h["minus_FS_mean"] = G[key][0] - np.mean([G[p][0] for p in fsm])
                h["minus_FS_best"] = G[key][0] - max(G[p][0] for p in fsm)
            HEAD.append(h)
    E = pd.DataFrame(erow)
    E.to_csv(f"{OUT}/external.tsv", sep="\t", index=False)
    print("\n" + E.round(4).to_string(index=False), flush=True)

    # ------------------------------------------------------------------ pan-cancer
    arms = sorted(REPS)
    M = np.vstack([REPS[a] for a in arms])
    pt = E.set_index("arm").loc[arms, "diff_logrank_minus_chi2"].values
    rb = np.random.default_rng(SEED + 1)
    ab = rb.integers(0, len(arms), size=(B, len(arms)))
    both = M[ab, np.arange(B)[:, None]].mean(1)
    S = pd.DataFrame([dict(comparison="logrank - chi2, external C", n_arms=len(arms), mean_diff=pt.mean(),
                           logrank_ahead=f"{int((pt > 0).sum())}/{len(arms)}",
                           wilcoxon_p=wilcoxon(pt).pvalue,
                           between_lo=pct(pt[ab].mean(1), 2.5), between_hi=pct(pt[ab].mean(1), 97.5),
                           patient_lo=pct(M.mean(0), 2.5), patient_hi=pct(M.mean(0), 97.5),
                           patient_p=boot_p(M.mean(0)),
                           both_lo=pct(both, 2.5), both_hi=pct(both, 97.5), both_p=boot_p(both),
                           arms_ci_above0=int((E.set_index("arm").loc[arms, "lo"] > 0).sum()),
                           arms_ci_below0=int((E.set_index("arm").loc[arms, "hi"] < 0).sum()))])
    hd = P.dropna(subset=["heldout_C_chi2", "heldout_C_logrank"])
    if len(hd) >= 5:
        dh = hd.heldout_C_logrank - hd.heldout_C_chi2
        S = pd.concat([S, pd.DataFrame([dict(comparison="logrank - chi2, held-out TCGA C (internal)",
                                             n_arms=len(hd), mean_diff=dh.mean(),
                                             logrank_ahead=f"{int((dh > 0).sum())}/{len(hd)}",
                                             wilcoxon_p=wilcoxon(dh).pvalue if dh.abs().sum() else np.nan)])])
    S.to_csv(f"{OUT}/summary.tsv", sep="\t", index=False)
    print("\n" + S.round(4).to_string(index=False))

    H = pd.DataFrame(HEAD)
    hrows = []
    for lab in ("deployed (frozen)", "chi2 re-run", "logrank"):
        g = H[H.panel == lab]
        for col, what in (("minus_published_mean", "minus mean published"),
                          ("minus_FS_mean", "minus mean of six selectors"),
                          ("minus_FS_best", "minus best selector")):
            v = g[col].dropna()
            if len(v) >= 5:
                hrows.append(dict(panel=lab, comparison=what, n_arms=len(v), mean_ext_C=g.extC.mean(),
                                  mean_diff=v.mean(), ahead=f"{int((v > 0).sum())}/{len(v)}",
                                  wilcoxon_p=wilcoxon(v).pvalue))
    HH = pd.DataFrame(hrows)
    HH.to_csv(f"{OUT}/headline_with_logrank.tsv", sep="\t", index=False)
    H.to_csv(f"{OUT}/headline_with_logrank_per_arm.tsv", sep="\t", index=False)
    print("\n" + HH.round(4).to_string(index=False))
    print(f"\n[written] {OUT}/panels.tsv, external.tsv, summary.tsv, headline_with_logrank.tsv")
