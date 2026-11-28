"""Is the chi-square screen's edge over the log-rank screen a product of per-cancer landmark tuning?

    python compare_landmarks.py        (after run_arm.sh has run the chi2_lm<T> modes; see
                                        output/landmark_jobs.txt)

WHY.  The landmark (12-60 months) is set per cancer, and nothing in the package or the upstream
trees records a rule or a date for it (LANDMARK_PROVENANCE.md). If the values were chosen after
external results were seen, part of the chi-square screen's advantage over the log-rank screen
(which has no horizon to tune) would be that tuning. This cannot be settled from the record, so it
is tested directly: the chi-square chain is re-run with landmarks that could not have been tuned on
external data, and compared with both the shipped landmarks and the log-rank screen.

FOUR SCREENS PER CANCER, everything else identical:
  chi2 (chosen)   the per-cancer landmark the package ships
  chi2 (36 mo)    one landmark for every cancer: 36 months, the package's own AUC landmark
  chi2 (balanced) a training-only rule: of 12/24/36/48/60 months, the one whose poor/good split in
                  the TRAINING fold is most balanced (the check BLCA's prep script prints)
  logrank         no landmark (patch_screen.py)

Each panel is scored by the package protocol on the gated external cohorts; differences get the
same patient-level and two-level bootstrap as compare.py, with the same resample for every panel.

Outputs (output/): landmark_rules_external.tsv, landmark_rules_summary.tsv,
                   landmark_rules_headline.tsv
"""
import os
import sys
import pickle
import importlib.util
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
_s = importlib.util.spec_from_file_location("cmp", os.path.join(HERE, "compare.py"))
CMP = importlib.util.module_from_spec(_s); _s.loader.exec_module(CMP)
SP, BASE, OUT, PKG, norm = CMP.SP, CMP.BASE, CMP.OUT, CMP.PKG, CMP.norm
B, FS = CMP.B, CMP.FS
SEED = 20261004

PROV = pd.read_csv(f"{OUT}/landmark_provenance_balance.tsv", sep="\t").set_index("arm")
ARMS = CMP.ARMS


def mode_dir(arm, T):
    """work/<mode> directory whose chi-square panel used landmark T for this arm."""
    return "chi2" if int(PROV.loc[arm, "chosen"]) == int(T) else f"chi2_lm{int(T)}"


def variants(arm):
    return {"chi2 (chosen)": "chi2",
            "chi2 (36 mo)": mode_dir(arm, 36),
            "chi2 (balanced)": mode_dir(arm, PROV.loc[arm, "most_balanced"]),
            "logrank": "logrank"}


def _score(arm):
    extra = {}
    for lab, mode in variants(arm).items():
        g = CMP.panel_of(mode, arm)
        if g:
            extra[f"__{lab}__"] = g
    return arm, SP.score_arm(arm, extra_panels=extra, with_random=False)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=int(os.environ.get("NPROC", 10))) as ex:
        scored = dict(ex.map(_score, ARMS))

    X = pd.read_csv(f"{PKG}/output/pathway4split_crossarm.tsv", sep="\t")
    KIND = {(a, norm(p)): k for a, p, k in zip(X.arm, X.panel, X.kind)}
    BIO = pd.read_csv(f"{PKG}/AgainstRandom/output/biology_all_panels.tsv", sep="\t")
    BIOK = {(a, norm(p)) for a, p in zip(BIO.arm, BIO.panel)}
    LABS = list(variants(ARMS[0]))
    rng = np.random.default_rng(SEED)
    erow, REP, HEAD = [], {}, []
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
            Cw = CMP.weighted_c(co["time"], co["event"], risks, W)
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
        v = variants(arm)
        row = dict(arm=arm, landmark_chosen=int(PROV.loc[arm, "chosen"]),
                   landmark_balanced=int(PROV.loc[arm, "most_balanced"]))
        for lab in LABS:
            key = f"__{lab}__"
            row[f"extC {lab}"] = G[key][0] if key in G else np.nan
            row[f"n_genes {lab}"] = len(CMP.panel_of(v[lab], arm))
            if key in G:
                REP.setdefault(lab, {})[arm] = G[key]
        erow.append(row)
        pub = [p for p in real if KIND.get((arm, norm(p))) == "published" and (arm, norm(p)) in BIOK and p in G]
        fsm = [p for p in real if (KIND.get((arm, norm(p))) == "FS-method"
                                   or (p.rsplit("-", 1)[0] if p.rsplit("-", 1)[-1].isdigit() else p) in FS)
               and (arm, norm(p)) in BIOK and p in G]
        for lab in LABS:
            key = f"__{lab}__"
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
    E.to_csv(f"{OUT}/landmark_rules_external.tsv", sep="\t", index=False)
    pd.set_option("display.width", 260, "display.max_columns", 30)
    print(E.round(4).to_string(index=False), flush=True)

    rb = np.random.default_rng(SEED + 1)
    rows = []
    for a_lab, b_lab in (("chi2 (chosen)", "logrank"), ("chi2 (36 mo)", "logrank"),
                         ("chi2 (balanced)", "logrank"), ("chi2 (chosen)", "chi2 (36 mo)"),
                         ("chi2 (chosen)", "chi2 (balanced)")):
        arms = sorted(set(REP[a_lab]) & set(REP[b_lab]))
        pt = np.array([REP[a_lab][a][0] - REP[b_lab][a][0] for a in arms])
        M = np.vstack([REP[a_lab][a][1] - REP[b_lab][a][1] for a in arms])
        ab = rb.integers(0, len(arms), size=(B, len(arms)))
        both = M[ab, np.arange(B)[:, None]].mean(1)
        rows.append(dict(comparison=f"{a_lab} - {b_lab}", n_arms=len(arms), mean_diff=pt.mean(),
                         ahead=f"{int((pt > 0).sum())}/{len(arms)}", tied=int((pt == 0).sum()),
                         wilcoxon_p=wilcoxon(pt).pvalue if np.any(pt != 0) else np.nan,
                         patient_lo=CMP.pct(M.mean(0), 2.5), patient_hi=CMP.pct(M.mean(0), 97.5),
                         patient_p=CMP.boot_p(M.mean(0)),
                         both_lo=CMP.pct(both, 2.5), both_hi=CMP.pct(both, 97.5), both_p=CMP.boot_p(both)))
    S = pd.DataFrame(rows)
    S.to_csv(f"{OUT}/landmark_rules_summary.tsv", sep="\t", index=False)
    print("\n" + S.round(4).to_string(index=False))

    H = pd.DataFrame(HEAD)
    hr = []
    for lab in LABS:
        g = H[H.panel == lab]
        for col, what in (("minus_published_mean", "minus mean published"),
                          ("minus_FS_mean", "minus mean of six selectors"),
                          ("minus_FS_best", "minus best selector")):
            d = g[col].dropna()
            hr.append(dict(screen=lab, comparison=what, n_arms=len(d), mean_ext_C=g.extC.mean(),
                           mean_diff=d.mean(), ahead=f"{int((d > 0).sum())}/{len(d)}",
                           wilcoxon_p=wilcoxon(d).pvalue))
    HH = pd.DataFrame(hr)
    HH.to_csv(f"{OUT}/landmark_rules_headline.tsv", sep="\t", index=False)
    H.to_csv(f"{OUT}/landmark_rules_headline_per_arm.tsv", sep="\t", index=False)
    print("\n" + HH.round(4).to_string(index=False))
