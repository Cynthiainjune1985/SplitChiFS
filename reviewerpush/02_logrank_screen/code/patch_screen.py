"""Rewrite an arm's discovery screen (steps 02 and 03) from a landmark chi-square to a
censoring-aware log-rank chi-square. Nothing else in the pipeline changes.

    python patch_screen.py <work_dir>

WHAT THE ORIGINAL SCREEN DOES.  `02_4split_discovery.py` and `03_bootstrap_stability.py`
binarise survival at a per-arm landmark (12-60 months): an event before the landmark is "poor",
follow-up past it is "good", and a patient censored BEFORE the landmark is dropped. Each
tertile-coded gene (1-way, 3 cells) and each gene pair (2-way, 9 cells) is then scored with a
Pearson chi-square of observed vs expected poor/good counts. Time-to-event and early censoring
are discarded at this step.

WHAT THIS REPLACES IT WITH.  The log-rank chi-square of the same cells:

    O_g = observed events in cell g
    E_g = expected events in cell g under no association
        = sum over members i of cell g of H(T_i)

where H is the pooled Nelson-Aalen cumulative hazard of the subset being screened, evaluated at
each patient's own exit time. This is the textbook identity E_g = sum_t d_t * n_g(t) / n(t),
rearranged so that it is a single matrix product with the cell-indicator matrix, which is exactly
the shape of the existing GPU code. The statistic is sum_g (O_g - E_g)^2 / E_g on df = 2 (1-way)
or df = 8 (2-way): the standard chi-square form of the log-rank test (Peto & Peto 1972), which is
conservative relative to the exact variance form.

Every patient in the training fold is used, including those censored before the landmark, and
the 4-quarter partition is stratified on the event indicator instead of the landmark class. The
tertile encoding, MAF filter, top-K per quarter, four-way intersection, soft p < 0.05 filter,
bootstrap count/seeds and the LASSO-Cox distillation are untouched.

The rewrite is a list of exact text substitutions, each asserted to match the expected number of
times. Steps 02 and 03 are byte-identical across all 19 arms apart from constants and file names,
so any drift in a script makes this fail loudly rather than run a half-patched screen.
"""
import os
import re
import sys

NA_HELPER = '''
def _na_at_own_time(t, e):
    """Pooled Nelson-Aalen cumulative hazard evaluated at each subject's own exit time."""
    t = np.asarray(t, float); e = np.asarray(e, float)
    ev = np.sort(t[e == 1])
    if len(ev) == 0:
        return np.zeros(len(t))
    ut, d = np.unique(ev, return_counts=True)
    ts = np.sort(t)
    n_at = len(t) - np.searchsorted(ts, ut, side="left")     # at risk: T_i >= u
    cum = np.cumsum(d / n_at)
    idx = np.searchsorted(ut, t, side="right") - 1            # last event time <= T_i
    return np.where(idx >= 0, cum[np.clip(idx, 0, None)], 0.0)
'''

LOGRANK_1WAY = '''def chi2_1way(Fm, y, t):
    """LOG-RANK chi-square, sum_g (O_g - E_g)^2 / E_g over the 3 tertile cells (df = 2)."""
    Nfeat, Nsam = Fm.shape
    F_t = torch.from_numpy(np.ascontiguousarray(Fm)).to(DEVICE).float()
    O_w = torch.from_numpy(np.asarray(y, np.float32)).to(DEVICE)
    E_w = torch.from_numpy(_na_at_own_time(t, y).astype(np.float32)).to(DEVICE)
    chi = torch.zeros(Nfeat, device=DEVICE); eps = 1e-12
    for k in range(3):
        Ik = (F_t == k).float()
        O = Ik @ O_w; E = Ik @ E_w
        chi += (O - E) ** 2 / (E + eps)
    return chi.cpu().numpy()
'''


def patch(src, kind):
    s = src
    # One substitution: exact text, expected count, and what it does.
    subs = []

    # -- 1-way statistic: replace the whole chi2_1way definition ----------------------------
    m = re.search(r"^def chi2_1way\(.*?\n(?=\S)", s, flags=re.S | re.M)
    assert m, "chi2_1way definition not found"
    s = s[:m.start()] + NA_HELPER.lstrip("\n") + "\n" + LOGRANK_1WAY + s[m.end():]

    # -- 2-way: build_M takes times and carries (events, expected) instead of (events, ones) --
    if kind == "02":
        subs += [
            ("def build_M(geno, ph):", "def build_M(geno, ph, t):", 1),
            ("yc = torch.from_numpy(ph.astype(np.float32)).to(DEVICE); yt = torch.ones(N_sam, device=DEVICE)",
             "yc = torch.from_numpy(ph.astype(np.float32)).to(DEVICE); "
             "yt = torch.from_numpy(_na_at_own_time(t, ph).astype(np.float32)).to(DEVICE)", 1),
        ]
    else:
        subs += [
            ("def build_M(geno, ph):", "def build_M(geno, ph, t):", 1),
            ("yc = torch.from_numpy(ph.astype(np.float32)).to(DEVICE); yt = torch.ones(N_sam, device=DEVICE)",
             "yc = torch.from_numpy(ph.astype(np.float32)).to(DEVICE); "
             "yt = torch.from_numpy(_na_at_own_time(t, ph).astype(np.float32)).to(DEVICE)", 1),
        ]
    # In topN_2way / all_pairs_*: Cc = O per cell, Ct (and so R = Cc + Cd) = E per cell.
    subs += [
        ("R = Cc + Cd; Ec = R * pcf; Et = R * (1 - pcf); eps = 1e-12",
         "E_ = Cc + Cd; eps = 1e-12", 2),
        ("chi = ((Cc - Ec) ** 2 / (Ec + eps) + (Cd - Et) ** 2 / (Et + eps)).sum(dim=1)",
         "chi = ((Cc - E_) ** 2 / (E_ + eps)).sum(dim=1)", 2),
    ]

    if kind == "02":
        subs += [
            # all train cases, outcome = event indicator, times carried alongside
            ("y_lm = landmark(clin.time.values, clin.event.values)",
             "y_lm = clin.event.values.astype(float)   # LOG-RANK: no landmark, every train case", 1),
            ("y_tr_lm = y_lm[mask].astype(int)",
             "y_tr_lm = y_lm[mask].astype(int); t_tr_lm = clin.time.values[mask].astype(float)", 1),
        ]
        for q in ("hA", "hB", "hC", "hD"):
            subs.append((f"chi2_1way(F_T[:, {q}].astype(np.int8), y_tr_lm[{q}])",
                         f"chi2_1way(F_T[:, {q}].astype(np.int8), y_tr_lm[{q}], t_tr_lm[{q}])", 1))
            subs.append((f"build_M(F_T[:, {q}].astype(np.int8), y_tr_lm[{q}])",
                         f"build_M(F_T[:, {q}].astype(np.int8), y_tr_lm[{q}], t_tr_lm[{q}])", 1))
        subs += [
            ("chi_full = chi2_1way(F_T.astype(np.int8), y_tr_lm)",
             "chi_full = chi2_1way(F_T.astype(np.int8), y_tr_lm, t_tr_lm)", 1),
            ("build_M(F_T.astype(np.int8), y_tr_lm)",
             "build_M(F_T.astype(np.int8), y_tr_lm, t_tr_lm)", 1),
        ]
    else:
        subs += [
            ("y = landmark_y(t_b, e_b); keep = ~np.isnan(y)",
             "y = e_b.astype(float); keep = np.ones(len(y), bool)   # LOG-RANK: no landmark", 1),
            ("y_lm = y[keep].astype(int); F_lm = feat_tr_full[boot_rows][keep]",
             "y_lm = y[keep].astype(int); F_lm = feat_tr_full[boot_rows][keep]; "
             "t_lm = t_b[keep].astype(float)", 1),
        ]
        for q in ("qA", "qB", "qC", "qD"):
            subs.append((f"chi2_1way(F_T[:, {q}], y_lm[{q}])",
                         f"chi2_1way(F_T[:, {q}], y_lm[{q}], t_lm[{q}])", 1))
            subs.append((f"build_M(F_T[:, {q}].astype(np.int8), y_lm[{q}])",
                         f"build_M(F_T[:, {q}].astype(np.int8), y_lm[{q}], t_lm[{q}])", 1))
        subs += [
            ("chi_full = chi2_1way(F_T, y_lm)", "chi_full = chi2_1way(F_T, y_lm, t_lm)", 1),
            ("build_M(F_T.astype(np.int8), y_lm)", "build_M(F_T.astype(np.int8), y_lm, t_lm)", 1),
        ]

    for old, new, n in subs:
        got = s.count(old)
        assert got == n, f"[{kind}] expected {n} x {old!r}, found {got}"
        s = s.replace(old, new)

    # Every call site must now pass times; none may still use the landmark outcome.
    tvar = "t_tr_lm" if kind == "02" else "t_lm"
    for ln in s.splitlines():
        if re.search(r"(?<!def )\b(chi2_1way|build_M)\(", ln) and not ln.lstrip().startswith("def "):
            assert tvar in ln, f"[{kind}] unpatched call site: {ln.strip()}"
    assert "landmark(clin.time" not in s and "landmark_y(t_b" not in s, f"[{kind}] landmark still used"
    return ("# >>> PATCHED by reviewerpush/02_logrank_screen/code/patch_screen.py: landmark "
            "chi-square -> log-rank chi-square (all train cases). <<<\n" + s)


def main(w):
    f2 = os.path.join(w, "02_4split_discovery.py")
    f3 = os.path.join(w, "03_bootstrap_stability.py")
    for f, kind in ((f2, "02"), (f3, "03")):
        src = open(f).read()
        if "PATCHED by reviewerpush" in src:
            continue
        open(f, "w").write(patch(src, kind))
    print(f"[patched] {w}: 02 + 03 -> log-rank screen")


if __name__ == "__main__":
    main(sys.argv[1])
