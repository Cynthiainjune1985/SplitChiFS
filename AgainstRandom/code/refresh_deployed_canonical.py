"""Refresh the NUMERIC columns of deployed_canonical.tsv from the regenerated scores.

    python AgainstRandom/code/refresh_deployed_canonical.py

WHICH PANEL each arm ships is an author decision and is NOT touched here: `panel`, `n_genes` and
`source` are left exactly as they are. Only `ext_C` and `p_vs_random` are recomputed, from
`scored_all.tsv` and `random_control.tsv` respectively.

WHY THIS EXISTS.  Seven scripts read this table -- the deployed-panel pinning in
`05_assemble_crossarm.py`, the size-matched null in `run_random_control.py`, the deployed arm's C in
`03_canonical_dissociation.py`, `deployed_vs_each_selector.py`, `export_panel_genes.py` and
`verify.py` -- and nothing wrote it. Its `ext_C` was a frozen literal, so after any change to the
scoring it silently disagreed with `scored_all.tsv`: DLBC read 0.6607 while the regenerated score was
0.6461, and the canonical dissociation was then comparing a stale deployed value against corrected
comparators. This step makes the table track the scores instead of drifting from them.

GATED, unlike scored_all.tsv: the below-chance cohort gate is applied here, because `ext_C` is a
reported number rather than the input the gate is derived from. Only KIRC/GSE29609 fails it.

Run it TWICE in a full rebuild -- once after run_ours_benchmark.py (fills ext_C, which
run_random_control.py then size-matches its draws to) and once after run_random_control.py (fills
p_vs_random). Each pass updates only what its input can supply, and it is idempotent.
"""
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOTA = os.path.dirname(HERE)
SRC = os.path.dirname(ROOTA)
sys.path.insert(0, f"{SRC}/scripts"); sys.path.insert(0, HERE)
from _cohort_loaders import is_internal

DC = f"{ROOTA}/output/deployed_canonical.tsv"
SA = f"{ROOTA}/output/scored_all.tsv"
RC = f"{ROOTA}/output/random_control.tsv"

if not os.path.exists(DC):
    sys.exit(f"[refresh] {DC} absent -- it is author-fixed and must be present")
T = pd.read_csv(DC, sep="\t")
before = T.copy()
changed = []

# ---- ext_C, from the gated external scores --------------------------------------------
if os.path.exists(SA):
    S = pd.read_csv(SA, sep="\t")
    S = S[[not is_internal(c, a) for a, c in zip(S.arm, S.cohort)]]
    med = S.groupby(["arm", "cohort"]).C.median()
    bad = {k for k, v in med.items() if v < 0.50}
    if bad:
        print(f"[refresh] cohort-quality gate excludes: {sorted(bad)}")
    S = S[~S.set_index(["arm", "cohort"]).index.isin(bad)]
    for i, r in T.iterrows():
        g = S[(S.arm == r.arm) & (S.panel.astype(str) == str(r.panel))]
        if not len(g):
            print(f"[refresh] {r.arm}: canonical panel {r.panel!r} not in scored_all.tsv -- "
                  f"ext_C left at {r.ext_C}")
            continue
        new = round(float(g.C.mean()), 4)
        if abs(new - float(r.ext_C)) > 5e-5:
            changed.append((r.arm, "ext_C", r.ext_C, new))
        T.loc[i, "ext_C"] = new
else:
    print(f"[refresh] {SA} absent -- ext_C not refreshed")

# ---- p_vs_random, from the size-matched null ------------------------------------------
if os.path.exists(RC):
    D = pd.read_csv(RC, sep="\t")
    key = {(a, str(p)): v for a, p, v in zip(D.arm, D.panel, D.p_vs_random)}
    for i, r in T.iterrows():
        v = key.get((r.arm, str(r.panel)))
        if v is None or pd.isna(v):
            print(f"[refresh] {r.arm}: no null row for {r.panel!r} -- "
                  f"p_vs_random left at {r.p_vs_random}")
            continue
        new = round(float(v), 4)
        if abs(new - float(r.p_vs_random)) > 5e-5:
            changed.append((r.arm, "p_vs_random", r.p_vs_random, new))
        T.loc[i, "p_vs_random"] = new
else:
    print(f"[refresh] {RC} absent -- p_vs_random not refreshed")

T.to_csv(DC, sep="\t", index=False)
if changed:
    print(f"[refresh] {len(changed)} value(s) updated:")
    for arm, col, old, new in changed:
        print(f"    {arm:<10} {col:<12} {old} -> {new}")
else:
    print("[refresh] no change -- the table already matches the regenerated scores")
beats = int((T.p_vs_random < 0.05).sum())
print(f"[refresh] {len(T)} arms | mean deployed ext C {T.ext_C.mean():.4f} | "
      f"beats its own null in {beats}/{len(T)} | median p {T.p_vs_random.median():.3f}")
print(f"[written] {DC}")
