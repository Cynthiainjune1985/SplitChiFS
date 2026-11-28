#!/usr/bin/env python3
"""Landmark balance in each cancer's training fold, and the fixed-rule landmark re-runs.

    python code/landmark_provenance.py     # after `code/run_arm.sh chi2 <CANCER>` for every cancer

Writes, in output/:
  landmark_provenance_balance.tsv   one row per analysed cancer (Table 1, Figure 1, Additional file 1 S9;
                                    read by code/compare_landmarks.py)
  landmark_jobs.txt                 the chi-square re-runs with a landmark fixed by rule, for
                                    `xargs -n 2 code/run_arm.sh < output/landmark_jobs.txt`

Stage 02 (discovery/<CANCER>/*4split_discovery*.py) labels a training patient "poor" if the event
happened at or before the landmark, "good" if follow-up runs beyond it, and drops a patient censored
at or before it. The same rule is applied here to the stage-01 training matrix (time in months,
event) at 12, 18, 24, 36, 48 and 60 months. Columns:

  chosen            the LANDMARK of the cancer's stage-02 script
  pathway_lm        the LANDMARK of its pathway-seeded pipeline (*pathway4split_pipeline.py); - if none
  train_n, events   training patients, and events among them
  median_event_mo   median time of the events; median_fu_mo: median time of all training patients
  p/g@<L>           poor/good counts at L months
  most_balanced     the most balanced of 12/24/36/48/60 months, balance = min(poor, good) / max(poor, good)
  bal_chosen        balance at the chosen landmark; bal_best: balance at the most balanced one

landmark_jobs.txt asks for 36 months wherever the chosen landmark is not 36, and for the most
balanced landmark wherever it differs from both the chosen one and 36.

The training matrix is read from work/chi2/<CANCER>/ (written by run_arm.sh), else from the
package's work/<CANCER>/ or data/<CANCER>/.
"""
import argparse
import ast
import glob
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
SCREEN = os.path.dirname(HERE)                                   # reviewerpush/02_logrank_screen
ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--pkg", default=os.path.abspath(os.path.join(SCREEN, "..", "..")), help="package root")
ap.add_argument("--work", default=os.path.join(SCREEN, "work", "chi2"), help="run_arm.sh chi2 work root")
ap.add_argument("--out", default=os.path.join(SCREEN, "output"), help="output directory")
args = ap.parse_args()
PKG = args.pkg


def analysis_arms():
    """The 19 analysed cancers, as scripts/_arm_io.analysis_arms() defines them: the cancers in
    inputs/ less EXCLUDE_ARMS. The constant is read without importing the module, which needs the
    survival packages, so that this script runs with pandas and numpy alone."""
    src = open(os.path.join(PKG, "scripts", "_arm_io.py"), encoding="utf-8").read()
    for node in ast.parse(src).body:
        if isinstance(node, ast.Assign) and any(getattr(x, "id", None) == "EXCLUDE_ARMS" for x in node.targets):
            excluded = set(ast.literal_eval(node.value))
            base = os.path.join(PKG, "inputs")
            return sorted(d for d in os.listdir(base) if os.path.isdir(os.path.join(base, d)) and d not in excluded)
    sys.exit("ERROR: EXCLUDE_ARMS not found in scripts/_arm_io.py")


SHOWN = [12, 18, 24, 36, 48, 60]
CANDIDATES = [12, 24, 36, 48, 60]


def landmark_of(path, anywhere):
    """The numeric LANDMARK assignment in a script (at line start, or anywhere on a line)."""
    pat = re.compile((r"\bLANDMARK\s*=\s*" if anywhere else r"^\s*LANDMARK\s*=\s*") + r"([0-9]+(?:\.[0-9]+)?)")
    for line in open(path, encoding="utf-8"):
        m = pat.search(line)
        if m:
            return float(m.group(1))
    return None


def one(pattern, what):
    files = sorted(glob.glob(pattern))
    if len(files) > 1:
        sys.exit(f"ERROR: more than one {what}: {files}")
    return files[0] if files else None


def training_matrix(arm, stage02):
    m = re.search(r'read_csv\(f"\{DIR\}/([^"]+_train_matrix\.tsv)"', open(stage02, encoding="utf-8").read())
    if not m:
        sys.exit(f"ERROR: {arm}: cannot find the training-matrix name in {stage02}")
    for d in (os.path.join(args.work, arm), os.path.join(PKG, "work", arm), os.path.join(PKG, "data", arm)):
        p = os.path.join(d, m.group(1))
        if os.path.isfile(p):
            return p
    sys.exit(f"ERROR: {arm}: {m.group(1)} not found -- run code/run_arm.sh chi2 {arm} first")


def poor_good(t, e, L):
    return int(((e == 1) & (t <= L)).sum()), int((t > L).sum())


def balance(p, g):
    return min(p, g) / max(p, g) if max(p, g) else float("nan")


def fmt(v):
    return "-" if v is None else f"{v:g}"


rows, jobs = [], []
for arm in analysis_arms():
    stage02 = one(os.path.join(PKG, "discovery", arm, "*4split_discovery*.py"), f"{arm} stage-02 script")
    if stage02 is None:
        sys.exit(f"ERROR: {arm}: no stage-02 script under discovery/{arm}/")
    chosen = landmark_of(stage02, anywhere=False)
    pathway = one(os.path.join(PKG, "discovery", arm, "*pathway4split_pipeline.py"), f"{arm} pathway pipeline")
    pathway_lm = landmark_of(pathway, anywhere=True) if pathway else None

    M = pd.read_csv(training_matrix(arm, stage02), sep="\t", index_col=0)
    t = M["time"].to_numpy(float)
    e = M["event"].to_numpy(int)
    bal = {L: balance(*poor_good(t, e, L)) for L in CANDIDATES}
    best = max(CANDIDATES, key=lambda L: bal[L])                 # first of equals

    row = {"arm": arm, "chosen": fmt(chosen), "pathway_lm": fmt(pathway_lm),
           "train_n": len(t), "events": int(e.sum()),
           "median_event_mo": round(float(np.median(t[e == 1])), 1),
           "median_fu_mo": round(float(np.median(t)), 1)}
    row.update({f"p/g@{L}": "%d/%d" % poor_good(t, e, L) for L in SHOWN})
    row.update({"most_balanced": best,
                "bal_chosen": round(balance(*poor_good(t, e, chosen)), 2),
                "bal_best": round(bal[best], 2)})
    rows.append(row)
    if chosen != 36:
        jobs.append((36, arm))
    if best not in (chosen, 36):
        jobs.append((best, arm))

os.makedirs(args.out, exist_ok=True)
T = pd.DataFrame(rows)
T.to_csv(os.path.join(args.out, "landmark_provenance_balance.tsv"), sep="\t", index=False)
with open(os.path.join(args.out, "landmark_jobs.txt"), "w", encoding="utf-8", newline="\n") as fh:
    fh.writelines(f"chi2_lm{L} {arm}\n" for L, arm in sorted(jobs))
print(T.to_string(index=False))
print(f"\n[written] {args.out}/landmark_provenance_balance.tsv ({len(T)} cancers), "
      f"landmark_jobs.txt ({len(jobs)} runs)")
