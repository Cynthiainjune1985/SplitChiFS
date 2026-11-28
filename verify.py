#!/usr/bin/env python3
"""Check every number in RESULTS_SUMMARY.md against the files this package just regenerated.

This is the acceptance test for the replication package. It does not recompute anything: it reads
the target document, reads the regenerated outputs, and asserts they agree. Run it after
./run_all.sh (which calls it) or on its own.

Two kinds of check:
  * BLOCK  -- the document's table is the generated file verbatim; compared line for line.
  * VALUE  -- the document quotes a rounded number; recomputed from the generated table and
              compared at the precision the document uses.

Exit status is 0 only if every check passes.
Env: python
"""
import os
import re
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.abspath(__file__))
DOC = os.path.join(ROOT, "RESULTS_SUMMARY.md")

RESULTS = []


def record(name, ok, detail=""):
    RESULTS.append((name, ok, detail))
    print(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" -- {detail}" if detail else ""))


def doc_text():
    return open(DOC, encoding="utf-8").read()


def rows_after(text, anchor, stop=None):
    """Markdown table rows (leading '|') following `anchor`, up to `stop` or the end."""
    i = text.index(anchor)
    body = text[i:text.index(stop, i)] if stop else text[i:]
    return [ln.rstrip() for ln in body.split("\n") if ln.strip().startswith("|")]


def gen_rows(relpath):
    p = os.path.join(ROOT, relpath)
    if not os.path.exists(p):
        return None
    return [ln.rstrip() for ln in open(p, encoding="utf-8").read().split("\n")
            if ln.strip().startswith("|")]


def gen_table(relpath, anchor):
    """The FIRST contiguous markdown table following `anchor` in a generated file.

    `gen_rows` returns every '|' line in the file, which is right when the file is one table and
    wrong when it is a report containing several. canonical_dissociation.md holds two tables plus
    prose, so comparing it with gen_rows counted 20 rows against the document's 16.
    """
    p = os.path.join(ROOT, relpath)
    if not os.path.exists(p):
        return None
    lines = open(p, encoding="utf-8").read().split("\n")
    i = next((k for k, ln in enumerate(lines) if anchor in ln), None)
    if i is None:
        return None
    out = []
    for ln in lines[i:]:
        if ln.strip().startswith("|"):
            out.append(ln.rstrip())
        elif out:
            break
    return out


def check_table(name, anchor, relpath, gen_anchor, stop=None, skip_header=0):
    """Compare one markdown table in the document with one table in a generated file."""
    t = doc_text()
    if anchor not in t:
        return record(name, False, f"anchor not found in {os.path.basename(DOC)}")
    want = rows_after(t, anchor, stop)[skip_header:]
    got = gen_table(relpath, gen_anchor)
    if got is None:
        return record(name, False, f"{relpath} not generated -- run ./run_all.sh")
    got = got[skip_header:]
    if len(want) != len(got):
        return record(name, False, f"{len(want)} rows in doc vs {len(got)} in {relpath}")
    bad = [(w, g) for w, g in zip(want, got) if w.replace("−", "-") != g.replace("−", "-")]
    if bad:
        return record(name, False, f"{len(bad)}/{len(want)} rows differ; first:\n"
                                   f"        doc: {bad[0][0]}\n        gen: {bad[0][1]}")
    record(name, True, f"{len(want)} rows identical to {relpath}")


def check_block(name, anchor, relpath, stop=None, skip_header=0):
    """The document's table IS the generated file -- compare line for line."""
    t = doc_text()
    if anchor not in t:
        return record(name, False, f"anchor not found in {os.path.basename(DOC)}")
    want = rows_after(t, anchor, stop)[skip_header:]
    got = gen_rows(relpath)
    if got is None:
        return record(name, False, f"{relpath} not generated -- run ./run_all.sh")
    got = got[skip_header:]
    if len(want) != len(got):
        return record(name, False, f"{len(want)} rows in doc vs {len(got)} in {relpath}")
    bad = [(a, b) for a, b in zip(want, got) if a != b]
    if bad:
        a, b = bad[0]
        return record(name, False, f"{len(bad)}/{len(want)} rows differ; first:\n"
                                   f"        doc: {a}\n        gen: {b}")
    record(name, True, f"{len(want)} rows identical to {relpath}")


def check_values(name, pairs, tol=0.0):
    """pairs = [(label, doc_value, generated_value), ...]; compared as rounded floats."""
    bad = [f"{lab}: doc {d} vs generated {g}" for lab, d, g in pairs
           if not (abs(float(d) - float(g)) <= tol + 1e-12)]
    if bad:
        return record(name, False, f"{len(bad)}/{len(pairs)} disagree; first: {bad[0]}")
    record(name, True, f"{len(pairs)} values agree")


# ---------------------------------------------------------------- 0b. capacity check
check_block("capacity check (size artefact test)",
            "## Capacity check", "output/capacity_check.md",
            stop="## The dissociation on the canonical panel set")

# ---------------------------------------------------------------- 1. headline ranked table
check_block("headline ranked table (19 cancers x 2 rows)",
            "## Full ranked table", "output/ours_vs_pathway_rank.md",
            stop="## Ground-zero reproduction")

# ---------------------------------------------------------------- 2. per-cancer full tables
check_block("per-cancer benchmark tables (every panel)",
            "## ALL — 15 panels", "output/per_cancer_full_tables.md")

# ---------------------------------------------------------------- 3. by-kind means
CROSS = os.path.join(ROOT, "output", "pathway4split_crossarm.tsv")
if os.path.exists(CROSS):
    T = pd.read_csv(CROSS, sep="\t")
    P = T[T.kind.isin(["deployed", "published", "FS-method", "pathway-4split"])]
    g = P.groupby("kind")
    mean_c = g.meanC_ext.mean()
    fd = g.frac_dep_pan.mean()
    fdmed = g.frac_dep_pan.median()
    kegg = g.biological_support.mean()
    ne = g.n_enriched.mean()
    dep = P[P.kind == "deployed"]
    pw = P[P.kind == "pathway-4split"]

    # "The deployed panel is biologically hollow" + "where the biology actually is"
    # EXPECTATIONS REVISED 2026-08-12. The left-hand literals are the document's claims; they were
    # updated together with RESULTS_SUMMARY.md after the corrections below, and the previous value
    # is kept beside each one so the change is auditable rather than silent.
    #   * `TCGA-<ARM>` cohorts (MESO, DLBC, LAML) are no longer averaged in as external validation
    #   * MESO's `focus` panels are ours, not published -- they left the published class
    #   * the four author-frozen deployed panels are pinned, so SKCM/LAML report the panel they ship
    #   * CESC and SKCM recovered their six selectors, so the FS class gained 12 panels
    # The deployed class is 19 panels rather than 20 because one deployed row per arm is now pinned.
    check_values("by-kind means quoted in Biology assessment", [
        ("deployed frac_dep", 0.045, round(fd["deployed"], 3)),                 # was 0.017
        ("deployed frac_dep median", 0.0, round(fdmed["deployed"], 3)),
        ("deployed KEGG support", 0.245, round(kegg["deployed"], 3)),           # was 0.218
        ("deployed n_enr", 2.6, round(ne["deployed"], 1)),                      # was 2.8
        ("FS frac_dep", 0.017, round(fd["FS-method"], 3)),
        ("FS KEGG support", 0.196, round(kegg["FS-method"], 3)),
        ("FS n_enr", 1.9, round(ne["FS-method"], 1)),
        ("published frac_dep", 0.114, round(fd["published"], 3)),               # was 0.121
        ("published KEGG support", 0.474, round(kegg["published"], 3)),         # was 0.473
        ("published n_enr", 6.8, round(ne["published"], 1)),                    # was 6.7
        ("pathway mean ext C", 0.606, round(mean_c["pathway-4split"], 3)),
        ("pathway frac_dep", 0.148, round(fd["pathway-4split"], 3)),
        ("pathway KEGG support", 0.464, round(kegg["pathway-4split"], 3)),
        ("published mean ext C", 0.592, round(mean_c["published"], 3)),         # was 0.597
        ("deployed mean ext C", 0.634, round(mean_c["deployed"], 3)),           # was 0.638; DLBC cohort fix 2026-10-01: was 0.633
        ("FS mean ext C", 0.609, round(mean_c["FS-method"], 3)),                # was 0.624
        ("deployed panels with zero dependencies", 13, int((dep.frac_dep_pan == 0).sum())),  # was 15
        ("deployed panels scored", 19, int(dep.frac_dep_pan.notna().sum())),    # was 20
        ("pathway panels with frac_dep > 0", 16, int((pw.frac_dep_pan > 0).sum())),
        ("pathway panels scored", 24, int(pw.frac_dep_pan.notna().sum())),
    ])
else:
    record("by-kind means quoted in Biology assessment", False,
           "output/pathway4split_crossarm.tsv not generated")

# ---------------------------------------------------------------- 4. size-calibrated biology
BK = os.path.join(ROOT, "biology_calibrated", "output", "biology_by_kind.tsv")
if os.path.exists(BK):
    B = pd.read_csv(BK, sep="\t").set_index("kind")
    check_values("size-calibrated biology (20k size-matched nulls)", [
        ("pathway n", 22, B.loc["pathway", "n_panels"]),
        ("pathway KEGG support", 0.518, round(B.loc["pathway", "KEGG_support"], 3)),
        ("pathway frac_dep", 0.158, round(B.loc["pathway", "frac_dep"], 3)),
        ("pathway support p<0.05", 13, B.loc["pathway", "panels_support_p05"]),
        ("pathway dep p<0.05", 2, B.loc["pathway", "panels_dep_p05"]),
        ("published n", 52, B.loc["published", "n_panels"]),
        ("published KEGG support", 0.447, round(B.loc["published", "KEGG_support"], 3)),
        ("published frac_dep", 0.154, round(B.loc["published", "frac_dep"], 3)),
        ("deployed n", 31, B.loc["deployed", "n_panels"]),
        ("deployed KEGG support", 0.24, round(B.loc["deployed", "KEGG_support"], 3)),
        ("deployed frac_dep", 0.021, round(B.loc["deployed", "frac_dep"], 3)),
        ("FS-method n", 66, B.loc["FS-method", "n_panels"]),
        ("FS-method KEGG support", 0.196, round(B.loc["FS-method", "KEGG_support"], 3)),
        ("FS-method frac_dep", 0.013, round(B.loc["FS-method", "frac_dep"], 3)),
        ("Stouffer dep -- pathway", 1.0, B.loc["pathway", "stouffer_dep"]),
        ("Stouffer dep -- published", 1.0, B.loc["published", "stouffer_dep"]),
        ("Stouffer dep -- deployed", 1.0, B.loc["deployed", "stouffer_dep"]),
        ("Stouffer dep -- FS-method", 1.0, B.loc["FS-method", "stouffer_dep"]),
    ])
else:
    record("size-calibrated biology (20k size-matched nulls)", False,
           "biology_calibrated/output/biology_by_kind.tsv not generated")

# ---------------------------------------------------------------- 5. dissociation statistics
DS = os.path.join(ROOT, "dissociation", "output", "dissociation.tsv")
if os.path.exists(DS):
    D = pd.read_csv(DS, sep="\t").set_index("metric")
    # EXPECTATIONS REVISED 2026-08-12, same corrections as the by-kind block above. The two
    # arm-controlled slopes that used to read significantly NEGATIVE are now null, so the
    # document's sub-claim that "within a cancer, discrimination trades against dependency" is
    # withdrawn -- it rested on the leaked training cohorts and the mislabelled MESO panels. The
    # marginal Spearmans were ~0 before and still are, so the independence finding is unchanged.
    # n is 231-232 rather than 259-261 because the old figures came from a 21-arm cross-arm table.
    # REVISED AGAIN 2026-10-01: DLBC was scored on its own discovery cohort (GSE181063) instead of
    # TCGA-DLBC (see _cohort_loaders.is_discovery_cohort). Re-scoring DLBC moved these in the 3rd decimal;
    # every conclusion (no association, all mixed-model CIs spanning zero) is unchanged.
    check_values("accuracy<->biology dissociation (field-wide test)", [
        ("frac_dep n", 231, D.loc["frac_dep_pan", "n"]),                                  # was 259
        ("frac_dep Spearman", 0.059, round(D.loc["frac_dep_pan", "spearman"], 3)),         # was 0.052; DLBC cohort fix 2026-10-01: was 0.064
        ("frac_dep Spearman p", 0.38, round(D.loc["frac_dep_pan", "spearman_p"], 2)),      # was 0.40; DLBC cohort fix 2026-10-01: was 0.33
        ("frac_dep mixed slope", -0.065, round(D.loc["frac_dep_pan", "mixed_slope"], 3)),  # was -0.267; DLBC cohort fix 2026-10-01: was -0.056
        ("frac_dep mixed CI lo", -0.260, round(D.loc["frac_dep_pan", "mixed_lo"], 3)),     # was -0.466; DLBC cohort fix 2026-10-01: was -0.253
        ("frac_dep mixed CI hi", 0.130, round(D.loc["frac_dep_pan", "mixed_hi"], 3)),      # was -0.068; DLBC cohort fix 2026-10-01: was 0.141
        ("frac_dep within-arm r", -0.045, round(D.loc["frac_dep_pan", "within_r"], 3)),    # was -0.168; DLBC cohort fix 2026-10-01: was -0.038
        ("KEGG support n", 232, D.loc["biological_support", "n"]),                         # was 261
        ("KEGG support Spearman", 0.019, round(D.loc["biological_support", "spearman"], 3)),   # was -0.013; DLBC cohort fix 2026-10-01: was 0.020
        ("KEGG support mixed slope", -0.120, round(D.loc["biological_support", "mixed_slope"], 3)),  # was -0.232; DLBC cohort fix 2026-10-01: was -0.123
        ("KEGG support within-arm r", -0.076, round(D.loc["biological_support", "within_r"], 3)),    # was -0.133; DLBC cohort fix 2026-10-01: was -0.077
        ("n_enriched n", 232, D.loc["n_enriched", "n"]),                                   # was 261
        ("n_enriched Spearman", 0.026, round(D.loc["n_enriched", "spearman"], 3)),         # was -0.021; DLBC cohort fix 2026-10-01: was 0.019
        ("n_enriched mixed slope", 0.010, round(D.loc["n_enriched", "mixed_slope"], 3)),   # was 0.012; DLBC cohort fix 2026-10-01: was 0.007
        ("n_enriched within-arm r", 0.006, round(D.loc["n_enriched", "within_r"], 3)),     # was 0.007; DLBC cohort fix 2026-10-01: was 0.004
    ])
else:
    record("accuracy<->biology dissociation (field-wide test)", False,
           "dissociation/output/dissociation.tsv not generated")

# ---------------------------------------------------------------- 6. stability reproduction
SR = os.path.join(ROOT, "stability", "output", "stability_reproduction.tsv")
if os.path.exists(SR):
    S = pd.read_csv(SR, sep="\t")
    t = doc_text()
    want = {}
    for ln in rows_after(t, "## Ground-zero reproduction", "## Fair like-for-like"):
        c = [x.strip() for x in ln.strip("|").split("|")]
        if len(c) == 7 and re.fullmatch(r"[A-Z_]+", c[0]):
            want[c[0]] = (float(c[1]), float(c[2]), float(c[4]))
    pairs = []
    for _, r in S.iterrows():
        if r.cancer not in want:
            continue
        fz, rr, rival = want[r.cancer]
        pairs += [(f"{r.cancer} frozen Phi", fz, round(r.frozen_ours_phi, 3)),
                  (f"{r.cancer} re-run Phi", rr, round(r.rerun_ours_phi, 3)),
                  (f"{r.cancer} best rival Phi", rival, round(r.best_rival_phi, 3))]
    if len(want) != len(S):
        record("ground-zero stability reproduction", False,
               f"{len(want)} arms in doc vs {len(S)} in stability_reproduction.tsv")
    else:
        check_values("ground-zero stability reproduction (16 arms)", pairs)
else:
    record("ground-zero stability reproduction", False,
           "stability/output/stability_reproduction.tsv not generated")

# ---------------------------------------------------------------- 7. bootstrap CIs
BC = os.path.join(ROOT, "output", "bootstrap_ci.tsv")
if os.path.exists(BC):
    C = pd.read_csv(BC, sep="\t")
    dphi = C[C.metric == "dPhi"].delta
    dc = C[C.metric == "dC"].delta
    # "favours ours" follows 03_bootstrap_ci.py: strict > 0 for dPhi, but >= 0 for dC, where BLCA
    # is an exact tie (ours 0.61367 == best FS 0.61367). Counting dC strictly gives 6/15, not 7/15.
    check_values("arm-level bootstrap (dPhi / dC)", [
        ("dPhi mean", 0.302, round(dphi.mean(), 3)),
        ("dPhi arms favouring ours", 16, int((dphi > 0).sum())),
        ("dPhi n arms", 16, len(dphi)),
        # REVISED 2026-08-12: dC now +0.003 over 17 arms, ours ahead in 8. Two arms leave the
        # comparison because their canonical deployed panel changed (SKCM to the MS panel, LAML to
        # the herold branch), and DLBC/LAML/MESO no longer count their own TCGA cohort as external.
        # Re-run 2026-08-13 on the fully regenerated field: dC +0.008 over 19 arms, ahead in 10.
        # The 17-arm figure came from a run where two arms' canonical panels were mid-correction.
        ("dC mean", 0.008, round(dc.mean(), 3)),          # was -0.003, then 0.003
        ("dC arms favouring ours", 10, int((dc >= 0).sum())),  # was 7, then 8
        ("dC n arms", 19, len(dc)),                       # was 19, then 17
    ])
    # the CI bounds and p-values are quoted straight from the generated markdown
    md = os.path.join(ROOT, "output", "bootstrap_ci.md")
    if os.path.exists(md):
        # the prose document uses a typographic minus (U+2212) where the generated table uses "-"
        norm = lambda s: s.replace("−", "-")
        gen = [ln for ln in open(md, encoding="utf-8").read().split("\n")
               if ln.startswith("| **ΔΦ**") or ln.startswith("| **ΔC**")]
        doc = norm(doc_text())
        missing = [ln for ln in gen
                   if not all(norm(tok) in doc for tok in
                              [t.strip().strip("*") for t in ln.strip("|").split("|")[3:6]])]
        record("bootstrap CI bounds quoted in the document", not missing,
               "CI/mean text differs from output/bootstrap_ci.md" if missing
               else "mean and 95% CI for both deltas found verbatim")
else:
    record("arm-level bootstrap (dPhi / dC)", False, "output/bootstrap_ci.tsv not generated")

# ---------------------------------------------------------------- 8. fair like-for-like
# This is the ONE analysis in the package that is not bit-reproducible: the coxnet solver is
# non-deterministic, so re-running 04_aggregated_rivals.py moves individual Phi values. The check
# below therefore validates the FROZEN published result, which is what the document reports. If a
# re-run is present (output/aggregated_rivals.rerun.tsv), its divergence is reported as a NOTE.
def fair_summary(path):
    A = pd.read_csv(path, sep="\t")
    ours = A[A.selector.str.startswith("ours")].set_index("arm").phi
    best = A[~A.selector.str.startswith("ours")].groupby("arm").phi.max()
    lead = [a for a in ours.index if a in best.index and ours[a] > best[a]]
    return ours, best, lead, float((ours - best).dropna().median())


AR = os.path.join(ROOT, "output", "aggregated_rivals.tsv")
if os.path.exists(AR):
    ours, best, lead, med = fair_summary(AR)
    check_values("fair like-for-like (frozen published result)", [
        ("arms where ours leads", 4, len(lead)),
        ("median delta", -0.018, round(med, 3)),
        ("n arms", 16, len(ours)),
    ])
    RR = os.path.join(ROOT, "output", "aggregated_rivals.rerun.tsv")
    if os.path.exists(RR):
        o2, b2, lead2, med2 = fair_summary(RR)
        flip = sorted(set(lead) ^ set(lead2))
        j = pd.concat([pd.read_csv(AR, sep="\t").set_index(["arm", "selector"]).phi.rename("f"),
                       pd.read_csv(RR, sep="\t").set_index(["arm", "selector"]).phi.rename("r")],
                      axis=1).dropna()
        print(f"  [NOTE] independent re-run of 04_aggregated_rivals.py: ours leads {len(lead2)}/16 "
              f"(frozen {len(lead)}/16), median delta {med2:+.3f} (frozen {med:+.3f}), "
              f"max |delta phi| {(j.r - j.f).abs().max():.3f}"
              + (f"; verdict flips on {', '.join(flip)}" if flip else "; no arm's verdict changes"))
else:
    record("fair like-for-like (frozen published result)", False,
           "output/aggregated_rivals.tsv absent -- ships frozen; see run_all.sh")

# ---------------------------------------------------------------- 9. panel reproduction
# The document's claim: "83 exact + 7 Random-Forest non-determinism + 2 deployed panels that
# predate the deposited code (KIRC-deployed25, DLBC-16)". verification.tsv is written by
# scripts/03_verify.py after a ground-zero re-run; the shipped copy covers all 18 arms.
VF = os.path.join(ROOT, "output", "verification.tsv")
if os.path.exists(VF):
    V = pd.read_csv(VF, sep="\t")
    # A --ground-zero run over a subset of arms overwrites verification.tsv with just those arms.
    # That is a partial result, not a failed one: say so, and check the document's 18-arm claim
    # against the frozen full-run copy instead.
    if V.arm.nunique() < 18:
        part = V
        print(f"  [NOTE] output/verification.tsv covers a PARTIAL ground-zero run "
              f"({part.arm.nunique()} arm(s): {', '.join(sorted(part.arm.unique()))}) -- "
              f"{int((part.status == 'PASS').sum())}/{len(part)} exact. Checking the document's "
              f"18-arm claim against expected/verification.tsv.")
        full = os.path.join(ROOT, "expected", "verification.tsv")
        if os.path.exists(full):
            V = pd.read_csv(full, sep="\t")
    counts = V.status.value_counts()
    differ = V[~V.status.isin(["PASS", "ORDER", "NONDET-RF"])]
    check_values("ground-zero panel reproduction (18 arms)", [
        ("exact PASS", 83, int(counts.get("PASS", 0))),
        ("Random-Forest non-determinism", 7, int(counts.get("NONDET-RF", 0))),
        ("genuine differences", 2, len(differ)),
        ("arms", 18, V.arm.nunique()),
    ])
    named = set(differ.arm)
    record("the two non-reproducing panels are the ones the document names",
           named == {"KIRC", "DLBC"}, f"got {sorted(named)}")
else:
    record("ground-zero panel reproduction (18 arms)", False,
           "output/verification.tsv absent -- run ./run_all.sh --ground-zero")

# ---------------------------------------------------------------- 13-15
# THE CANONICAL DISSOCIATION TABLE was outside every check above. Checks 1-12 cover the
# field-wide correlation test (dissociation/output/dissociation.tsv) but nothing covered the
# 16-row paired table, the Holm outcomes, the mean-vs-best selector block, or anything under
# AgainstRandom/output/ -- so a drift in the most quotable table in the document would not have
# been caught. These three close that gap.
check_table("canonical dissociation, one panel per cancer (paired tests)",
            "### The dissociation, one panel per cancer",
            "dissociation/output/canonical_dissociation.md",
            gen_anchor="| arm of ours | vs | axis |",
            stop="## Deployed against the mean versus the best standard selector",
            skip_header=2)

check_table("deployed against the mean vs the best standard selector",
            "## Deployed against the mean versus the best standard selector",
            "dissociation/output/fs_mean_vs_best_block.md",
            gen_anchor="| comparator | n | mean diff |",
            stop="**In ", skip_header=2)

# The random-panel null: the document quotes "beating a size-matched random draw in N of 19"
# and a median p. Both are recomputed from the canonical panel table rather than trusted.
DC = os.path.join(ROOT, "AgainstRandom", "output", "deployed_canonical.tsv")
if os.path.exists(DC):
    T = pd.read_csv(DC, sep="\t")
    t = doc_text()
    m = re.search(r"beating a size-matched random draw\s+in \*\*(\d+) of (\d+)\*\* cancers, "
                  r"median p \*\*([\d.]+)\*\*", t)
    beats = int((T.p_vs_random < 0.05).sum())
    if m:
        check_values("random-panel null (deployed panel, one per cancer)", [
            ("arms beating their own null", int(m.group(1)), beats),
            ("arms in the canonical set", int(m.group(2)), len(T)),
            ("median p", float(m.group(3)), round(float(T.p_vs_random.median()), 3)),
        ])
    else:
        record("random-panel null (deployed panel, one per cancer)", False,
               "the document's random-null sentence was not found -- update the regex or the prose")
else:
    record("random-panel null (deployed panel, one per cancer)", False,
           f"{DC} absent -- run AgainstRandom/code/run_ours_benchmark.py")

# ---------------------------------------------------------------- 17-18 (added 2026-10-01)
# 17. THE PER-SELECTOR HEAD-TO-HEAD was outside every check. That is how it carried the one-sided
# KIRC gate (selectors averaged over the excluded GSE29609 cohort, the deployed panel not) and
# hand-typed prose, and how deployed_vs_each_selector.py could crash on an empty SurvMarker file
# without anyone noticing (run_all.sh runs it with `|| true`).
check_table("deployed against each selector (head-to-head)",
            "### Deployed against each selector, head-to-head",
            "AgainstRandom/output/deployed_vs_each_selector.md",
            gen_anchor="| selector | n | mean diff |",
            stop="## Why they decouple", skip_header=2)

# 18. THE RANDOM NULL'S DRAW COUNT AND CLASS RATES. The class rates used to exist only as prose; they
# are now written by run_random_control.py (random_control_by_class.tsv) and checked here, together
# with the number of draws the document says the null uses (500; was 50).
BC = os.path.join(ROOT, "AgainstRandom", "output", "random_control_by_class.tsv")
RCF = os.path.join(ROOT, "AgainstRandom", "output", "random_control.tsv")
if os.path.exists(BC) and os.path.exists(RCF):
    Bc = pd.read_csv(BC, sep="\t").set_index("class")
    Rd = pd.read_csv(RCF, sep="\t")
    nd = Rd[Rd.panel == "RANDOM (distribution)"].n_draws
    t = doc_text()
    pairs = []
    md_ = re.search(r"With (\d+) draws the empirical p", t)
    pairs.append(("draws per arm (document vs table, all arms)", int(md_.group(1)) if md_ else -1,
                  int(nd.max()) if nd.min() == nd.max() else -2))
    for lab, cls in (("deployed", "deployed (canonical)"), ("standard selectors", "FS-method"),
                     ("pathway-seeded", "pathway-4split"), ("published", "published")):
        m = re.search(lab + r"\s+(\d+)% \((\d+)/(\d+)\)", t)
        if not m or cls not in Bc.index:
            pairs.append((f"{lab} class rate present", 1, 0)); continue
        pairs += [(f"{lab}: panels beating own null", int(m.group(2)), int(Bc.loc[cls, "beat_null"])),
                  (f"{lab}: panels", int(m.group(3)), int(Bc.loc[cls, "panels"])),
                  (f"{lab}: percent", int(m.group(1)), int(round(100 * Bc.loc[cls, "frac_beat"])))]
    check_values("random-panel null: draw count and class rates", pairs)
else:
    record("random-panel null: draw count and class rates", False,
           "random_control_by_class.tsv absent -- run AgainstRandom/code/run_random_control.py")

# ---------------------------------------------------------------- 16. clinical incremental value
# The clinically decisive number, and the one most easily misquoted: the STAGE-ADJUSTED subset, not
# the pooled figure. 11 of 31 external cohorts have no stage in the clinical baseline, and pooling
# them nearly doubles the apparent gain (+0.052 vs +0.038). Checked here so the pooled number cannot
# quietly become the headline.
IV = os.path.join(ROOT, "clinical", "output", "incremental_value.tsv")
if os.path.exists(IV):
    V = pd.read_csv(IV, sep="\t")
    sa = V[V.subset.str.startswith("stage-adjusted")].set_index("kind")
    po = V[V.subset.str.startswith("all cohorts")].set_index("kind")
    check_values("clinical incremental value over stage+age (stage-adjusted)", [
        ("deployed dC", 0.0375, round(float(sa.loc["deployed", "delta_C"]), 4)),
        ("published dC", 0.021, round(float(sa.loc["published", "delta_C"]), 4)),
        ("FS-method dC", 0.0234, round(float(sa.loc["FS-method", "delta_C"]), 4)),
        ("deployed cohorts", 20, int(sa.loc["deployed", "cohorts"])),
        ("deployed % LR-significant", 55.0, round(float(sa.loc["deployed", "pct_LR_significant"]), 1)),
        # the pooled figure must stay visibly different -- if these ever coincide, the stage split
        # has silently stopped being applied
        ("pooled deployed dC (must NOT be quoted as the result)", 0.0515,
         round(float(po.loc["deployed", "delta_C"]), 4)),
    ])
else:
    record("clinical incremental value over stage+age (stage-adjusted)", False,
           "clinical/output/incremental_value.tsv not generated -- run clinical/code/04_incremental_value.py")

# ---------------------------------------------------------------- summary
print()
n_ok = sum(1 for _, ok, _ in RESULTS if ok)
print(f"{n_ok}/{len(RESULTS)} checks pass")
failed = [n for n, ok, _ in RESULTS if not ok]
if failed:
    print("FAILED: " + ", ".join(failed))
    sys.exit(1)
print("Every number in RESULTS_SUMMARY.md is reproduced by this package.")
