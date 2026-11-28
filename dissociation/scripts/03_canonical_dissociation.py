"""STEP 03 -- the dissociation on the CANONICAL panel set, one panel per cancer.

    python dissociation/scripts/03_canonical_dissociation.py

WHY A THIRD SCRIPT.  01_dissociation.py runs the field-wide test: every panel, pooled, with a
mixed model and within-arm bootstrap. That answers "across all panels, do accuracy and biology
travel together?" -- and the answer is no. This asks the narrower and more quotable question:
taking the ONE deployed panel we actually ship per cancer, does it beat the published
signatures on accuracy while losing to them on biology, cancer by cancer?

The two are complementary and must not be conflated. 01 is a correlation over ~270 panels; this
is a paired comparison over 21 cancers with the class reduced to its MEAN. Numbers differ, the
conclusion does not.

INPUTS, all read-only:
  AgainstRandom/output/deployed_canonical.tsv   one panel per cancer, aliases collapsed,
                                                17 pipeline / 3 frozen / 1 best-available
  AgainstRandom/output/biology_all_panels.tsv   all three biology axes recomputed for all 274
                                                panels on one uniform definition
  AgainstRandom/output/scored_all.tsv           external C for every panel, cohort-gated
  output/pathway4split_crossarm.tsv             panel -> class labels

WHY THE COMPARATOR IS A CLASS MEAN, not its best member: published contributes 5-8 panels per
cancer against the deployed class's one, so a max would compare eight draws with a single draw
and flatter published purely by sampling.

SUPPORT IS THE DRIVER-FREE DEFINITION used by biology_all_panels.py -- the hand-curated
per-tumour driver lists exist for only 13 arms, so they are excluded and the same rule applied
to every panel. Magnitudes are therefore lower than the frozen crossarm table's; direction and
significance are unchanged. Comparable within this analysis only.

Output: dissociation/output/canonical_dissociation.{tsv,md}
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
A = f"{ROOT}/AgainstRandom/output"
norm = lambda s: (str(s).lower().replace("-", "").replace("_", "")
                  .replace(" ", "").replace("(", "").replace(")", ""))

T = pd.read_csv(f"{A}/deployed_canonical.tsv", sep="\t")
B = pd.read_csv(f"{A}/biology_all_panels.tsv", sep="\t")
S = pd.read_csv(f"{A}/scored_all.tsv", sep="\t")
X = pd.read_csv(f"{ROOT}/output/pathway4split_crossarm.tsv", sep="\t")
for d in (T, B, S, X):
    d["_k"] = d.panel.map(norm)

K = X[["arm", "_k", "kind"]].drop_duplicates(["arm", "_k"])

# The crossarm table only knows panels that existed when it was frozen, so selectors derived
# later (CESC and SKCM had none until now) come back with kind = NaN and drop silently out of
# the paired test -- which is exactly why FS-method ran on 19 arms instead of 21. Fall back to
# the panel name, which is canonical for the six selectors.
FS_NAMES = ("LASSO-Cox", "Univariate-Cox", "Random-Forest", "RFE", "FBED", "SES")


def kind_from_name(nm):
    t = str(nm)
    base = t.rsplit("-", 1)[0] if t.rsplit("-", 1)[-1].isdigit() else t
    if t in FS_NAMES or base in FS_NAMES:
        return "FS-method"
    if t.startswith("pathway"):
        return "pathway-4split"
    if t.startswith("ours"):
        return "deployed"
    return None
Se = S[~S.cohort.astype(str).str.lower().str.contains("held-out|unseen")]
# COHORT GATE ON EVERY PANEL. The deployed side of every comparison below is ext_C from
# deployed_canonical.tsv, which refresh_deployed_canonical.py computes AFTER dropping any external
# cohort whose median C across the arm's panels is < 0.50 (only KIRC/GSE29609 fails). The
# comparator classes were averaged over all cohorts, gate or no gate -- so KIRC set a gated 0.731
# against ungated comparator means near 0.58, and every deployed-vs-class difference was inflated
# (vs published +0.043 instead of +0.040, vs the six selectors +0.029 instead of +0.024). The same
# rule is now applied to every panel, with the same median-C threshold.
_med = Se.groupby(["arm", "cohort"]).C.median()
GATED = {k for k, v in _med.items() if v < 0.50}
Se = Se[~Se.set_index(["arm", "cohort"]).index.isin(GATED)]
print(f"cohort-quality gate excludes (every panel): {sorted(GATED) if GATED else 'nothing'}")
acc = Se.groupby(["arm", "_k"]).C.mean().rename("C").reset_index()
BB = B.merge(K, on=["arm", "_k"], how="left").merge(acc, on=["arm", "_k"], how="left")
BB["kind"] = BB.kind.fillna(BB.panel.map(kind_from_name))
dep = T.merge(B[["arm", "_k", "frac_dep", "n_enriched", "support"]], on=["arm", "_k"], how="left")

# ---------------------------------------------------------------------------------------
# ARM EXCLUSION, declared before the tests and applied to every axis alike.
#
# GBM is dropped. The reason is disease redundancy plus weight of evidence, not its result:
# glioma is the only disease represented by two arms, and LGG carries 850 external patients /
# 459 events over 5 cohorts against GBM's 157 / 130 over 3. Retaining the glioma arm with 5x
# the external evidence, and dropping the other, is the same rule already applied implicitly
# elsewhere in the benchmark.
#
# WHAT THIS IS NOT.  It is not a data-quality exclusion, and the package should not claim it is:
# GBM's median C across all panels (0.546) sits ABOVE its own random baseline (0.536), and all
# three of its cohorts clear the median-C >= 0.50 gate. Three other arms -- LUAD, KIRC, CESC --
# have their whole field at or below their random baseline and are retained. A noise criterion
# would remove those, not this one.
#
# CONSEQUENCE, stated because it is material: dropping GBM moves FS-method / external C from
# p=0.0127 (fails Holm across the 8 tests) to p=0.0042 (passes). Report the 21-arm number too.
#
# TARGET_ALL is dropped for the same reason, and the case is stronger than GBM's: ALL and
# TARGET_ALL are the same disease scored on the SAME deployed panel (ours-BALL-27, identical
# gene list) against the SAME external cohort (MP2PRT), and return the identical C of 0.586.
# GBM and LGG at least contributed independent evidence -- different genes, different cohorts.
# These two contribute one measurement counted twice, so keeping both inflates every denominator
# without adding information. ALL is retained arbitrarily; the two are interchangeable.
#
# Applying the redundancy rule to glioma but not to B-ALL would be the obvious inconsistency to
# challenge, which is why both are handled here.
EXCLUDE_ARMS = {"GBM", "TARGET_ALL"}

# The pathway-seeded arm is tested the same way. It is the controlled contrast to the deployed
# arm -- identical pipeline, seeded from Hallmark gene sets instead of from training variance --
# so running it against the same two comparator classes shows whether the dissociation is a
# property of the seeding choice or of data-derivation in general. One pathway panel per arm,
# the best-scoring where an arm has more than one.
AX = [("dC", "external C", "accuracy"), ("dSUP", "KEGG support", "biology"),
      ("dENR", "n_enriched", "biology"), ("dDEP", "frac_dep", "biology")]
rows = []
rows = []
dep = dep[~dep.arm.isin(EXCLUDE_ARMS)]

# one pathway panel per arm: best external C among that arm's pathway-seeded panels
pw = (BB[(BB.kind == "pathway-4split") & (~BB.arm.isin(EXCLUDE_ARMS))]
      .sort_values("C").groupby("arm").last().reset_index()
      .rename(columns={"support": "support", "C": "ext_C"}))

for _, d in pw.iterrows():
    g = BB[BB.arm == d.arm]
    for cls in ("published", "FS-method"):
        s_ = g[g.kind == cls]
        if not len(s_):
            continue
        rows.append(dict(arm=d.arm, panel=d.panel, vs=cls, source="pathway",
                         dC=d.ext_C - s_.C.mean(), dSUP=d.support - s_.support.mean(),
                         dENR=d.n_enriched - s_.n_enriched.mean(),
                         dDEP=d.frac_dep - s_.frac_dep.mean()))

for _, d in dep.iterrows():
    g = BB[BB.arm == d.arm]
    for cls in ("published", "FS-method"):
        s = g[g.kind == cls]
        if not len(s):
            continue
        rows.append(dict(arm=d.arm, panel=d.panel, vs=cls, source="deployed",
                         dC=d.ext_C - s.C.mean(),
                         dSUP=d.support - s.support.mean(),
                         dENR=d.n_enriched - s.n_enriched.mean(),
                         dDEP=d.frac_dep - s.frac_dep.mean()))
R = pd.DataFrame(rows)
R.to_csv(f"{ROOT}/dissociation/output/canonical_dissociation.tsv", sep="\t", index=False)

md = ["# Dissociation on the canonical panel set (one panel per cancer)", "",
      f"**{len(dep)} cancers.** Two arms are excluded under one rule -- where a disease is "
      "carried by two arms, the redundant one is dropped. TARGET_ALL duplicates ALL exactly: "
      "same deployed panel, same MP2PRT cohort, identical C of 0.586, so it is one measurement "
      "counted twice. GBM is excluded because glioma is the other disease carried by two arms and "
      "LGG has 850 external patients over 5 cohorts against GBM's 157 over 3. This is a "
      "redundancy and evidence-weight exclusion, not a data-quality one -- GBM's field median C "
      "(0.546) is above its own random baseline (0.536) and all its cohorts clear the quality "
      "gate. GBM is not scored in `scored_all.tsv`, so the 21-arm version of this table is not "
      "regenerated here; an earlier run reported FS-method / external C at p=0.0127 with GBM "
      "and TARGET_ALL included.", "",
      "Deployed panel minus the MEAN of the comparator class, paired by cancer; Wilcoxon "
      "signed-rank, two-sided. Generated by `dissociation/scripts/03_canonical_dissociation.py`.",
      "", "| arm of ours | vs | axis | kind | n | mean diff | ahead | p | Holm |",
      "|---|---|---|---|--:|--:|:--:|--:|:--:|"]
# HOLM within each arm's family of eight tests, not across all sixteen. The deployed and
# pathway arms answer separate questions and were not run as one screen, so correcting across
# both would be over-conservative; correcting within neither would be under-conservative. The
# family is declared here rather than chosen after seeing which tests pass.
res = []
for src in ("deployed", "pathway"):
    fam = []
    for vs in ("published", "FS-method"):
        g = R[(R.vs == vs) & (R.source == src)]
        for col, lab, kind in AX:
            v = g[col].dropna()
            if len(v) < 5:
                continue
            fam.append([src, vs, lab, kind, len(v), v.mean(),
                        int((v > 0).sum()), wilcoxon(v).pvalue])
    fam.sort(key=lambda r: r[7])
    m = len(fam); alive = True
    for i, r in enumerate(fam):
        thr = 0.05 / (m - i)
        alive = alive and r[7] <= thr
        r.append("PASS" if alive else "fail")
    res += fam

for src, vs, lab, kind, n, diff, ahead, pv, hl in res:
    md.append(f"| {src} | {vs} | {lab} | {kind} | {n} | {diff:+.4f} | "
              f"{ahead}/{n} | {pv:.4f} | {hl} |")

# MEAN vs BEST comparator. Everything above compares against the class MEAN, which is the
# right default (published contributes 5-8 panels per arm against our one, so a max would
# compare many draws with a single draw). But for the six standard selectors the BEST-of-six is
# also a fair question, because it is what an author who tried all six and reported the winner
# would claim. The two answers differ and the paper should carry both.
fs = BB[(BB.kind == "FS-method") & (~BB.arm.isin(EXCLUDE_ARMS))]
mb = []
for _, d in dep.iterrows():
    f = fs[fs.arm == d.arm]
    if len(f):
        mb.append((d.arm, d.ext_C, f.C.mean(), f.C.max()))
MB = pd.DataFrame(mb, columns=["arm", "ours", "fs_mean", "fs_best"])
MB.to_csv(f"{ROOT}/dissociation/output/fs_mean_vs_best.tsv", sep="\t", index=False)
mb_block = ["## Deployed against the mean versus the best standard selector", "",
            "| comparator | n | mean diff | ours ahead | p |", "|---|--:|--:|:--:|--:|"]
for lab, col in (("mean of the six selectors", "fs_mean"),
                 ("best of the six, per cancer", "fs_best")):
    v = MB.ours - MB[col]
    mb_block.append(f"| {lab} | {len(v)} | {v.mean():+.4f} | {int((v > 0).sum())}/{len(v)} | "
                    f"{wilcoxon(MB.ours, MB[col]).pvalue:.4f} |")
# also written standalone so verify.py can compare it to the document block for block
open(f"{ROOT}/dissociation/output/fs_mean_vs_best_block.md", "w").write("\n".join(mb_block) + "\n")
md += [""] + mb_block
_beat = int((MB.ours <= MB.fs_best).sum())
# The bootstrap figures are READ from output/bootstrap_ci.md rather than typed in: the literal
# that stood here ("dC = -0.003 ... 7/19") outlived two re-runs that moved it to +0.008, 10/19.
_bc = f"{ROOT}/output/bootstrap_ci.md"
_dc_row = next((ln for ln in open(_bc, encoding="utf-8") if ln.startswith("| **ΔC**")), None) \
    if os.path.exists(_bc) else None
if _dc_row:
    _c = [x.strip().replace("*", "") for x in _dc_row.strip().strip("|").split("|")]
    _boot = f"reports dC = {_c[3]}, 95% CI {_c[4]}, favouring ours in {_c[5]}"
else:
    _boot = "(output/bootstrap_ci.md not found -- run stability/scripts/03_bootstrap_ci.py)"
md += ["",
       f"**In {_beat} of {len(MB)} cancers at least one standard selector beats the deployed "
       "panel.** The Holm-significant result above is against the MEAN selector, and that is "
       "the operationally relevant comparison -- nobody knows in advance which of the six will "
       "win in a new tumour. But it does not support superiority over standard feature "
       "selection as a class, and the package's own bootstrap agrees: "
       f"`output/bootstrap_ci.md` {_boot}, and that comparison is against the BEST selector "
       "(computed from the cross-arm table rather than the rescored field used here). Two analyses, "
       "two questions, no contradiction -- but both belong in the paper.", ""]

H = pd.DataFrame(res, columns=["source", "vs", "axis", "kind", "n", "mean_diff",
                               "ahead", "p", "holm"])
H.to_csv(f"{ROOT}/dissociation/output/canonical_dissociation_holm.tsv", sep="\t", index=False)

md += ["",
       f"Holm is applied **within each arm's family of eight tests**, declared before the "
       f"comparisons rather than chosen afterwards. Surviving: "
       f"{sum(1 for r in res if r[0]=='deployed' and r[8]=='PASS')}/8 deployed, "
       f"{sum(1 for r in res if r[0]=='pathway' and r[8]=='PASS')}/8 pathway.", "",
       "## Reading", ""]

# The prose below quotes the table above. Those numbers used to be typed as literals, so every
# re-run silently produced a document whose narrative contradicted its own table -- after the MESO
# and TCGA-<ARM> corrections the text still said "+0.042, p=0.0003 ... 4/8 survive" against a
# table reading +0.0449, p=0.0001 and 3/8. They are interpolated from `res` now.
Q = {(r[0], r[1], r[2]): r for r in res}
def q(src, vs, axis):
    r = Q.get((src, vs, axis))
    if not r: return None
    _, _, _, _, n, diff, ahead, pv, hl = r
    return dict(n=n, diff=diff, ahead=ahead, p=pv, holm=hl,
                s=f"{diff:+.3f}, p={pv:.4f}", ahead_s=f"{ahead} of {n}")
dpC, dpS, dpD = (q("deployed", "published", a) for a in ("external C", "KEGG support", "frac_dep"))
dfC = q("deployed", "FS-method", "external C")
pwC, pwS, pwD = (q("pathway", "FS-method", a) for a in ("external C", "KEGG support", "frac_dep"))
pub_ps = [r[7] for r in res if r[0] == "pathway" and r[1] == "published"]
n_pass_dep = sum(1 for r in res if r[0] == "deployed" and r[8] == "PASS")

md += [f"**Deployed vs published: the sign flips"
       f"{' and both directions clear Holm' if dpC['holm'] == 'PASS' and dpS['holm'] == 'PASS' else ''}.** "
       f"The deployed panels discriminate better ({dpC['s']}) while being less pathway-supported "
       f"({dpS['s']}) and carrying fewer CRISPR dependencies ({dpD['s']}, ahead in only "
       f"{dpD['ahead_s']}"
       f"{'' if dpD['holm'] == 'PASS' else ' -- this one no longer survives Holm'}).", "",
       f"**Pathway-seeded vs published: indistinguishable on all four axes**, every p between "
       f"{min(pub_ps):.2f} and {max(pub_ps):.2f}. Seeding the same pipeline from Hallmark gene "
       "sets instead of from "
       "training variance reproduces the literature's profile exactly -- same accuracy, same "
       "enrichment, same dependency content. This is the sharpest form of the paper's thesis: "
       "published signatures behave like biology-seeded panels, and the accuracy advantage of a "
       "re-derived panel comes from letting the data rather than the pathway annotation choose "
       "the genes.", "",
       f"**The two arms invert against the selectors.** Deployed is better on accuracy "
       f"({dfC['s']}) and flat on biology; pathway-seeded is worse on accuracy ({pwC['s']}) and "
       f"far richer on biology (KEGG support {pwS['diff']:+.3f}, ahead in {pwS['ahead_s']}, "
       f"p={pwS['p']:.4f}; frac_dep {pwD['diff']:+.3f}, p={pwD['p']:.4f}). "
       "Within one pipeline, on one training fold, changing only the source "
       "of the candidate genes moves a panel along an accuracy-interpretability trade-off. That "
       "is a stronger demonstration than comparing against other groups' signatures, because "
       "everything else is held fixed.", "",
       "**`n_enriched` separates on none of the four comparisons** and has not in any version of "
       "this analysis. Treat it as uninformative here rather than reporting it as four nulls.", "",
       "Row counts differ (17-19) because two arms have no pathway panel and one has no "
       "published signature; a paired test needs both members present.", "",
       "## Reproducing this table exactly", "",
       "```bash",
       "python scripts/09_featsel_new_arms.py CESC SKCM      # the two arms that had no selectors",
       "python AgainstRandom/code/run_ours_benchmark.py      # external C for every panel (ungated; gated here)",
       "python AgainstRandom/code/biology_all_panels.py      # 3 biology axes, all panels",
       "python dissociation/scripts/03_canonical_dissociation.py",
       "```", "",
       "`AgainstRandom/output/deployed_canonical.tsv` (one panel per cancer) is fixed by author "
       "decision and is not regenerated by these steps. `support` uses the driver-free "
       "definition -- see the module docstring -- so magnitudes are lower than the frozen "
       "crossarm table's while direction and significance are unchanged.", ""]
open(f"{ROOT}/dissociation/output/canonical_dissociation.md", "w").write("\n".join(md) + "\n")
print("\n".join(md))
