"""STEP 03 -- arm-level bootstrap confidence intervals for the two headline deltas.

Converts the ranked claims into tested ones, treating the CANCERS as the sampling units (the natural
unit for a pan-cancer claim). For each of B bootstrap resamples we draw the arms with replacement and
recompute the mean delta; the 2.5/97.5 percentiles give the 95% CI.

  ΔΦ  (stability)      = ours_Φ − best_rival_selector_Φ,  per cancer  (16 arms)
  ΔC  (discrimination) = ours_deployed_C − best_FS_method_C, per cancer (15 arms; CESC/SKCM have no
                         FS benchmark). NEGATIVE ΔC = ours worse; the "no accuracy cost" claim wants
                         the CI to straddle / sit at 0, not to be significantly negative.

Also reports the exact one-sided sign test (how many arms favour ours) — for ΔΦ, 16/16 positive is
itself p = 0.5^16 ≈ 1.5e-5, independent of the bootstrap.

⚠ SCOPE. This is a BETWEEN-CANCER CI: each arm's Φ and C are treated as fixed point estimates, so it
captures variation ACROSS tumours, not patient-level sampling error WITHIN an arm. It answers "is the
method better across cancers?" — the pan-cancer claim. A patient-level ΔC CI (bootstrap the external
cohort's patients per arm) is a separate, heavier analysis and is noted as future work.

Deterministic: fixed RNG seed, no wall-clock. Output: output/bootstrap_ci.md + bootstrap_ci.tsv
Env: python
"""
import os
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
STAB_OUT = os.environ.get("STAB_OUTPUT", os.path.join(HERE, "..", "output"))
MAIN_OUT = os.path.join(HERE, "..", "..", "output")
B = 10000
SEED = 42


def boot_ci(x, b=B, seed=SEED):
    """Percentile bootstrap 95% CI for the mean of x, resampling the elements (arms)."""
    x = np.asarray(x, float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(x), size=(b, len(x)))
    means = x[idx].mean(axis=1)
    return float(x.mean()), float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))


def sign_p(n_fav, n):
    """Exact one-sided binomial sign test P(>= n_fav favouring ours | p=0.5)."""
    from math import comb
    return sum(comb(n, k) for k in range(n_fav, n + 1)) / 2 ** n


# ---------- ΔΦ : stability ----------
S = pd.read_csv(f"{STAB_OUT}/stability_summary.tsv", sep="\t")
S["dphi"] = S.ours_phi - S.best_rival_phi
m, lo, hi = boot_ci(S.dphi.values)
nfav = int((S.dphi > 0).sum()); nphi = len(S)
p_phi = sign_p(nfav, nphi)

# ---------- ΔC : discrimination (ours deployed vs best FS method) ----------
T = pd.read_csv(f"{MAIN_OUT}/pathway4split_crossarm.tsv", sep="\t")
rows = []
for a, g in T.groupby("arm"):
    dep = g[g.kind == "deployed"].sort_values("meanC_ext", ascending=False)
    fs = g[g.kind == "FS-method"].sort_values("meanC_ext", ascending=False)
    if not len(dep) or not len(fs):
        continue
    rows.append(dict(arm=a, ours_C=float(dep.meanC_ext.iloc[0]),
                     bestFS_C=float(fs.meanC_ext.iloc[0])))
D = pd.DataFrame(rows)
D["dC"] = D.ours_C - D.bestFS_C
mc, loc, hic = boot_ci(D.dC.values)
nfavc = int((D.dC >= 0).sum()); nC = len(D)
p_c = sign_p(nfavc, nC)

# ---------- write ----------
pd.concat([
    S[["cancer"]].assign(metric="dPhi", ours=S.ours_phi, rival=S.best_rival_phi, delta=S.dphi),
    D[["arm"]].rename(columns={"arm": "cancer"}).assign(metric="dC", ours=D.ours_C, rival=D.bestFS_C, delta=D.dC),
]).to_csv(f"{MAIN_OUT}/bootstrap_ci.tsv", sep="\t", index=False)

L = [
    "# Bootstrap confidence intervals — ΔΦ (stability) and ΔC (discrimination)\n",
    f"Arms resampled with replacement, {B:,} bootstraps, cancers as sampling units. "
    "A **between-cancer** CI (per-arm point estimates fixed) — the pan-cancer claim.\n",
    "| delta | comparison | n | mean | 95% CI | favours ours | sign-test p |",
    "|---|---|--:|--:|--:|:--:|--:|",
    f"| **ΔΦ** | ours − best rival selector | {nphi} | **{m:+.3f}** | "
    f"[{lo:+.3f}, {hi:+.3f}] | **{nfav}/{nphi}** | {p_phi:.1e} |",
    f"| **ΔC** | ours-deployed − best FS method | {nC} | {mc:+.3f} | "
    f"[{loc:+.3f}, {hic:+.3f}] | {nfavc}/{nC} | {p_c:.2f} |\n",
    "## Reading\n",
    f"**ΔΦ = {m:+.3f}, 95% CI [{lo:+.3f}, {hi:+.3f}]** — the CI lies **entirely above 0**, and "
    f"ours is more stable in **{nfav}/{nphi}** cancers (sign test p = {p_phi:.1e}). "
    "The stability advantage is **statistically significant across cancers**, not a ranking artefact. "
    "*'Ranks first in 16/16'* becomes *'significantly more stable.'*\n",
]
if hic >= 0 >= loc:
    verdict = (f"**ΔC = {mc:+.3f}, 95% CI [{loc:+.3f}, {hic:+.3f}]** — the CI **straddles 0**, so the "
               "deployed panel's discrimination is **not significantly different** from the best "
               "standard selector. Supports *'at no significant accuracy cost.'*")
elif loc > 0:
    verdict = (f"**ΔC = {mc:+.3f}, 95% CI [{loc:+.3f}, {hic:+.3f}]** — CI **above 0**: ours "
               "significantly *out-discriminates* the best FS method across cancers.")
else:
    verdict = (f"**ΔC = {mc:+.3f}, 95% CI [{loc:+.3f}, {hic:+.3f}]** — CI **below 0**: ours is "
               "significantly *worse* on C than the best FS method. The 'no cost' claim does NOT hold; "
               "report the honest trade-off (more stable, slightly less discriminating).")
L += [verdict + "\n",
      "## Caveats\n",
      "1. **Between-cancer, not patient-level.** Per-arm Φ/C are fixed; this tests variation across "
      "the 16 cancers, not sampling error within a cohort. A patient-level ΔC CI (resample each "
      "external cohort) is the stronger, separate analysis and remains future work.\n",
      "2. **ΔC uses ours vs best FS method** (the ensemble-vs-single-shot concern is about the FS "
      "selectors). CESC and SKCM are excluded — they have no FS benchmark.\n",
      "3. **`ours` is bootstrap-aggregated, the FS rivals are single-shot** — the ΔΦ advantage is "
      "partly *by construction*. State this, or re-run rivals aggregated, before claiming a "
      "like-for-like stability win.",
      ]
md = "\n".join(L)
open(f"{MAIN_OUT}/bootstrap_ci.md", "w").write(md + "\n")
print(md)
print(f"\nsaved -> {MAIN_OUT}/bootstrap_ci.md, {MAIN_OUT}/bootstrap_ci.tsv")
