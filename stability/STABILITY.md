# Selection stability — what it shows, and what it does not

Reproduce every number here on your own machine. Read the whole page before quoting anything: the
headline result and the control that qualifies it must be reported together.

---

## The claim, in one paragraph

Bootstrap-aggregated selection produces far more **reproducible** gene panels than single-shot
selection — Nogueira Φ rises from 0.40–0.63 to 0.66–0.89 across 16 cancers, with no exception — at no
significant cost in discrimination. **The gain comes from the aggregation, not from our selector:**
when the six standard selectors are wrapped in the identical aggregation, they catch up or overtake
in most arms. The contribution is the systematic pan-cancer demonstration that stability selection is
worth doing and is selector-agnostic — not a new selector.

Stability selection itself is Meinshausen & Bühlmann (2010). Nothing here claims otherwise.

---

## Reproduce

```bash
cd stability

# 1. the headline, from the frozen per-arm stability tables            (seconds)
./run.sh

# 2. the headline, recomputed from the expression matrices            (~5-15 min per arm, 16 arms)
./run.sh --ground-zero
./run.sh --ground-zero LUSC DLBC        # or just a couple of arms

# 3. bootstrap CIs on the two deltas                                   (seconds)
python scripts/03_bootstrap_ci.py

# 4. THE CONTROL -- rivals aggregated identically                      (~1 h on 48 cores)
NPROC=48 B_AGG=60 SELECTORS="LASSO-Cox,SES,FBED" python scripts/04_aggregated_rivals.py
```

Step 4 is **not** run by `run_all.sh`. It is expensive and, unlike everything else in the package,
not bit-reproducible — see *Non-determinism* below.

| step | writes |
|---|---|
| 1 / 2 | `output/stability_headline.md`, `output/stability_summary.tsv`, `output/stability_reproduction.tsv` |
| 3 | `../output/bootstrap_ci.{tsv,md}` |
| 4 | `../output/aggregated_rivals.{tsv,md}` |

---

## Result 1 — the headline

Nogueira Φ (chance-corrected), 8 seeds per selector, matched panel size, 16 unique cancers.
`ours` = bootstrap-aggregated selection frequency; rivals = best of LASSO-Cox, Univariate-Cox,
Random-Forest, RFE, FBED, SES.

| | ours | best rival | ratio |
|---|--:|--:|--:|
| Φ range | **0.66 – 0.89** | 0.40 – 0.63 | **1.1 – 2.0×** |
| arms where ours is most stable | **16 / 16** | — | — |

Per cancer, highest Φ first: DLBC 0.889, KIRC 0.870, LGG 0.855, MESO 0.838, LUAD 0.836, LIHC 0.820,
PAAD 0.806, ALL 0.801, BLCA 0.797, SKCM 0.778, BRCA 0.773, CESC 0.752, COADREAD 0.737, HNSC 0.703,
LAML 0.664, LUSC 0.660. Best rival ranges 0.397 (COADREAD) to 0.626 (LAML).

### Ground zero: does the headline re-derive from the expression matrices?

`./run.sh --ground-zero` recomputes every arm's stability table from `../data/<ARM>/` rather than
re-aggregating the frozen one. Run 2026-08-13 across all 16 arms:

| | |
|---|---|
| arms recomputed | **16 / 16 REPRODUCES**, 0 DIFFERS |
| exact (Δ = 0.000) | **13 / 16** |
| largest deviation | **Δ = 0.003** (BRCA 0.776 vs 0.773; DLBC and KIRC 0.002) |
| headline after recomputation | Φ 0.66–0.89 vs 0.40–0.63, most stable in **16/16** — unchanged |

So Result 1 is not an artefact of the frozen tables: it re-derives from the expression data, and the
three arms that deviate do so in the third decimal. This is the number to quote if a referee asks
whether the stability result is reproducible from raw data — it is, and more cleanly than the
accuracy tables.

## Result 2 — it costs nothing in accuracy, and it is significant across cancers

`../output/bootstrap_ci.md`. Arms resampled with replacement, 10,000 bootstraps, **cancers as
sampling units**.

| delta | comparison | n | mean | 95% CI | favours ours | sign-test p |
|---|---|--:|--:|---|:--:|--:|
| **ΔΦ** | ours − best rival selector | 16 | **+0.302** | [+0.253, +0.345] | **16/16** | 1.5e-05 |
| **ΔC** | ours-deployed − best FS method | 19 | +0.008 | [−0.004, +0.022] | 10/19 | 0.50 |

ΔΦ's interval lies entirely above zero — *significantly more stable*, not merely *ranks first*.
ΔC's straddles zero — *at no significant accuracy cost*, and **not** *more accurate*.

This is a **between-cancer** interval: per-arm Φ and C are fixed and the resampling is over the 16
cancers. It does not test sampling error within a cohort. A patient-level ΔC interval is a separate,
stronger analysis that has not been run.

## Result 3 — the control that qualifies all of the above

The obvious objection: `ours` is bootstrap-aggregated while the six rivals are single-shot, so the ΔΦ
advantage could be aggregation rather than selector. `04_aggregated_rivals.py` removes the asymmetry —
every selector, ours included, is wrapped in the **identical** aggregation, then stability is measured
across the same 8 seeds.

**Ours still leads in 4–6 of 16 arms depending on the run** (median Δ −0.018 to −0.022). In the other 11–12 an aggregated rival
matches or beats it, sometimes by a wide margin: HNSC −0.133, LAML −0.105, ALL −0.092, LUSC −0.079.
Where ours does lead it is by a little: LUAD +0.071, DLBC +0.043, COADREAD +0.034, KIRC +0.026.

**Interpretation:** the stability advantage is the ensembling, and it is available to any selector.
Aggregated SES and LASSO-Cox are the usual winners.

---

## Non-determinism — read before quoting a number from Result 3

`04_aggregated_rivals.py`'s own docstring claims determinism ("fixed seeds, no wall-clock"). **It is
not deterministic in practice** — the coxnet solver's path differs between runs. Three runs at the
identical published config (`NPROC=48 B_AGG=60 SELECTORS="LASSO-Cox,SES,FBED"`) have now given
**4/16, 5/16 and 6/16**.

Measured drift, the third run against the frozen one (per-arm Δ = ours − best aggregated rival):

| arm | frozen Δ | re-run Δ | shift | |
|---|--:|--:|--:|---|
| BLCA | 0.000 | +0.011 | 0.011 | **verdict flips** |
| LIHC | −0.022 | −0.033 | 0.011 | |
| ALL | −0.092 | −0.084 | 0.008 | |
| KIRC | +0.026 | +0.032 | 0.006 | |
| MESO | −0.002 | +0.003 | 0.005 | **verdict flips** |
| LUSC | −0.079 | −0.075 | 0.004 | |
| LAML, SKCM | | | ≤0.002 | |
| the other 8 arms | | | **0.000** | bit-identical |

**Half the arms are bit-identical between runs and the drift never exceeds 0.011.** What flips are
the arms sitting essentially at zero — BLCA (Δ = 0.000) and MESO (Δ = −0.002). Nothing with a real
margin moves: HNSC stays at −0.133, LUAD at +0.071, DLBC at +0.043.

Consequences:

* **Quote "4–6 of 16", never a single figure.** (Earlier versions of this package said "4–5"; a third
  run has since produced 6.)
* **Never cite BLCA or MESO individually from this test** — they are the arms that flip. MESO was
  the one previously named; BLCA behaves the same way and had not been flagged.
* The frozen published result ships as `../output/aggregated_rivals.{tsv,md}`, with independent
  re-runs as `aggregated_rivals.rerun.{tsv,md}` and `aggregated_rivals.rerun2.{tsv,md}`.
* `verify.py` checks the frozen result and prints each re-run's divergence as a `[NOTE]`, so the
  discrepancy cannot be lost.
* **The qualitative conclusion is stable across all three runs**: ours leads in a minority of arms,
  median Δ is negative (−0.018 to −0.022), and aggregated SES/LASSO-Cox win most arms.

Results 1 and 2 are deterministic and reproduce exactly.

---

## What to claim, and what not to

**Defensible**

> Bootstrap-aggregated selection raises selection reproducibility from Φ 0.40–0.63 to 0.66–0.89
> across 16 cancers (ΔΦ = +0.302, 95% CI [+0.253, +0.345], most stable in 16/16, sign-test
> p = 1.5e-05), at no significant cost in external discrimination (ΔC = +0.008, 95% CI
> [−0.004, +0.022]). The gain is selector-agnostic: aggregating any of six standard selectors
> achieves it, and ours retains an edge in only 4–6 of 16 cancers once they are aggregated
> identically.

**Not defensible**

* *"Our selector is more stable than standard feature selection."* Result 3 refutes it.
* Quoting 16/16 without Result 3 beside it. The refutation is in this repository and a referee will
  find it.
* Any methods-novelty claim for stability selection (Meinshausen & Bühlmann 2010).
* *"More accurate and more stable."* ΔC's CI straddles zero.
* A patient-level interpretation of either CI — both are between-cancer.

---

## Why this belongs in the manuscript

On every other axis the deployed panel is at best level: discrimination against the best selector is
a wash (ΔC +0.008, 10/19), it beats its own size-matched random null in only 10 of 19 arms, and it is
*less* pathway-supported than published signatures. Stability is the one axis with an exceptionless,
significant result — so removing it leaves "why propose a panel at all?" unanswered.

Reported honestly it also fits the paper's spine, which is a calibration argument rather than a
superiority argument:

* accuracy does not buy biology (`dissociation/`)
* dependency content is set by proliferation loading, and C cannot tell you which route a panel took
  (`decoupling_mechanism/`)
* most panels do not beat a size-matched random draw (`AgainstRandom/`)
* **reproducibility comes from aggregation, not from the selector** (here)

Present Results 1 and 3 in the same figure or table. Never separately.
