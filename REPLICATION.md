# Replicating this package from ground zero

Written for someone who has never run this code. Follow the stages in order. Every stage says what
it reads, what it writes, roughly how long it takes, and how you know it worked.

Two words are used precisely throughout:

* **Ground zero** — re-deriving *which genes each method selects*, starting from the TCGA
  expression matrices. This is Stage 2.
* **Assembly** — re-deriving *the numbers* (C, AUC, HR, p, ranks, tests) from panels that already
  exist. This is Stages 3–8.

They are separate. `./run_all.sh` does assembly only; `./run_all.sh --ground-zero` does both.
Assembly is ~1.5 h. Ground zero is hours to a day depending on cores.

---

```
  STAGE 0  environment            environment.yml            -> a python that imports sksurv
  STAGE 1  data                   scripts/fetch_data.sh      -> data/ (15 GB), reference/ (410 MB)
                                                                verified against MANIFEST.sha256
              |
              v
  STAGE 2  GROUND ZERO            scripts/01_stage_scripts.sh
           panel re-derivation    scripts/02_run_discovery.sh  -> work/<ARM>/
           (which genes)          scripts/09_featsel_new_arms.py
                                  scripts/08_functional_new_arms.py
                                  scripts/03_verify.py         -> output/verification.tsv
              |                                                   ^ THE ground-zero checkpoint
              v
  STAGE 3  external scoring       AgainstRandom/code/run_ours_benchmark.py
           (the numbers)                                       -> AgainstRandom/output/scored_all.tsv
                                  AgainstRandom/code/refresh_deployed_canonical.py
                                                               -> ext_C tracks the scores just written
              |
              v
  STAGE 4  cross-arm assembly     scripts/05_assemble_crossarm.py -> output/pathway4split_crossarm.tsv
                                  scripts/06_final_table.py       -> output/ours_vs_pathway_rank.*
                                  scripts/07_per_cancer_tables.py -> output/per_cancer_full_tables.md
              |
              +--> STAGE 5  clinical add-on      clinical/code/00..03
              +--> STAGE 6  capacity control     scripts/10_score_meanzrank.py, 11_capacity_check.py
              +--> STAGE 7  dissociation         dissociation/scripts/01,02
              |                                  AgainstRandom/code/biology_all_panels.py
              |                                  dissociation/scripts/03_canonical_dissociation.py
              +--> STAGE 8  null + stability     AgainstRandom/code/run_survmarker.py
                                                 AgainstRandom/code/run_random_control.py
                                                 AgainstRandom/code/refresh_deployed_canonical.py
                                                 biology_calibrated/, stability/
              +--> STAGE 8b WHY it decouples     decoupling_mechanism/run.sh  (steps 01-04)
              +--> STAGE 8c selection stability   stability/run.sh --ground-zero
                                                 stability/scripts/03_bootstrap_ci.py
                                                 stability/scripts/04_aggregated_rivals.py
              |
              v
  STAGE 9  acceptance test        ./verify.py    -> 15 checks against RESULTS_SUMMARY.md
```

---

## STAGE 0 — environment

The numbers are sensitive to `scikit-survival`, `lifelines` and `numpy` versions. Recreate the
environment rather than using whatever is on the machine.

```bash
conda env create -f environment.yml -n mpm
export PYTHON=$(conda run -n mpm which python)     # every script honours PYTHON=
$PYTHON -c "import sksurv, lifelines, pandas; print('ok')"
```

Scripts use `$PYTHON` when it is set, and otherwise the `python3` (or `python`) on `PATH`, which
after `conda activate mpm` is the pinned environment. `run_all.sh` stops with a message if it finds
no interpreter.

## STAGE 1 — data

`data/` (15 GB), `reference/` (410 MB) and `external/` (38 MB) are **not in git**. They hold the
TCGA expression, clinical and split files, the external validation cohorts, DepMap and the
KEGG/Hallmark gene sets, and the MESO and ALL inputs that the discovery scripts reach by absolute
path. README.md, "Getting the data", says how to obtain them. A deposited archive is fetched with

```bash
ARCHIVE_URL=<deposited archive> ./scripts/fetch_data.sh
```

which extracts it and then checks every file against `MANIFEST.sha256`, so a truncated download
fails loudly instead of quietly changing a number.

**Checkpoint.** `data/` has one directory per arm, and `data/<ARM>/split_ids.tsv` exists. If you
also have the upstream trees, `scripts/00_stage_data.sh` documents which upstream file went where;
on a machine that has only this package it is a no-op and you start at Stage 2.

**Restricted data.** The MESO NCARD cohort (n=56) is authorised for internal reporting only and is
**not** in this package. This audit must return nothing:

```bash
grep -rlE 'NCARD[ ,\t;]' inputs output data      # must print nothing
```

## STAGE 2 — ground zero: re-derive the panels

This is the stage that answers "does the method reproduce", as opposed to "does the arithmetic
reproduce".

```bash
./scripts/01_stage_scripts.sh                  # needs UPSTREAM=; skip if discovery/ is populated
./scripts/02_run_discovery.sh                  # every arm; or: ./scripts/02_run_discovery.sh LUSC COADREAD
$PYTHON scripts/09_featsel_new_arms.py         # CESC and SKCM had no selectors until this step
$PYTHON scripts/08_functional_new_arms.py      # DepMap/KEGG columns for the four later arms
$PYTHON scripts/03_verify.py                   # -> output/verification.tsv
```

`02_run_discovery.sh` builds a working directory per arm under `work/<ARM>/`, symlinks the large
read-only matrices, copies everything else (so a script's output cannot clobber a staged input),
rewrites two hardcoded absolute paths using `scripts/paths.map`, and runs the arm's own chain:

| slot | script matched by | what it does |
|---|---|---|
| 01 | `*build_train_matrix*.py` | assemble the arm's training matrix |
| 02 | `*4split_discovery*.py` | the four-way split discovery |
| 03 | `*bootstrap_stability*.py` | bootstrap stability selection |
| 04 | `*lasso_distill*.py` | distil to the deployed panel |
| 05 | `*train_validate*.py` | fit and validate on the train fold |
| 10 | `*featsel_benchmark*.py` | **the six FS methods** (LASSO-Cox, Univariate-Cox, Random-Forest, RFE, FBED, SES) |
| 20 | `*pathway4split_pipeline.py` | the Hallmark-seeded pathway arm |

Stages are matched by *function*, not by number prefix, because DLBC ships both `01_benchmark.py`
and `01_build_train_matrix.py` and a bare `01_*.py` glob picks the wrong one.

**Checkpoint — `output/verification.tsv`.** This diffs every recomputed gene list against the
frozen one. Expect **83 exact PASS, 7 Random-Forest non-determinism, 2 genuine differences**, and
the two genuine ones are **KIRC and DLBC**. `verify.py` asserts exactly this.

**What will not reproduce here, by construction:**

* **Random-Forest panels** are not deterministic — 7 rows come back `NONDET-RF`. Expected.
* **Four arms ship author-frozen deployed panels** — KIRC, LAML, MESO, SKCM
  (`AgainstRandom/output/deployed_canonical.tsv`, `source=frozen`). A re-run can produce a different
  panel for those arms; the shipped one is kept by author decision and pinned in Stage 4. Methods
  sections must say so. LGG's `ours-48` and CESC's `ours-25` are *not* in this category — both are
  the pipeline's own output and both re-derived exactly in the last full run.

## STAGE 3 — external scoring

```bash
$PYTHON AgainstRandom/code/run_ours_benchmark.py           # ~25 min
$PYTHON AgainstRandom/code/refresh_deployed_canonical.py   # seconds
```

Scores **every** panel in every arm on that arm's external cohorts: within-cohort quantile rank →
componentwise gradient boosting (300 estimators, lr 0.1, seed 42) fitted on the TCGA train fold →
C, 36-month AUC, HR per SD, Cox p. A panel gene absent from a cohort matrix is imputed at rank 0.5.

Writes `AgainstRandom/output/scored_all.tsv`. This must run **before** Stage 4: MESO's cross-arm
row is read from it, and so is the deployed-panel pinning.

`refresh_deployed_canonical.py` then makes `deployed_canonical.tsv`'s `ext_C` match the scores just
written. **It does not change which panel an arm ships** — `panel`, `n_genes` and `source` are author
decisions and are left alone; only `ext_C` and `p_vs_random` are recomputed. Without this the table's
C is a frozen literal that silently drifts from `scored_all.tsv` (DLBC read 0.6607 against a
regenerated 0.6461), and the canonical dissociation then compares a stale deployed value against
corrected comparators.

Two rules applied here and inherited by everything downstream:

* **Internal cohorts are excluded.** An arm's own TCGA data is training material, whether labelled
  `TCGA-unseen`, `held-out`, or `TCGA-<ARM>`. MESO, DLBC and LAML use the last spelling.
* **No cohort-quality gate is applied here.** This table is what the gate is computed *from*, so
  gating it would be circular. `KIRC/GSE29609` is present here and removed downstream.

## STAGE 4 — cross-arm assembly

```bash
$PYTHON scripts/05_assemble_crossarm.py     # -> output/pathway4split_crossarm.tsv
$PYTHON scripts/06_final_table.py           # -> output/ours_vs_pathway_rank.{tsv,md}
$PYTHON scripts/07_per_cancer_tables.py     # -> output/per_cancer_full_tables.md
```

Four rules fire here, and each one prints when it does — none is silent:

1. **Cohort-quality gate.** An external cohort whose *median* C across the whole panel field is
   below 0.50 is measuring platform, not prognosis, and is dropped. Only `KIRC/GSE29609` fails
   (median C 0.379). It moves KIRC's deployed panel from 0.598 to 0.730, so quote the gate with the
   number. Logged to `output/excluded_cohorts.tsv`.
2. **Redundant-disease exclusion — the analysis set is 19 cancers, not 21.** `TARGET_ALL`
   duplicates `ALL` exactly (same panel, same MP2PRT cohort, identical C: one measurement counted
   twice) and `GBM` duplicates `LGG` as glioma with a fifth of the external evidence.
3. **Superseded panels.** `MESO/BIRC5+CEP55+OXTR`, `MESO/ours-13`, `MESO/ours-27` are withdrawn by
   author decision — the deployed MESO panel is `BIRC5+CEP55`, and the 3-gene variant is that panel
   plus one gene.
4. **Panel classes.** `focus` is MESO's label for *our own* candidate panels and maps to
   `deployed`, not `published`. `pathway4split` (unhyphenated, MESO's spelling) maps to
   `pathway-4split`.
5. **The canonical deployed panel is pinned** from `deployed_canonical.tsv`. Four arms ship a panel
   fixed by author decision, and it is **not** the one a name-based scan picks up:

   | arm | ships | the scan would have picked |
   |---|---|---|
   | KIRC | `ours-deployed25` | it, plus a second row `ours-KIRC` |
   | LAML | `ours-LAML-H` (herold branch) | `ours-LAML` (TCGA-trained) — 0.585 vs 0.565 |
   | MESO | `BIRC5+CEP55` | `ours-13` |
   | SKCM | `ours-25 (MS panel)` | `ours-25` — a *different* 25-gene panel, 0.600 vs 0.571 |

   LGG and CESC are also pinned, to `ours-48` and `ours-25`, but those are the pipeline's own output
   (`source=pipeline`), not author decisions.
6. **Scored panels missing from an arm's frozen table are added back.** `09_featsel_new_arms.py`
   derives all six selectors for CESC and SKCM and `run_ours_benchmark.py` scores them, but those
   arms' frozen tables predate that step and carry published panels only — so both arms were ranking
   against a published-only pool. All 19 arms now have all six selectors. The step only ADDS, so no
   existing number moves, and it never adds pathway rows (each arm gets its pathway panel from a
   dedicated step, and adding another duplicates the same panel under a second label).

**Checkpoint.** 19 arms, 249 panels + 5 null controls. Every arm has all six selectors, exactly one
deployed panel, and no duplicate pathway rows. MESO shows 15 panels (6 published, 6 FS, 1 deployed,
2 pathway) with `BIRC5+CEP55` at external C **0.693** — the same value `deployed_canonical.tsv`
carries. Class totals: 19 deployed, 114 FS, 87 published, 24 pathway.

## STAGES 5–8 — the downstream analyses

Run them in this order; each is independent of the others but all depend on Stage 4.

```bash
# 5  clinical added value, out of cohort -- see STAGE 5b below, this is the clinical headline
$PYTHON scripts/12_build_brca_cohorts.py
$PYTHON clinical/code/00_curate_covariates.py
$PYTHON clinical/code/01_curate_supplements.py
$PYTHON clinical/code/02_external_clinical.py
$PYTHON clinical/code/03_paired_external.py
$PYTHON clinical/code/04_incremental_value.py

# 6  capacity control -- is the advantage just panel size?   (~40 min)
$PYTHON scripts/10_score_meanzrank.py
$PYTHON scripts/11_capacity_check.py

# 7  the accuracy <-> biology dissociation
$PYTHON dissociation/scripts/01_dissociation.py          # field-wide correlation test
$PYTHON dissociation/scripts/02_threshold_sweep.py       # DepMap cutoff sensitivity
$PYTHON AgainstRandom/code/biology_all_panels.py         # 3 biology axes, all panels
$PYTHON AgainstRandom/code/deployed_vs_each_selector.py
$PYTHON dissociation/scripts/03_canonical_dissociation.py

# 8  the random-panel null and the stability module        (~1 h)
$PYTHON AgainstRandom/code/run_survmarker.py
$PYTHON AgainstRandom/code/run_random_control.py            # ~50 min; SKIP_NULL=1 reuses the shipped table
$PYTHON AgainstRandom/code/refresh_deployed_canonical.py    # fills p_vs_random
( cd biology_calibrated && ./run.sh )
( cd decoupling_mechanism && ./run.sh )     # steps 01-04, ~5 min (04 reads the 430 MB DepMap matrix)
( cd stability && ./run.sh )
$PYTHON stability/scripts/03_bootstrap_ci.py
```

**The random null is size-matched to the canonical deployed panel**, read from
`deployed_canonical.tsv` — 50 draws per arm from that arm's own top-1,000-by-training-variance
pool, scored through the identical protocol. Two consequences worth knowing before you read the
output: 50 draws caps p-value resolution at 0.02, so `p = 0.00` means "better than all 50" and not
a precise value; and the draw size matters, so an arm whose canonical panel is large gets a
correspondingly stronger null.



## STAGE 5b — does the panel add anything to a clinical model?

The first question a clinical reader asks, and the headline result for a clinical-genomics journal.
Panel frozen on the TCGA train fold, applied to an external cohort with **nothing refitted**;
ΔC = C(clinical + panel) − C(clinical alone).

```bash
$PYTHON scripts/12_build_brca_cohorts.py        # METABRIC + SCAN-B adapters
$PYTHON clinical/code/00_curate_covariates.py   # age/stage/grade from 31 GEO series matrices
$PYTHON clinical/code/01_curate_supplements.py  # 2 more from series-level supplements
$PYTHON clinical/code/02_external_clinical.py   # the per cohort x panel models   (~3-5 min)
$PYTHON clinical/code/03_paired_external.py
$PYTHON clinical/code/04_incremental_value.py   # the decisive table
```

**Checkpoint — `clinical/output/incremental_value.md`.** Expected, on the **stage-adjusted** subset:

| panel class | cohorts | C clinical | C clinical + panel | ΔC | % LR-significant |
|---|--:|--:|--:|--:|--:|
| deployed (ours) | 20 | 0.6471 | 0.6846 | **+0.0375** | 55% |
| published | 19 | 0.6599 | 0.6809 | +0.0210 | 37% |
| six FS methods | 20 | 0.6471 | 0.6705 | +0.0234 | 46% |
| pathway-seeded | 16 | 0.6565 | 0.6737 | +0.0172 | 25% |

`verify.py` check 16 asserts these, so a colleague gets a hard pass/fail rather than having to eyeball
the numbers.

**THE TRAP, and why the guide labours it.** Only 20 of the 31 external cohorts carry **stage**; the
other 11 have an age- or grade-only clinical baseline, which is far easier to improve on. Pooling all
31 nearly doubles the apparent gain — deployed ΔC **+0.0515 pooled vs +0.0375 stage-adjusted**. The
stage-adjusted figure is the one to report; `verify.py` checks both, precisely so the pooled number
cannot quietly become the headline.

**The result that matters most is negative.** Paired *within cohort*, the deployed panel does **not**
add significantly more than published signatures once stage is in the model:

| comparison (stage-adjusted) | cohorts | mean diff | ours ahead | p |
|---|--:|--:|:--:|--:|
| deployed − mean published | 19 | +0.0086 | 11/19 | **0.29** |
| deployed − mean FS-method | 20 | +0.0141 | 13/20 | 0.083 |
| deployed − mean pathway-seeded | 16 | +0.0143 | 10/16 | 0.32 |

Pooling all 31 cohorts *does* make the published comparison significant (+0.017, 21/30, p = 0.006) —
which is exactly the artefact the stage split exposes. **Report the stage-adjusted, non-significant
result.**

**Where the gain concentrates.** Stage-adjusted, deployed panel, by arm: PAAD +0.131 (clinical C only
0.498), HNSC +0.095, CESC and LUAD +0.066 — against BLCA +0.004 (clinical C already 0.734) and
COADREAD +0.007. A signature is worth adding where staging is uninformative, not everywhere.

**Coverage.** 33 cohorts pass entry (≥50 samples, ≥20 events, ≥1 usable covariate) across 16 arms,
11,076 patients, 3,826 events; 20 of them stage-adjusted, 11 arms, 2,629 events. Three cohorts are
deliberately uncovered because their clinical data exists only in a journal supplement — named, not
guessed, in `clinical/RESULTS.md`.

## STAGE 8b — the mechanism: *why* accuracy and biology decouple

`dissociation/` establishes **that** external C is uncorrelated with cell-intrinsic biology.
`decoupling_mechanism/` asks **why**, and is the part a reviewer will press hardest on.

```bash
cd decoupling_mechanism && ./run.sh          # or run the four steps individually:
python scripts/01_panel_loadings.py          # panel risk score vs stromal / immune / proliferation
python scripts/02_mediation.py               # H1 vs H2, loading quartiles
python scripts/03_mechanism_strength.py      # bootstrapped mediation + matched-C pair test
python scripts/04_selective_dependency.py    # common-essential vs selective dependency  (~2 min)
```

Step 04 needs `../reference/depmap/CRISPRGeneEffect.csv` (staged by Stage 1); `run.sh` skips it with
a message if that file is absent.

**Checkpoints.** Four results, in the order they should be read:

| step | output | what it should say |
|---|---|---|
| 01 | `panel_loadings_by_kind.tsv` | every panel class loads on **proliferation** more than stroma/immune — published most of all (0.272 vs 0.035). The microenvironment explanation **fails**. |
| 02 | `mediation.tsv` | dependency tracks proliferation loading (ρ = +0.383 within-arm z, p = 1e-05) while C does not (ρ = −0.122, p = 0.18) |
| 03 | `mechanism_strength.tsv` | matched-C pairs: ρ(Δloading, Δfrac_dep) = **+0.459**, p = 3e-14. The bootstrapped mediation is **null** — every CI straddles zero. |
| 04 | `selective_dependency.tsv` | the effect survives on **selective** (non-housekeeping) dependencies: ρ = +0.321, p = 0.0015; matched pairs 43/61, p = 3e-05 |

**Two results here are negative and must not be dropped.** The microenvironment hypothesis (step 01)
fails, and the formal mediation (step 03) does not survive a cluster bootstrap over arms — indirect
effect −0.044, 95% CI [−0.184, +0.064], with only 9 arms carrying enough panels to estimate it. The
"loading explains 21% of the decoupling" phrasing in earlier versions of `MECHANISM.md` is
**withdrawn**; do not quote a proportion mediated.

**Coverage is the honest limit.** Steps 03–04 run on 8–11 of the 19 arms, because step 01 needs a
held-out set big enough to score a risk correlation and several arms are too small. Per-arm loadings
are noisy and should not be quoted individually; the pooled and within-arm-z estimates carry the
result.

**One number worth taking away even if you skip the rest:** 70% of all DepMap dependency calls in
this package are **common-essential** — housekeeping genes required by any dividing cell line. The
`frac_dep` column, including in the "biologically hollow" claim, is mostly not selective
vulnerability.


## STAGE 8c — selection stability, from ground zero

The one axis where the deployed panel has an exceptionless result, and the one with a control that
qualifies it. `stability/STABILITY.md` is the full write-up; this is the pipeline.

```bash
cd stability

# 1. headline from the frozen per-arm tables                       (seconds)
./run.sh

# 2. GROUND ZERO -- recompute every arm's Phi from the expression matrices
#    ~5-15 min per arm x 16 arms. Writes work dirs, never touches data/.
./run.sh --ground-zero
./run.sh --ground-zero LUSC DLBC        # or a couple of arms

# 3. bootstrap CIs on both deltas                                  (seconds)
python scripts/03_bootstrap_ci.py

# 4. THE CONTROL -- rivals given the identical aggregation         (~10 min on 48 cores)
NPROC=48 B_AGG=60 SELECTORS="LASSO-Cox,SES,FBED" python scripts/04_aggregated_rivals.py
```

Step 4 is **not** part of `run_all.sh`; run it deliberately.

**Checkpoints.**

| step | output | what it should say |
|---|---|---|
| 1 | `output/stability_headline.md` | ours most stable in **16/16**, Φ 0.66–0.89 vs rivals 0.40–0.63 |
| 2 | `output/stability_reproduction.tsv` | **16/16 REPRODUCES**, 13 arms exact, max \|Δ\| = 0.003 (BRCA) |
| 3 | `../output/bootstrap_ci.md` | ΔΦ **+0.302** [+0.253, +0.345], 16/16, p=1.5e-05; ΔC +0.008 [−0.004, +0.022], 10/19 |
| 4 | `../output/aggregated_rivals.md` | ours leads in **4–6 of 16**, median Δ −0.018 to −0.022 |

**Step 2 is the cleanest reproduction in the package** — cleaner than the accuracy tables. If a
referee asks whether the stability result survives re-derivation from raw expression, this is the
answer: 13 of 16 arms land on the frozen value exactly, and the three that move do so in the third
decimal.

**Step 4 is not bit-reproducible.** Three runs at the identical config have given 4/16, 5/16 and
6/16. The drift is confined to arms sitting at Δ ≈ 0 — **BLCA** (0.000) and **MESO** (−0.002) — which
flip; eight arms are bit-identical and nothing with a real margin moves. So:

* quote **"4–6 of 16"**, never a single figure
* never cite BLCA or MESO individually from this test
* the frozen published result ships as `../output/aggregated_rivals.{tsv,md}`; independent re-runs as
  `aggregated_rivals.rerun{,2}.{tsv,md}`. `verify.py` checks the frozen one and prints each re-run's
  divergence as a `[NOTE]`.

**Read steps 1 and 4 together.** Step 1 alone ("most stable in 16/16") is the claim a referee will
take apart, because step 4 — the refutation — ships in this repository. The defensible statement is
that bootstrap aggregation delivers the reproducibility gain and is **selector-agnostic**, not that
our selector is better.

## STAGE 9 — acceptance test

```bash
$PYTHON verify.py
```

15 checks, each comparing a regenerated file against the number quoted in `RESULTS_SUMMARY.md`.
Exit status is 0 only if all pass.

### What you will and will not match — read this before reporting a mismatch

| you run | expected | why |
|---|---|---|
| `./run_all.sh` (assembly) | **`15/15 checks pass`** | no panel is re-derived, so every number is deterministic |
| `./run_all.sh --ground-zero` | **`15/15 checks pass`** | `KEEP_RF=1` is the default here — the other five selectors are still fully re-derived |
| `KEEP_RF=0 ./run_all.sh --ground-zero` | **6/15**, and that is *not* a failure | your machine's Random-Forest panels are used instead of the shipped ones |

Two analyses outside `run_all.sh` are also not bit-reproducible and are documented where they live:
`stability/scripts/04_aggregated_rivals.py` (Stage 8c — three runs gave 4/16, 5/16, 6/16) and
Random-Forest panel selection itself (Stage 2 — the `NONDET-RF` rows).

**Random-Forest is the whole of the difference.** `RandomSurvivalForest` is seeded
(`random_state=42`) and reproduces perfectly on one machine — two consecutive runs here give
identical panels — but it does **not** reproduce across environments. That is what the `NONDET-RF`
rows in `output/verification.tsv` have always meant.

It matters more than its one-panel-in-one-arm size suggests, because the dissociation reduces each
comparator class to its **mean**. One changed Random-Forest list in one arm (UVM) moved:

* **6 of 16** rows of the canonical dissociation — e.g. deployed vs FS external C
  +0.0294 → +0.0296, p 0.0053 → 0.0046
* **5 of 15** field-wide values — e.g. KEGG-support Spearman +0.020 → +0.031

Every difference was in the **3rd–4th decimal and no verdict changed**: same 3/8 and 2/8 Holm
survivors, same signs, same significance calls, same 11 of 19. The arms metrics table, every rank,
and the ground-zero panel re-derivation itself are **unaffected** — those reproduce exactly either
way (verified: 0 of 249 cross-arm rows differ on any metric column).

So run it with the default to check the published numbers, and with `KEEP_RF=0` if you want to see
what your own environment's Random-Forest does. They answer different questions and neither is more
correct.

`RESULTS_SUMMARY.md` was revised on 2026-08-12 to the corrected numbers; the pre-revision copy is
`expected/RESULTS_SUMMARY.pre_revision_20260812.md`, and every changed expectation in `verify.py`
records its previous value in a trailing comment. The checks cover the headline ranked table, the per-cancer
tables, the by-kind biology means, the size-calibrated nulls, the field-wide dissociation, the
stability reproduction, the bootstrap CIs, the fair like-for-like test, the ground-zero panel
reproduction, the canonical dissociation table, the mean-vs-best selector block, and the
random-panel null.

---

## What is deliberately not reproducible

State these in the Methods rather than discovering them in review.

| item | why | what to do |
|---|---|---|
| `stability/scripts/04_aggregated_rivals.py` | not deterministic — a re-run on the same machine moved Φ by up to 0.015 and flipped MESO, taking the headline from 4/16 to 5/16 | `run_all.sh` skips it; the frozen result and an independent re-run both ship. Quote **4–5 of 16**, never 4/16, and never cite MESO individually from this test |
| Random-Forest panel selection | stochastic | 7 `NONDET-RF` rows in `verification.tsv` are expected |
| KIRC and SKCM deployed panels | fixed by author decision | `source=frozen` in `deployed_canonical.tsv`; a re-run gives a different panel |
| `p = 0.00` in the random null | 50 draws | raise `N_RAND` to 500 before submission |
| ALL / TARGET_ALL absolute C | the MP2PRT matrix carries ~1,035 genes, not the transcriptome, so panel genes outside it are imputed at rank 0.5 | within-arm comparisons stay fair; 0.586 there does not mean what 0.586 means in BRCA |

## One-command shortcuts

```bash
./run_all.sh                  # Stages 3-9 from the frozen panels        (~1.5 h)
./run_all.sh --ground-zero    # Stages 2-9, the full thing               (hours)
./run_all.sh --ground-zero LUSC COADREAD    # ground zero for named arms only
```

Either mode ends by running `verify.py`. `run_all.sh` sends the mixed-model convergence warnings to
`output/run_all.stderr.log` rather than the screen — they are expected (several arms have few
panels), and a real failure still stops the script.

## If a number comes out different

Work down this list before concluding the pipeline is broken.

1. **Which table did the remembered number come from?** This package's tables and the meanZ+rank
   tables are different analyses on purpose and do not agree. Tell them apart by the published
   panels' gene counts: here they carry full literature sizes, meanZ+rank intersects with the
   expression matrix first.
2. **Is it MESO, DLBC or LAML?** Those three arms label their own TCGA cohort `TCGA-<ARM>`. Any
   number computed before that was treated as internal is inflated.
3. **Is it an arm count?** The analysis set is **19**. `inputs/` has 21 directories. A denominator
   of 21 means something skipped the redundancy rule.
4. **Is it LGG or MESO in the random null?** Both are sensitive to the draw size, which comes from
   `deployed_canonical.tsv`.
5. **Did `data/` verify against `MANIFEST.sha256`?** A truncated matrix changes numbers silently.
