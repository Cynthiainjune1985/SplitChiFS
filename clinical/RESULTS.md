# Clinical added value, out of cohort

Does the panel add anything over stage and age, in a cohort sharing no patients, platform,
country or era with the training data? Scored by CGB-on-rank frozen on the TCGA train fold —
the package's primary model — with nothing refitted externally.

Run order: `00_curate_covariates.py` → `01_curate_supplements.py` → `02_external_clinical.py`
→ `03_paired_external.py`

## Coverage

| source | cohorts |
|---|---|
| curated from GEO series matrices (step 00) | 31 |
| curated from GEO series-level supplements (step 01) | 2 — LIHC GSE14520, STAD GSE15459 |
| built from native formats (`scripts/12_build_brca_cohorts.py`) | 2 — METABRIC, SCAN-B |
| **entering the analysis** (≥50 samples, ≥20 events, ≥1 usable covariate) | **33, across 16 arms — 11,076 patients, 3,826 events** |
| **of which stage-adjusted** | **20 cohorts, 11 arms, 2,629 events** |

### The two supplement recoveries

Both came from the GEO **series-level supplementary directory**, which carries the same
accession as the series matrix, so provenance is as good as any other cohort here.

| cohort | file | n | age | stage |
|---|---|--:|--:|--:|
| LIHC GSE14520 | `GSE14520_Extra_Supplement.txt.gz` (Roessler 2010) | 221 | 100% | 99% |
| STAD GSE15459 | `GSE15459_outcome.xls` (Ooi 2009) | 192 | 100% | 100% |

### Three cohorts remain uncovered, deliberately

Their clinical data exists only in a journal supplement — a PDF or publisher-hosted
spreadsheet behind a different citation. Fetching that is not reproducible from this package
and transcribing it by hand is not auditable, so they are named rather than guessed:

* **OV GSE26712** — Bonome 2008, *Cancer Res*. Its series matrix does carry `surgery outcome`
  (optimal / suboptimal debulking), a genuine ovarian prognostic factor. It is **not** used:
  every other cohort's clinical model is age/stage/grade, and substituting a different
  covariate would make this cohort's ΔC incomparable with the rest.
* **PAAD GSE71729** — Moffitt 2015, *Nat Genet*, suppl. table S1.
* **STAD GSE62254** — Cristescu 2015, *Nat Med* (ACRG), suppl. appendix.

### METABRIC and SCAN-B, recovered

These two were absent from an earlier run for a purely mechanical reason: they ship
covariates and expression, but the expression arrives as a cBioPortal matrix and a GEO CSV
rather than the `expr_symbol.tsv` + `clinical_os.tsv` pair the loader reads.
`scripts/12_build_brca_cohorts.py` converts both; `_arm_io.load_arm` now also accepts a
gzipped matrix, because uncompressed they are ~3 GB of text.

| cohort | samples | events | covariates |
|---|--:|--:|---|
| METABRIC | 1,979 | 1,143 | age + stage + grade — **enters the stage-adjusted stratum** |
| SCAN-B GSE96058 | 3,409 | 353 | age + grade (stage not recorded) |

Together they more than double the evidence base: 2,330 → 3,826 events, and the
stage-adjusted stratum goes from 19 cohorts to 20 with 2,629 events.

## Result

| class | rows | cohorts | C(clinical) | C(panel) | C(both) | ΔC | % LR-significant |
|---|--:|--:|--:|--:|--:|--:|--:|
| deployed | 30 | 29 | 0.648 | 0.625 | 0.693 | **+0.0452** | 63.3 |
| pathway-4split | 30 | 26 | 0.642 | 0.603 | 0.680 | +0.0381 | 50.0 |
| FS-method | 174 | 29 | 0.647 | 0.604 | 0.682 | +0.0355 | 57.5 |
| published | 148 | 32 | 0.652 | 0.593 | 0.680 | +0.0280 | 45.9 |

Paired within cohort, each class reduced to its MEAN panel:

| comparison | pooled (33 cohorts) | **stage-adjusted (20)** | no-stage (13) |
|---|---|---|---|
| deployed vs published | +0.0153, **p=0.0056** | +0.0038, p=0.43 | +0.0331, **p=0.0029** |
| deployed vs FS-method | +0.0099, **p=0.0080** | +0.0088, p=0.18 | +0.0117, **p=0.0098** |
| pathway vs published | −0.0003, p=0.78 | −0.0067, p=0.63 | +0.0100, p=0.23 |
| FS-method vs published | +0.0069, p=0.19 | −0.0025, p=0.96 | +0.0214, p=0.067 |

The Wilcoxon above is a **cohort-level** test — every cohort is one paired observation, so
METABRIC's 1,143 events count exactly as much as a 21-event cohort. That is the right default
for a pan-cancer claim, but it means adding large cohorts cannot move it. The event-weighted
mean difference, bootstrapped 10,000× over cohorts, is reported beside it in
`external_paired.tsv`. Stage-adjusted:

| comparison | unweighted | event-weighted (2,629 events) | 95% CI |
|---|--:|--:|---|
| deployed vs published | +0.0038 | **+0.0018** | [−0.0075, +0.0075] |
| deployed vs FS-method | +0.0088 | **+0.0038** | [−0.0003, +0.0128] |
| FS-method vs published | −0.0025 | −0.0011 | [−0.0154, +0.0045] |

## Reading

**Every class adds real prognostic information over stage and age, out of cohort**, in half or
more of cohorts individually. That is the claim this module was built to test and it holds.

**The pooled significance is produced entirely by the no-stage stratum.** deployed-vs-published
is p=0.0056 pooled and p=0.43 once stage is in the model; deployed-vs-FS is p=0.0080 pooled
and p=0.18 stage-adjusted. In the 13 cohorts where stage was never recorded, both reach
p<0.01. The reason is mechanical: ΔC against a weaker baseline is larger (deployed averages
+0.064 there against +0.029 where stage is present), so pooling lets the weakly-annotated
cohorts carry the result. **Quote the stage-adjusted column.**

**Two rounds of curation were run specifically to move the stage-adjusted result, and neither
did.** Step 01 recovered two well-annotated supplement cohorts (413 patients, 180 events, ~100%
stage) and took the stratum from 18 to 19 cohorts. `12_build_brca_cohorts.py` then added
METABRIC — 1,143 events, the largest cohort in the package — taking it to 20 and more than
doubling the stage-adjusted event count. deployed-vs-published moved from p=0.50 to p=0.43.

Weighting by events, so those 1,143 actually count, moves the estimate the *other* way: the
stage-adjusted deployed-vs-published difference **shrinks** from +0.0038 to +0.0018 with a CI
symmetric about zero. The largest, best-annotated cohort in the package pulls the gap toward
nothing.

That is now a well-powered null rather than an underpowered one, and it should be stated as a
result: **once stage and age are in the model, the panel classes do not separate out of
cohort.** The closest comparison is deployed-vs-FS, weighted +0.0038, CI [−0.0003, +0.0128] —
touching zero. Further curation is not the answer; there is no remaining cohort of METABRIC's
size, and METABRIC did not change the conclusion.

**Scorer dependence, again.** Under meanZ+rank the same deployed-vs-FS comparison is +0.0026,
p=0.39 pooled. Under CGB it is +0.0105, p=0.008. The pooled result flips with the scorer; the
stage-adjusted result is non-significant under both. This is the same fragility the main
benchmark shows for deployed-vs-FS and is a further reason to lead with deployed-vs-published,
which is stable across scorers.
