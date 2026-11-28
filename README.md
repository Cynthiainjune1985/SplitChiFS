# SplitChiFS: code and sample index for the benchmark of prognostic gene panels

This repository reproduces a benchmark of transcriptomic prognostic gene panels in 19 cancers. One
leakage-controlled discovery pipeline (SplitChiFS) derives a gene panel per cancer from a training
fold. That panel, a pathway-seeded variant, six standard feature selectors and published signatures
are then scored through one frozen model on external cohorts. They are compared with random gene
sets, with clinical variables and with biological annotation.

It holds the code, the cohort and sample-ID index, and the result tables the paper reports. It holds
no expression data, clinical data or per-patient values; [Getting the data](#getting-the-data) says
how to obtain them.

## What is here

| Path | Contents |
|---|---|
| `ids/COHORT_INDEX.tsv` | Every cohort: cancer, role (training, held-out or external), source database, accession, size, URL |
| `ids/splits/<CANCER>.tsv` | The discovery samples of each cancer and their fold: `train`, or `unseen` (held out) |
| `ids/external/<CANCER>__<COHORT>.tsv` | The samples of each external validation cohort |
| `discovery/<CANCER>/` | The per-cancer pipeline: training matrix (01), four-split chi-square screen (02), bootstrap stability (03), LASSO-Cox distillation (04), model training and validation (05, 06), the six standard selectors and the pathway-seeded variant |
| `scripts/` | The drivers that `run_all.sh` calls, in numbered order |
| `AgainstRandom/`, `clinical/`, `dissociation/`, `biology_calibrated/`, `decoupling_mechanism/`, `stability/` | The analysis modules |
| `reviewerpush/02_logrank_screen/` | A log-rank screen in place of the chi-square screen, and landmarks fixed by rule |
| `reviewerpush/03_patient_level_ci/` | Bootstrap intervals that resample patients as well as cancers |
| `manuscript/code/` | `make_figures.py` and `make_tables.py`: Figures 1–8, Tables 1–6 and Additional file 1 |
| `data_preparation/` | Scripts that downloaded and built cohorts; in the original layout they sit inside `data/` |
| `inputs/`, `Rep/`, `expected/` | Frozen per-cancer results (panels and their scores) from which the cross-cancer tables are built, reference gene lists, and a snapshot of expected outputs |
| `output/`, each module's `output/`, `manuscript/tables/` | The results as reported. Re-running the code overwrites them, so `git diff` shows what changed |
| `RESULTS_SUMMARY.md` | Every reported number; `verify.py` checks the outputs against it |
| `REPLICATION.md` | Stage-by-stage notes; read it before reporting a mismatch |
| `DATA_AVAILABILITY.md` | The source and accession of every cohort |
| `MANIFEST.sha256` | The sha256 of every file under `data/`, `reference/` and `external/` that the reported numbers were computed from |

Two of the 21 cancer folders under `discovery/` are not in the analysis: `TARGET_ALL` duplicates
`ALL`, and `GBM` duplicates `LGG` as glioma. Both are excluded in one place, `EXCLUDE_ARMS` in
`scripts/_arm_io.py`.

## Environment

```bash
conda env create -f environment.yml -n mpm
conda activate mpm
```

Every script uses `$PYTHON` when it is set, and otherwise the `python3` (or `python`) on `PATH`. The
results depend on the versions of scikit-survival, lifelines and NumPy, which `environment.yml` pins.
Stages 02 and 03 of the discovery use PyTorch, on a CUDA GPU when one is available.

If the executable bits were lost in transfer:

```bash
chmod +x run_all.sh verify.py scripts/*.sh */run.sh stability/scripts/*.sh reviewerpush/02_logrank_screen/code/run_arm.sh
```

## Reproducing the results

### 1. Check the reported numbers (no data needed)

```bash
python verify.py
```

This checks the outputs in this repository against every number quoted in `RESULTS_SUMMARY.md` (18
checks) and needs pandas only.

### 2. Regenerate every result from the frozen per-cancer results

Needs `data/`, `reference/` and `external/`.

```bash
./run_all.sh                 # about 2 h; SKIP_NULL=1 reuses the shipped random-gene null (about 1 h)
```

This rebuilds the cross-cancer tables, scores every panel on every external cohort, and runs every
analysis, including the 500-draw random-gene null. It ends by running `verify.py`.

### 3. From the beginning

Needs the same data, and a GPU for the discovery stages.

```bash
./run_all.sh --ground-zero   # hours to days
```

This first re-derives every panel from the expression matrices and checks it against the frozen one
(`scripts/03_verify.py`, written to `output/verification.tsv`), then runs step 2. Then come the
reviewer analyses and the paper's figures and tables:

```bash
cd reviewerpush/02_logrank_screen
for a in $(ls ../../discovery | grep -vxE 'GBM|TARGET_ALL'); do
  code/run_arm.sh chi2 $a; code/run_arm.sh logrank $a      # about 3-25 min per cancer, GPU for stages 02-03
done
python code/landmark_provenance.py                         # landmark balance per cancer; writes output/landmark_jobs.txt
xargs -n 2 code/run_arm.sh < output/landmark_jobs.txt      # the 20 re-runs with landmarks fixed by rule
python code/compare.py
python code/compare_landmarks.py

cd ../03_patient_level_ci
python code/01_score_patients.py                           # per-patient scores (about 5 min)
python code/02_bootstrap_accuracy.py                       # discrimination intervals
python code/03_bootstrap_clinical.py                       # clinical intervals (30-60 min on 40 cores)

cd ../../manuscript/code
python make_figures.py                                     # -> manuscript/figures/Fig1-8.png and .pdf
python make_tables.py                                      # -> manuscript/tables/Table1-6.tsv, manuscript/Additional_file_1.xlsx
```

Table 1 and Figure 1 count external patients from the per-patient scores of step `01_score_patients.py`,
so the figure and table scripts run last.

## Where each table and figure comes from

| Paper | Files read by `manuscript/code/` | Written by |
|---|---|---|
| Table 1 | `ids/COHORT_INDEX.tsv`; `landmark_provenance_balance.tsv`; per-patient scores | `scripts/21_export_ids.py`; `reviewerpush/02_logrank_screen/code/landmark_provenance.py`; `reviewerpush/03_patient_level_ci/code/01_score_patients.py` |
| Table 2 | `accuracy_ci.tsv` | `reviewerpush/03_patient_level_ci/code/02_bootstrap_accuracy.py` |
| Table 3 | `dissociation/output/canonical_dissociation_holm.tsv` | `dissociation/scripts/03_canonical_dissociation.py` |
| Table 4 | `clinical_ci.tsv`; `clinical/output/incremental_value.tsv` | `reviewerpush/03_patient_level_ci/code/03_bootstrap_clinical.py`; `clinical/code/04_incremental_value.py` |
| Table 5 | `headline_with_logrank_per_arm.tsv`; `landmark_rules_headline_per_arm.tsv` | `reviewerpush/02_logrank_screen/code/compare.py`; `compare_landmarks.py` |
| Table 6 | `AgainstRandom/output/deployed_canonical.tsv` (the rest of the table is text in `make_tables.py`) | `AgainstRandom/code/refresh_deployed_canonical.py`, after `run_random_control.py` |
| Figure 1 | `deployed_canonical.tsv`; `AgainstRandom/output/scored_all.tsv`; per-patient scores; `landmark_provenance_balance.tsv` | `AgainstRandom/code/run_ours_benchmark.py` and the scripts above |
| Figure 2 | `random_control_draws.tsv`; `deployed_canonical.tsv`; `scored_all.tsv`; `accuracy_ci.tsv` | `AgainstRandom/code/run_random_control.py` and the scripts above |
| Figure 3 | `random_control_draws.tsv`; `random_control_by_class.tsv`; `deployed_canonical.tsv` | `AgainstRandom/code/run_random_control.py` |
| Figure 4 | `canonical_dissociation.tsv`; `output/pathway4split_crossarm.tsv`; `accuracy_per_arm.tsv` | `dissociation/scripts/03_canonical_dissociation.py`; `scripts/05_assemble_crossarm.py`; `02_bootstrap_accuracy.py` |
| Figure 5 | `decoupling_mechanism/output/` | `decoupling_mechanism/run.sh` |
| Figure 6 | `clinical/output/external_clinical.tsv`; `clinical_ci.tsv` | `clinical/code/02_external_clinical.py`; `03_bootstrap_clinical.py` |
| Figure 7 | `stability/output/stability_reproduction.tsv`; `output/aggregated_rivals.tsv` | `stability/run.sh`; `stability/scripts/04_aggregated_rivals.py` |
| Figure 8 | `external.tsv`; `summary.tsv`; `headline_with_logrank_per_arm.tsv`; `landmark_rules_headline_per_arm.tsv` | `compare.py`; `compare_landmarks.py` |
| Additional file 1 | S1 `scored_all.tsv`; S2 `pathway4split_crossarm.tsv`; S3 the deployed panels' genes; S4 `accuracy_per_arm.tsv`; S5 `random_control.tsv`; S6 `external_clinical.tsv`; S7 `external.tsv`; S8 `landmark_rules_external.tsv`; S9 `landmark_provenance_balance.tsv`; S10 `stability_reproduction.tsv` | the scripts above |

The files named without a folder are under `reviewerpush/02_logrank_screen/output/`,
`reviewerpush/03_patient_level_ci/output/` or `AgainstRandom/output/`.

## What will not reproduce bit for bit

- **Random survival forest.** It is seeded, but its panels differ between environments. With
  `KEEP_RF=1`, the default in `run_all.sh`, ground zero keeps the shipped random-forest panels and
  re-derives the other five selectors; `KEEP_RF=0` uses the forest of the current machine.
- **Panels that do not re-derive exactly.** `scripts/03_verify.py` compares every re-derived panel
  with the frozen one; `RESULTS_SUMMARY.md` names the two that differ (DLBC and KIRC), and `verify.py`
  checks that no other does.
- **`stability/scripts/04_aggregated_rivals.py`** is not deterministic and `run_all.sh` does not run
  it. Its reported result ships in `output/aggregated_rivals.*`, beside an independent re-run in
  `*.rerun.*`. Run it by hand, for example
  `cd stability && NPROC=48 B_AGG=60 SELECTORS="LASSO-Cox,SES,FBED" python scripts/04_aggregated_rivals.py`.
- **`landmark_provenance.py`** reproduces the shipped `landmark_provenance_balance.tsv` in every
  cell but one: for MESO it reports the pathway-seeded pipeline's 18-month landmark, where the
  shipped table has `-`.
- **Package versions.** `environment.yml` pins them because the survival models changed numerically
  between releases.

## Getting the data

Running steps 2 and 3 needs three folders beside the code:

| Folder | Size | Contents |
|---|---|---|
| `data/` | 15 GB | Per cancer: expression (log2 TPM), survival, the split, candidate pools and panels; the external validation cohorts under `data/<CANCER>/{external_data,external,external_recovered}/` |
| `reference/` | 410 MB | DepMap `CRISPRGeneEffect.csv` and `Model.csv`; Hallmark (`hallmark_msigdb2020.gmt`) and KEGG (`kegg_hsa.gmt`) gene sets |
| `external/` | 38 MB | Mesothelioma (MESOMICS) and ALL inputs that the discovery scripts reach by absolute path, mapped by `scripts/paths.map` |

`MANIFEST.sha256` lists every file of the three folders with its checksum.

The three folders are not deposited, because the expression and clinical data are not
redistributed. To run steps 2 and 3, rebuild them from the public archives as described next.

**Rebuilding them from the public archives.** Every source dataset is held by a public archive. One of
them, the MESOMICS mesothelioma cohort, is under controlled access at the European Genome-phenome
Archive (EGAS00001004812). `DATA_AVAILABILITY.md`
gives the accession and URL of every cohort, and `ids/` lists exactly which samples were used and in
which fold. The scripts that prepared the cohorts are in `data_preparation/` and
`discovery/<CANCER>/00_*.py`. Several of them read intermediate files of the original machine, and no
build script is included for these external cohorts:

- ALL: MP2PRT
- BRCA: GSE20685, GSE42568
- LGG: CGGA mRNAseq_325 and mRNAseq_693
- LUAD: GSE30219, GSE68465
- MESO: Blum, NCI2023
- OV: GSE17260, GSE26712, GSE30161, GSE32062

A rebuild from the public archives will therefore be close to the reported tables, but not
identical.

## Paths inside the per-cancer scripts

The scripts under `discovery/` were written in place and name their inputs by absolute path. Paths
into the original working directories were rewritten to a neutral `/UPSTREAM/...` prefix, and
`scripts/paths.map` maps each prefix to its place in this tree; it also covers the
`/home/ubuntu/.cache/gseapy/...` fallback that the pathway-seeded pipelines name.
`scripts/02_run_discovery.sh` copies a cancer's scripts to `work/<CANCER>/`, applies the map to the
copies and runs them there, so the files under `discovery/` are never modified. The cohort-preparation
scripts (`data_preparation/` and `discovery/<CANCER>/00_*.py`) and
`discovery/MESO/08_benchmark_signatures.py`, which no driver runs, still name directories of the
original machine.

## Restricted data

One access-restricted mesothelioma cohort (NCARD, n = 56) was authorised for internal reporting only.
It is not in this repository (no data, no sample IDs) and underlies no reported number. The guards
that exclude it are kept in the code on purpose. This audit prints nothing:

```bash
grep -rlE 'NCARD[ ,\t;]' inputs output ids
```

## Licence

To be chosen by the authors.
