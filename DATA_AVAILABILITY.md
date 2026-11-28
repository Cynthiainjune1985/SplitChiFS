# Data availability

Every number in `RESULTS_SUMMARY.md` is computed on the samples listed in `ids/`.
The expression matrices themselves are ~15 GB and are **not** carried in this repository
(see `.gitignore`, and README.md, "Getting the data"). What *is* carried here is the part a reader
needs in order to reconstruct the study from the public archives:

* **where each dataset came from** — the accession and download URL, below;
* **which patients were used, and for what** — the sample IDs, in `ids/`.

Only identifiers are exported: no expression values and no clinical variables, so `ids/`
is redistributable regardless of the terms attached to any individual cohort.

| | cohorts | samples |
|---|---:|---:|
| discovery — training fold | 21 | 6,669 |
| discovery — held-out fold | 21 | 1,682 |
| external validation | 58 | 17,507 |

## Layout of `ids/`

```
ids/COHORT_INDEX.tsv        one row per cohort: arm, role, source_db, accession, n, id_file, url
ids/splits/<ARM>.tsv        discovery cohort, two columns: sample_id, split (train | unseen)
ids/external/<ARM>__<COHORT>.tsv   one column: sample_id
```

`ids/COHORT_INDEX.tsv` is the machine-readable version of everything below, and is
regenerated from the staged data by `python3 scripts/21_export_ids.py`.

## Primary sources

| archive | what is taken from it | portal |
|---|---|---|
| GDC (TCGA) | discovery expression + clinical for 18 of the 21 arms | https://portal.gdc.cancer.gov |
| GDC (TARGET) | TARGET-ALL-P2 discovery cohort; MP2PRT-ALL validation | https://portal.gdc.cancer.gov |
| GEO | the DLBC discovery series and most external cohorts | https://www.ncbi.nlm.nih.gov/geo/ |
| ArrayExpress / BioStudies | E-MTAB-1980 (KIRC), E-MTAB-6877 (MESO) | https://www.ebi.ac.uk/biostudies/arrayexpress |
| cBioPortal datahub | METABRIC (BRCA) | https://github.com/cBioPortal/datahub |
| ICGC | LIRI-JP (LIHC), PACA-AU (PAAD) | https://dcc.icgc.org |
| CGGA | mRNAseq_325, mRNAseq_693 (LGG) | http://www.cgga.org.cn/download.jsp |
| MESOMICS data release (GitHub) | the MESO discovery cohort: expression matrices and the sample table | https://github.com/IARCbioinfo/MESOMICS_data |
| Publication supplement | the NCI mesothelioma cohort (MESO) | https://doi.org/10.1016/j.xcrm.2023.100938 |
| DepMap | CRISPRGeneEffect + Model, for the functional-support columns | https://depmap.org/portal/download/ |
| MSigDB | Hallmark and KEGG gene sets | https://www.gsea-msigdb.org/gsea/msigdb |

## Per-arm cohorts

### ALL

*Discovery:* **TARGET-ALL-P2** (GDC / TARGET) — <https://portal.gdc.cancer.gov/projects/TARGET-ALL-P2>  
train 141 / held-out 36 — `ids/splits/ALL.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| mp2prt | [MP2PRT-ALL](https://portal.gdc.cancer.gov/projects/MP2PRT-ALL) | GDC | 1510 | `ids/external/ALL__mp2prt.tsv` |

### BLCA

*Discovery:* **TCGA-BLCA** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-BLCA>  
train 324 / held-out 81 — `ids/splits/BLCA.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| GSE13507 | [GSE13507](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE13507) | GEO | 165 | `ids/external/BLCA__GSE13507.tsv` |
| GSE31684 | [GSE31684](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE31684) | GEO | 93 | `ids/external/BLCA__GSE31684.tsv` |
| GSE32894 | [GSE32894](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32894) | GEO | 224 | `ids/external/BLCA__GSE32894.tsv` |

### BRCA

*Discovery:* **TCGA-BRCA** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-BRCA>  
train 809 / held-out 203 — `ids/splits/BRCA.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| GSE20685 | [GSE20685](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE20685) | GEO | 327 | `ids/external/BRCA__GSE20685.tsv` |
| GSE42568 | [GSE42568](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42568) | GEO | 104 | `ids/external/BRCA__GSE42568.tsv` |
| METABRIC | [brca_metabric](https://github.com/cBioPortal/datahub/tree/master/public/brca_metabric) | cBioPortal datahub | 1979 | `ids/external/BRCA__METABRIC.tsv` |
| SCAN_B_GSE96058 | [GSE96058](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96058) | GEO | 3409 | `ids/external/BRCA__SCAN_B_GSE96058.tsv` |

### CESC

*Discovery:* **TCGA-CESC** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-CESC>  
train 231 / held-out 59 — `ids/splits/CESC.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| GSE44001 | [GSE44001](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44001) | GEO | 300 | `ids/external/CESC__GSE44001.tsv` |
| GSE52903 | [GSE52903](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52903) | GEO | 55 | `ids/external/CESC__GSE52903.tsv` |

### COADREAD

*Discovery:* **TCGA-COADREAD** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-COADREAD>  
train 297 / held-out 75 — `ids/splits/COADREAD.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| GSE17536 | [GSE17536](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17536) | GEO | 177 | `ids/external/COADREAD__GSE17536.tsv` |
| GSE39582 | [GSE39582](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39582) | GEO | 556 | `ids/external/COADREAD__GSE39582.tsv` |

### DLBC

*Discovery:* **GSE181063** (GEO) — <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE181063>  
train 829 / held-out 208 — `ids/splits/DLBC.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| GSE10846 | [GSE10846](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE10846) | GEO | 412 | `ids/external/DLBC__GSE10846.tsv` |
| GSE32918 | [GSE32918](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32918) | GEO | 244 | `ids/external/DLBC__GSE32918.tsv` |
| GSE87371 | [GSE87371](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE87371) | GEO | 221 | `ids/external/DLBC__GSE87371.tsv` |
| TCGA-DLBC | [TCGA-DLBC](https://portal.gdc.cancer.gov/projects/TCGA-DLBC) | GDC / TCGA | 47 | `ids/external/DLBC__TCGA-DLBC.tsv` |

### GBM

*Discovery:* **TCGA-GBM** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-GBM>  
train 415 / held-out 103 — `ids/splits/GBM.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| GSE13041 | [GSE13041](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE13041) | GEO | 27 | `ids/external/GBM__GSE13041.tsv` |
| GSE7696 | [GSE7696](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE7696) | GEO | 80 | `ids/external/GBM__GSE7696.tsv` |
| GSE83300 | [GSE83300](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE83300) | GEO | 50 | `ids/external/GBM__GSE83300.tsv` |

### HNSC

*Discovery:* **TCGA-HNSC** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-HNSC>  
train 414 / held-out 104 — `ids/splits/HNSC.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| GSE41613 | [GSE41613](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41613) | GEO | 97 | `ids/external/HNSC__GSE41613.tsv` |
| GSE65858 | [GSE65858](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65858) | GEO | 270 | `ids/external/HNSC__GSE65858.tsv` |

### KIRC

*Discovery:* **TCGA-KIRC** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-KIRC>  
train 424 / held-out 107 — `ids/splits/KIRC.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| CPTAC | [CPTAC-3 ccRCC](https://portal.gdc.cancer.gov/projects/CPTAC-3) | CPTAC / GDC | 233 | `ids/external/KIRC__CPTAC.tsv` |
| EMTAB1980 | [E-MTAB-1980](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-1980) | ArrayExpress | 101 | `ids/external/KIRC__EMTAB1980.tsv` |
| GSE29609 | [GSE29609](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE29609) | GEO | 39 | `ids/external/KIRC__GSE29609.tsv` |

### LAML

*Discovery:* **TCGA-LAML** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-LAML>  
train 118 / held-out 31 — `ids/splits/LAML.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| GSE12417-GPL570 | [GSE12417 (GPL570)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12417) | GEO | 79 | `ids/external/LAML__GSE12417-GPL570.tsv` |
| GSE12417-GPL96 | [GSE12417 (GPL96)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12417) | GEO | 163 | `ids/external/LAML__GSE12417-GPL96.tsv` |
| GSE37642-GPL570 | [GSE37642 (GPL570)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37642) | GEO | 136 | `ids/external/LAML__GSE37642-GPL570.tsv` |
| GSE37642-GPL96 | [GSE37642 (GPL96)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37642) | GEO | 417 | `ids/external/LAML__GSE37642-GPL96.tsv` |
| GSE71014 | [GSE71014](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71014) | GEO | 104 | `ids/external/LAML__GSE71014.tsv` |

### LGG

*Discovery:* **TCGA-LGG** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-LGG>  
train 372 / held-out 94 — `ids/splits/LGG.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| CGGA_325 | [mRNAseq_325](http://www.cgga.org.cn/download.jsp) | CGGA | 137 | `ids/external/LGG__CGGA_325.tsv` |
| CGGA_693 | [mRNAseq_693](http://www.cgga.org.cn/download.jsp) | CGGA | 271 | `ids/external/LGG__CGGA_693.tsv` |
| EORTC_GSE107850 | [GSE107850](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107850) | GEO | 195 | `ids/external/LGG__EORTC_GSE107850.tsv` |
| Gravendeel | [GSE16011](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE16011) | GEO | 108 | `ids/external/LGG__Gravendeel.tsv` |
| Rembrandt | [GSE108476](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108476) | GEO / REMBRANDT | 139 | `ids/external/LGG__Rembrandt.tsv` |

### LIHC

*Discovery:* **TCGA-LIHC** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-LIHC>  
train 243 / held-out 61 — `ids/splits/LIHC.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| GSE14520 | [GSE14520](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE14520) | GEO | 221 | `ids/external/LIHC__GSE14520.tsv` |
| ICGC_LIRI | [LIRI-JP](https://dcc.icgc.org/projects/LIRI-JP) | ICGC | 232 | `ids/external/LIHC__ICGC_LIRI.tsv` |

### LUAD

*Discovery:* **TCGA-LUAD** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-LUAD>  
train 353 / held-out 89 — `ids/splits/LUAD.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| GSE30219 | [GSE30219](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30219) | GEO | 83 | `ids/external/LUAD__GSE30219.tsv` |
| GSE68465 | [GSE68465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68465) | GEO | 442 | `ids/external/LUAD__GSE68465.tsv` |

### LUSC

*Discovery:* **TCGA-LUSC** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-LUSC>  
train 394 / held-out 100 — `ids/splits/LUSC.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| GSE30219_SQC | [GSE30219](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30219) | GEO | 61 | `ids/external/LUSC__GSE30219_SQC.tsv` |
| GSE37745_SQC | [GSE37745](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37745) | GEO | 66 | `ids/external/LUSC__GSE37745_SQC.tsv` |
| GSE73403 | [GSE73403](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73403) | GEO | 69 | `ids/external/LUSC__GSE73403.tsv` |

### MESO

*Discovery:* **EGAS00001004812** (MESOMICS data release, GitHub) — <https://github.com/IARCbioinfo/MESOMICS_data>  
train 73 / held-out 19 — `ids/splits/MESO.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| Blum | [E-MTAB-6877](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-6877) | ArrayExpress | 60 | `ids/external/MESO__Blum.tsv` |
| NCI2023 | [Nair et al. 2023, Tables S3 and S4 (dbGaP phs002207)](https://doi.org/10.1016/j.xcrm.2023.100938) | Publication supplement | 122 | `ids/external/MESO__NCI2023.tsv` |

### OV

*Discovery:* **TCGA-OV** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-OV>  
train 243 / held-out 61 — `ids/splits/OV.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| GSE17260 | [GSE17260](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17260) | GEO | 110 | `ids/external/OV__GSE17260.tsv` |
| GSE26712 | [GSE26712](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26712) | GEO | 185 | `ids/external/OV__GSE26712.tsv` |
| GSE30161 | [GSE30161](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30161) | GEO | 47 | `ids/external/OV__GSE30161.tsv` |
| GSE32062 | [GSE32062](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32062) | GEO | 260 | `ids/external/OV__GSE32062.tsv` |

### PAAD

*Discovery:* **TCGA-PAAD** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-PAAD>  
train 127 / held-out 33 — `ids/splits/PAAD.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| GSE62452 | [GSE62452](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62452) | GEO | 65 | `ids/external/PAAD__GSE62452.tsv` |
| GSE71729 | [GSE71729](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71729) | GEO | 125 | `ids/external/PAAD__GSE71729.tsv` |
| PACA_AU | [PACA-AU](https://dcc.icgc.org/projects/PACA-AU) | ICGC | 90 | `ids/external/PAAD__PACA_AU.tsv` |

### SKCM

*Discovery:* **TCGA-SKCM** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-SKCM>  
train 366 / held-out 92 — `ids/splits/SKCM.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| GSE19234 | [GSE19234](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE19234) | GEO | 44 | `ids/external/SKCM__GSE19234.tsv` |
| GSE54467 | [GSE54467](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE54467) | GEO | 79 | `ids/external/SKCM__GSE54467.tsv` |
| GSE65904 | [GSE65904](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65904) | GEO | 210 | `ids/external/SKCM__GSE65904.tsv` |

### STAD

*Discovery:* **TCGA-STAD** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-STAD>  
train 292 / held-out 74 — `ids/splits/STAD.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| GSE15459 | [GSE15459](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15459) | GEO | 192 | `ids/external/STAD__GSE15459.tsv` |
| GSE62254 | [GSE62254](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62254) | GEO | 269 | `ids/external/STAD__GSE62254.tsv` |
| GSE84437 | [GSE84437](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84437) | GEO | 433 | `ids/external/STAD__GSE84437.tsv` |

### TARGET_ALL

*Discovery:* **TARGET-ALL-P2** (GDC / TARGET) — <https://portal.gdc.cancer.gov/projects/TARGET-ALL-P2>  
train 141 / held-out 36 — `ids/splits/TARGET_ALL.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| mp2prt | [MP2PRT-ALL](https://portal.gdc.cancer.gov/projects/MP2PRT-ALL) | GDC | 1510 | `ids/external/TARGET_ALL__mp2prt.tsv` |

### UVM

*Discovery:* **TCGA-UVM** (GDC / TCGA) — <https://portal.gdc.cancer.gov/projects/TCGA-UVM>  
train 63 / held-out 16 — `ids/splits/UVM.tsv`

| external cohort | accession | source | n | sample IDs |
|---|---|---|---:|---|
| GSE22138 | [GSE22138](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE22138) | GEO | 63 | `ids/external/UVM__GSE22138.tsv` |

## Notes and caveats

1. **Three arms do not train on TCGA.** `DLBC` trains on the GEO series **GSE181063**
   (829/208 fold) and uses TCGA-DLBC as one of its *external* cohorts; `ALL` and
   `TARGET_ALL` are the same TARGET-ALL-P2 cohort under two directory names, and their
   rows are therefore duplicates rather than independent arms; `MESO` trains on the
   MESOMICS pan-MPM set, not TCGA-MESO.
2. **MESO sources.** All three mesothelioma cohorts are public. The MESOMICS discovery set
   comes from the public data release of the MESOMICS project (<https://github.com/IARCbioinfo/MESOMICS_data>;
   study accession EGAS00001004812). `Blum` is ArrayExpress E-MTAB-6877 (Blum et al., Nat
   Commun 2019;10:1333). `NCI2023` is the NCI mesothelioma cohort of Nair et al. (Cell Rep
   Med 2023;4:100938; study accession dbGaP phs002207): its expression and clinical data are
   the paper's supplementary Tables S3 and S4.
3. **E-MTAB-1980 sample labels were restored.** The staged copy carried positional labels
   (`1`..`106`); those integers are exactly the archive's `ccRCC-<n>` numbers, so the
   exported IDs use the archive form. (This integer labelling is the same dtype quirk that
   once caused this cohort to be dropped from a join.)
4. **GSE31210 (LUAD) is listed in the staged tree but carries no usable samples** — its
   `clinical_os.tsv` is header-only — so it is absent from `ids/` and from every result.
5. **KIRC has two staged copies of its externals.** `external_recovered/` is what the
   pipeline reads and is what is exported here; the superseded `deployed_origin/` snapshot
   holds a different CPTAC sample set (105 vs 233) and is not exported.
6. **The access-restricted NCARD mesothelioma cohort (n=56) is not in this repository** —
   not its data, not its sample IDs, and not the loaders that reached it. It is authorised
   for internal reporting only and contributes to no published number. See README.md, "Restricted data".
7. **`GSE30219` appears under both LUAD and LUSC** (`GSE30219_SQC`): the same series,
   split by histology, with disjoint sample sets.

