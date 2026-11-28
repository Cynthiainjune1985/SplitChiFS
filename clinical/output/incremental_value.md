# Incremental value over a standard clinical model

Panel frozen on the TCGA train fold; nothing refitted in the external cohort. `delta_C` is
C(clinical + panel) - C(clinical alone).

## By panel class, split on whether STAGE is in the clinical baseline

| subset | kind | cohorts | arms | panels | C_clinical | C_panel_alone | C_clinical_plus_panel | delta_C | pct_LR_significant |
|---|---|---|---|---|---|---|---|---|---|
| stage-adjusted (the quotable subset) | deployed | 20 | 11 | 20 | 0.6471 | 0.6011 | 0.6846 | 0.0375 | 55.0 |
| stage-adjusted (the quotable subset) | published | 19 | 10 | 91 | 0.6599 | 0.5775 | 0.6809 | 0.021 | 37.4 |
| stage-adjusted (the quotable subset) | FS-method | 20 | 11 | 120 | 0.6471 | 0.5773 | 0.6705 | 0.0234 | 45.8 |
| stage-adjusted (the quotable subset) | pathway-4split | 16 | 8 | 16 | 0.6565 | 0.5649 | 0.6737 | 0.0172 | 25.0 |
| no stage in the baseline | deployed | 11 | 7 | 11 | 0.6354 | 0.6772 | 0.7122 | 0.0768 | 81.8 |
| no stage in the baseline | published | 11 | 7 | 53 | 0.6404 | 0.6195 | 0.6815 | 0.0411 | 62.3 |
| no stage in the baseline | FS-method | 11 | 7 | 66 | 0.6354 | 0.644 | 0.6937 | 0.0583 | 71.2 |
| no stage in the baseline | pathway-4split | 8 | 5 | 12 | 0.628 | 0.6625 | 0.6976 | 0.0696 | 83.3 |
| all cohorts pooled | deployed | 31 | 15 | 31 | 0.6429 | 0.6281 | 0.6944 | 0.0515 | 64.5 |
| all cohorts pooled | published | 30 | 14 | 144 | 0.6527 | 0.593 | 0.6811 | 0.0284 | 46.5 |
| all cohorts pooled | FS-method | 31 | 15 | 186 | 0.6429 | 0.601 | 0.6787 | 0.0358 | 54.8 |
| all cohorts pooled | pathway-4split | 24 | 12 | 28 | 0.6443 | 0.6067 | 0.6839 | 0.0397 | 50.0 |

**Read the stage-adjusted block.** The 11 cohorts without stage have an age- or grade-only
baseline, which is far easier to improve on; pooling them nearly doubles the apparent gain.

## Paired within cohort — does ours add more than an existing signature?

| subset | comparison | cohorts | mean_diff | ahead | p |
|---|---|---|---|---|---|
| stage-adjusted | deployed - mean published | 19 | 0.0086 | 11/19 | 0.2935 |
| stage-adjusted | deployed - mean FS-method | 20 | 0.0141 | 13/20 | 0.0826 |
| stage-adjusted | deployed - mean pathway-4split | 16 | 0.0143 | 10/16 | 0.3225 |
| all cohorts | deployed - mean published | 30 | 0.0174 | 21/30 | 0.0062 |
| all cohorts | deployed - mean FS-method | 31 | 0.0157 | 23/31 | 0.0025 |
| all cohorts | deployed - mean pathway-4split | 24 | 0.0164 | 16/24 | 0.0395 |

## Per arm, stage-adjusted, deployed panel

| arm | cohorts | events | C_clinical | C_both | delta_C | LR_p |
|---|---|---|---|---|---|---|
| PAAD | 1.0 | 49.0 | 0.498 | 0.6286 | 0.1305 | 0.0083 |
| HNSC | 1.0 | 51.0 | 0.6534 | 0.7487 | 0.0953 | 0.0003 |
| CESC | 2.0 | 59.0 | 0.6653 | 0.7318 | 0.0666 | 0.0198 |
| LUAD | 2.0 | 279.0 | 0.622 | 0.6884 | 0.0664 | 0.003 |
| OV | 2.0 | 167.0 | 0.5677 | 0.6209 | 0.0531 | 0.0159 |
| LIHC | 1.0 | 85.0 | 0.6668 | 0.703 | 0.0362 | 0.0021 |
| STAD | 2.0 | 304.0 | 0.6876 | 0.7038 | 0.0163 | 0.001 |
| LUSC | 3.0 | 123.0 | 0.6162 | 0.6296 | 0.0134 | 0.21 |
| BRCA | 2.0 | 1226.0 | 0.6437 | 0.6534 | 0.0097 | 0.0 |
| COADREAD | 2.0 | 260.0 | 0.7176 | 0.725 | 0.0074 | 0.0156 |
| BLCA | 2.0 | 134.0 | 0.7338 | 0.7382 | 0.0044 | 0.0987 |

