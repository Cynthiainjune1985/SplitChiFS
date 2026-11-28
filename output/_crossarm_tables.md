
### ALL — 16 panels (7 published, 6 FS-method, 1 deployed, 1 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| **pathway-4split-20** | pathway-4split | 16 | 0.606 | 0.647 | 1.42 | 1/1 | 0.500 | 9 | 0.188 |
| LASSO-Cox-20 | FS-method | 20 | 0.601 | 0.725 | 1.54 | 1/1 | 0.300 | 4 | 0.111 |
| Random-Forest-20 | FS-method | 20 | 0.600 | 0.796 | 1.44 | 1/1 | 0.150 | 1 | 0.067 |
| Univariate-Cox-20 | FS-method | 20 | 0.596 | 0.781 | 1.50 | 1/1 | 0.550 | 21 | 0.053 |
| SES-20 | FS-method | 20 | 0.594 | 0.709 | 1.48 | 1/1 | 0.150 | 2 | 0.000 |
| **ours-BALL-27** | deployed | 27 | 0.585 | 0.719 | 1.50 | 1/1 | 0.444 | 10 | 0.087 |
| Kang-2010-RFS | published | 29 | 0.576 | 0.726 | 1.41 | 1/1 | 0.207 | 3 | 0.037 |
| RFE-20 | FS-method | 20 | 0.575 | 0.660 | 1.37 | 1/1 | 0.400 | 15 | 0.050 |
| random-20 (null, mean of 30) | null-control | 20 | 0.557 | 0.686 | 1.24 | 0/1 | — | — | — |
| Kang-2010-MRD | published | 16 | 0.557 | 0.563 | 1.21 | 1/1 | 0.000 | 0 | 0.000 |
| Ph-like-8 (LDA) | published | 8 | 0.546 | 0.580 | 1.22 | 1/1 | 0.250 | 1 | 0.000 |
| FBED-20 | FS-method | 20 | 0.543 | 0.717 | 1.23 | 1/1 | 0.250 | 3 | 0.263 |
| Ph-like-15 (LDA) | published | 15 | 0.538 | 0.692 | 1.13 | 0/1 | 0.200 | 2 | 0.000 |
| CRLF2-only | published | 1 | 0.506 | 0.502 | 1.01 | 0/1 | 1.000 | 0 | — |
| MKI67-only | published | 1 | 0.481 | 0.444 | 0.96 | 0/1 | 0.000 | 0 | 0.000 |
| Flotho-2007-prolif | published | 13 | 0.479 | 0.580 | 0.92 | 0/1 | 0.462 | 5 | 0.500 |

### BLCA — 13 panels (5 published, 6 FS-method, 1 deployed, 1 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| CCP-Proliferation | published | 15 | 0.618 | 0.636 | 1.65 | 2/3 | 0.867 | 13 | 0.733 |
| Univariate-Cox | FS-method | 25 | 0.614 | 0.615 | 1.51 | 2/3 | 0.160 | 1 | 0.000 |
| **ours-BLCA** | deployed | 13 | 0.614 | 0.655 | 1.49 | 2/3 | 0.231 | 2 | 0.000 |
| RFE | FS-method | 25 | 0.610 | 0.606 | 1.46 | 2/3 | 0.040 | 0 | 0.000 |
| Luminal | published | 13 | 0.595 | 0.619 | 1.34 | 0/3 | 0.462 | 10 | 0.000 |
| SES | FS-method | 25 | 0.592 | 0.600 | 1.38 | 2/3 | 0.040 | 0 | 0.000 |
| LASSO-Cox | FS-method | 25 | 0.584 | 0.594 | 1.38 | 2/3 | 0.120 | 1 | 0.000 |
| EMT-Stroma | published | 12 | 0.576 | 0.600 | 1.30 | 2/3 | 0.833 | 11 | 0.000 |
| **pathway-4split-20** | pathway-4split | 2 | 0.575 | 0.620 | 1.36 | 1/3 | 0.500 | 0 | 0.000 |
| FBED | FS-method | 25 | 0.569 | 0.566 | 1.31 | 0/3 | 0.360 | 8 | 0.000 |
| Immune-Cytotoxic | published | 10 | 0.523 | 0.559 | 1.09 | 0/3 | 0.800 | 16 | 0.000 |
| Basal-Squamous | published | 15 | 0.520 | 0.504 | 1.11 | 1/3 | 0.133 | 1 | 0.000 |
| Random-Forest | FS-method | 25 | 0.516 | 0.503 | 1.03 | 0/3 | 0.360 | 7 | 0.000 |

### BRCA — 15 panels (7 published, 6 FS-method, 1 deployed, 1 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| **ours-20** | deployed | 20 | 0.655 | 0.691 | 1.78 | 4/4 | 0.150 | 1 | 0.000 |
| EndoPredict-8 | published | 8 | 0.640 | 0.662 | 1.60 | 4/4 | 0.250 | 1 | 0.375 |
| Oncotype-16 | published | 16 | 0.636 | 0.672 | 1.56 | 4/4 | 0.875 | 22 | 0.188 |
| Random-Forest | FS-method | 20 | 0.615 | 0.649 | 1.52 | 3/4 | 0.100 | 1 | 0.000 |
| Univariate-Cox | FS-method | 20 | 0.613 | 0.639 | 1.48 | 4/4 | 0.000 | 0 | 0.000 |
| SES | FS-method | 20 | 0.613 | 0.637 | 1.48 | 4/4 | 0.000 | 0 | 0.000 |
| CCP/Prolaris-31 | published | 31 | 0.607 | 0.628 | 1.44 | 4/4 | 0.419 | 13 | 0.581 |
| LASSO-Cox | FS-method | 20 | 0.607 | 0.629 | 1.46 | 4/4 | 0.250 | 2 | 0.000 |
| RFE | FS-method | 20 | 0.607 | 0.629 | 1.46 | 4/4 | 0.050 | 0 | 0.111 |
| Mammostrat-5 | published | 5 | 0.605 | 0.615 | 1.44 | 4/4 | 0.400 | 1 | 0.000 |
| MKI67-only | published | 1 | 0.605 | 0.625 | 1.41 | 3/4 | 1.000 | 0 | 0.000 |
| PAM50 | published | 49 | 0.601 | 0.625 | 1.42 | 4/4 | 0.612 | 50 | 0.292 |
| **pathway-4split-20** | pathway-4split | 1 | 0.600 | 0.608 | 1.42 | 4/4 | 1.000 | 0 | 0.000 |
| MammaPrint-70 | published | 61 | 0.589 | 0.617 | 1.32 | 3/4 | 0.295 | 26 | 0.174 |
| FBED | FS-method | 20 | 0.584 | 0.602 | 1.34 | 3/4 | 0.200 | 2 | 0.067 |

### CESC — 17 panels (7 published, 6 FS-method, 1 deployed, 1 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| **ours-25** | deployed | 25 | 0.636 | 0.663 | 1.51 | 1/2 | 0.120 | 2 | 0.000 |
| Inflammatory5-Wu | published | 5 | 0.635 | 0.668 | 1.53 | 1/2 | 0.400 | 1 | 0.000 |
| Ferroptosis-Qin4 | published | 4 | 0.614 | 0.650 | 1.48 | 2/2 | 0.250 | 0 | 0.000 |
| Glycolysis-Cai6 | published | 6 | 0.572 | 0.573 | 1.30 | 1/2 | 0.500 | 5 | 0.167 |
| **pathway-4split-20** | pathway-4split | 5 | 0.562 | 0.604 | 1.22 | 0/2 | 0.200 | 0 | 0.000 |
| naive-24 | null-control | 25 | 0.556 | — | — | — | — | — | — |
| Ayers-IFNg-10 | published | 10 | 0.554 | 0.559 | 1.23 | 0/2 | 0.800 | 19 | 0.000 |
| SES | FS-method | 20 | 0.554 | 0.560 | 1.21 | 0/2 | — | — | — |
| Univariate-Cox | FS-method | 20 | 0.554 | 0.560 | 1.21 | 0/2 | — | — | — |
| Immune3-Zuo | published | 3 | 0.545 | 0.534 | 1.16 | 0/2 | 1.000 | 8 | 0.000 |
| Immune7-Dai | published | 7 | 0.543 | 0.568 | 1.14 | 0/2 | 0.429 | 2 | 0.000 |
| RFE | FS-method | 20 | 0.532 | 0.543 | 1.09 | 0/2 | — | — | — |
| LASSO-Cox | FS-method | 20 | 0.530 | 0.535 | 1.11 | 0/2 | — | — | — |
| FBED | FS-method | 20 | 0.529 | 0.552 | 1.09 | 0/2 | — | — | — |
| random-24 | null-control | 25 | 0.488 | — | — | — | — | — | — |
| Random-Forest | FS-method | 20 | 0.465 | 0.472 | 0.89 | 0/2 | — | — | — |
| Cuproptosis-Lei7 | published | 7 | 0.457 | 0.450 | 0.85 | 0/2 | 0.714 | 5 | 0.000 |

### COADREAD — 12 panels (4 published, 6 FS-method, 1 deployed, 1 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| RFE | FS-method | 20 | 0.605 | 0.637 | 1.40 | 2/2 | 0.100 | 0 | 0.000 |
| LASSO-Cox | FS-method | 20 | 0.604 | 0.640 | 1.38 | 2/2 | 0.250 | 2 | 0.000 |
| SES | FS-method | 20 | 0.604 | 0.638 | 1.36 | 2/2 | 0.100 | 0 | 0.000 |
| Univariate-Cox | FS-method | 20 | 0.603 | 0.637 | 1.37 | 2/2 | 0.150 | 1 | 0.000 |
| Random-Forest | FS-method | 20 | 0.599 | 0.623 | 1.41 | 2/2 | 0.100 | 3 | 0.000 |
| FBED | FS-method | 20 | 0.597 | 0.627 | 1.38 | 2/2 | 0.300 | 2 | 0.000 |
| **ours-17** | deployed | 17 | 0.587 | 0.608 | 1.34 | 2/2 | 0.235 | 2 | 0.000 |
| ColDx-537 | published | 515 | 0.580 | 0.613 | 1.23 | 2/2 | 0.108 | 0 | 0.120 |
| Oncotype-colon-7 | published | 7 | 0.574 | 0.573 | 1.30 | 1/2 | 0.571 | 8 | 0.143 |
| **pathway-4split-20** | pathway-4split | 7 | 0.556 | 0.574 | 1.18 | 1/2 | 0.571 | 1 | 0.000 |
| ColoPrint-17 | published | 17 | 0.529 | 0.539 | 1.10 | 0/2 | 0.294 | 9 | 0.062 |
| MKI67-only | published | 1 | 0.522 | 0.527 | 1.08 | 1/2 | 0.000 | 0 | 0.000 |

### DLBC — 14 panels (5 published, 6 FS-method, 1 deployed, 2 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| **ours-DLBC** | deployed | 16 | 0.651 | 0.673 | 1.64 | 4/5 | 0.250 | 2 | 0.000 |
| LASSO-Cox | FS-method | 15 | 0.647 | 0.684 | 1.59 | 4/5 | 0.200 | 3 | 0.000 |
| SES | FS-method | 15 | 0.642 | 0.662 | 1.61 | 4/5 | 0.200 | 4 | 0.000 |
| FBED | FS-method | 15 | 0.638 | 0.669 | 1.56 | 4/5 | 0.267 | 3 | 0.000 |
| Random-Forest | FS-method | 15 | 0.627 | 0.665 | 1.50 | 4/5 | 0.067 | 0 | 0.000 |
| RFE | FS-method | 15 | 0.620 | 0.649 | 1.47 | 4/5 | 0.267 | 3 | 0.000 |
| Univariate-Cox | FS-method | 15 | 0.616 | 0.644 | 1.50 | 4/5 | 0.267 | 3 | 0.000 |
| Lossos-6 | published | 6 | 0.601 | 0.646 | 1.45 | 3/5 | 1.000 | 13 | 0.000 |
| Lymph2Cx-COO | published | 14 | 0.597 | 0.623 | 1.45 | 3/5 | 0.333 | 0 | 0.000 |
| Hans-3 | published | 3 | 0.593 | 0.594 | 1.36 | 3/5 | 1.000 | 0 | 0.000 |
| **pathway-4split-10** | pathway-4split | 10 | 0.589 | 0.649 | 1.38 | 3/5 | 0.600 | 4 | 0.200 |
| **pathway-4split-20** | pathway-4split | 15 | 0.586 | 0.650 | 1.37 | 3/5 | 0.533 | 11 | 0.133 |
| MYC-BCL2 | published | 2 | 0.577 | 0.631 | 1.31 | 4/5 | 1.000 | 6 | 0.500 |
| MKI67-only | published | 1 | 0.516 | 0.495 | 1.06 | 2/5 | 0.000 | 0 | 0.000 |

### HNSC — 14 panels (6 published, 6 FS-method, 1 deployed, 1 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| **ours-15** | deployed | 15 | 0.647 | 0.681 | 1.52 | 2/2 | 0.200 | 2 | 0.000 |
| Glycolysis3 | published | 3 | 0.617 | 0.669 | 1.40 | 2/2 | 0.000 | 0 | 0.333 |
| HNSCCSig7 | published | 7 | 0.616 | 0.641 | 1.40 | 2/2 | 0.429 | 3 | 0.000 |
| SES-12 | FS-method | 15 | 0.615 | 0.635 | 1.39 | 2/2 | 0.333 | 4 | 0.000 |
| **pathway4split-6** | pathway-4split | 6 | 0.612 | 0.651 | 1.40 | 1/2 | 0.667 | 1 | 0.167 |
| Immune6 | published | 6 | 0.604 | 0.624 | 1.41 | 2/2 | 0.500 | 2 | 0.000 |
| RFE-12 | FS-method | 15 | 0.598 | 0.622 | 1.40 | 1/2 | 0.200 | 0 | 0.000 |
| LASSO-Cox-12 | FS-method | 15 | 0.597 | 0.607 | 1.35 | 2/2 | 0.133 | 0 | 0.000 |
| FBED-12 | FS-method | 15 | 0.590 | 0.616 | 1.35 | 2/2 | 0.133 | 1 | 0.000 |
| EMT9 | published | 9 | 0.586 | 0.621 | 1.35 | 1/2 | 0.444 | 6 | 0.000 |
| Random-Forest-12 | FS-method | 15 | 0.585 | 0.595 | 1.23 | 1/2 | 0.133 | 1 | 0.000 |
| DAHANCA-Hypoxia15 | published | 14 | 0.581 | 0.613 | 1.23 | 1/2 | 0.643 | 7 | 0.071 |
| Univariate-Cox-12 | FS-method | 15 | 0.572 | 0.595 | 1.27 | 1/2 | 0.133 | 0 | 0.000 |
| Ayers-IFNg10 | published | 10 | 0.538 | 0.530 | 1.17 | 0/2 | 0.800 | 19 | 0.000 |

### KIRC — 14 panels (5 published, 6 FS-method, 1 deployed, 2 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| **ours-deployed25** | deployed | 21 | 0.730 | 0.730 | 2.26 | 2/2 | 0.240 | 5 | 0.000 |
| Oncotype-RCC | published | 10 | 0.720 | 0.723 | 2.21 | 2/2 | 0.727 | 22 | 0.000 |
| FBED | FS-method | 25 | 0.695 | 0.712 | 2.07 | 2/2 | 0.040 | 0 | 0.000 |
| RFE | FS-method | 25 | 0.692 | 0.708 | 2.03 | 2/2 | 0.160 | 1 | 0.000 |
| SES | FS-method | 25 | 0.683 | 0.693 | 2.00 | 2/2 | 0.200 | 1 | 0.000 |
| Univariate-Cox | FS-method | 25 | 0.683 | 0.693 | 2.00 | 2/2 | 0.280 | 2 | 0.000 |
| LASSO-Cox | FS-method | 25 | 0.679 | 0.673 | 1.95 | 2/2 | 0.120 | 2 | 0.000 |
| Ferroptosis-11 | published | 10 | 0.669 | 0.660 | 1.95 | 2/2 | 0.636 | 5 | 0.091 |
| ClearCode34 | published | 33 | 0.667 | 0.679 | 1.92 | 2/2 | 0.324 | 9 | 0.000 |
| Random-Forest | FS-method | 25 | 0.651 | 0.611 | 1.60 | 2/2 | 0.120 | 0 | 0.000 |
| **pathway-4split-20** | pathway-4split | 20 | 0.630 | 0.656 | 1.66 | 1/2 | 0.450 | 7 | 0.100 |
| Ferroptosis-5 | published | 4 | 0.623 | 0.583 | 1.62 | 1/2 | 0.400 | 1 | 0.400 |
| **pathway-4split-10** | pathway-4split | 10 | 0.599 | 0.624 | 1.58 | 1/2 | 0.100 | 0 | 0.100 |
| m6A-3 | published | 3 | 0.597 | 0.564 | 1.44 | 1/2 | 0.000 | 0 | 0.667 |

### LAML — 12 panels (4 published, 6 FS-method, 1 deployed, 1 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| SES | FS-method | 15 | 0.586 | 0.632 | 1.35 | 5/6 | 0.200 | 2 | 0.071 |
| **pathway-4split-20** | pathway-4split | 3 | 0.585 | 0.647 | 1.44 | 5/6 | 0.667 | 1 | 0.333 |
| **ours-LAML-H** | deployed | 18 | 0.585 | 0.624 | 1.38 | 4/5 | 0.429 | 5 | 0.056 |
| LASSO-Cox | FS-method | 15 | 0.581 | 0.625 | 1.30 | 6/6 | 0.200 | 1 | 0.071 |
| Random-Forest | FS-method | 15 | 0.579 | 0.629 | 1.35 | 6/6 | 0.200 | 0 | 0.071 |
| Univariate-Cox | FS-method | 15 | 0.572 | 0.606 | 1.32 | 6/6 | 0.133 | 1 | 0.071 |
| LSC17 | published | 13 | 0.568 | 0.653 | 1.38 | 6/6 | 0.235 | 1 | 0.062 |
| RFE | FS-method | 15 | 0.564 | 0.598 | 1.30 | 6/6 | 0.133 | 1 | 0.071 |
| LSC6 | published | 5 | 0.561 | 0.642 | 1.36 | 6/6 | 0.833 | 2 | 0.167 |
| FBED | FS-method | 15 | 0.556 | 0.586 | 1.21 | 6/6 | 0.133 | 1 | 0.000 |
| MKI67-only | published | 1 | 0.509 | 0.489 | 1.01 | 0/6 | 0.000 | 0 | 0.000 |
| HighRisk-5 | published | 5 | 0.497 | 0.504 | 1.04 | 2/6 | 0.600 | 1 | 0.000 |

### LGG — 12 panels (3 published, 6 FS-method, 1 deployed, 2 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| SES | FS-method | 20 | 0.731 | 0.836 | 2.19 | 4/4 | 0.200 | 2 | 0.000 |
| LASSO-Cox | FS-method | 20 | 0.730 | 0.839 | 2.19 | 4/4 | 0.150 | 1 | 0.000 |
| RFE | FS-method | 20 | 0.729 | 0.837 | 2.16 | 4/4 | 0.200 | 2 | 0.000 |
| Univariate-Cox | FS-method | 20 | 0.722 | 0.827 | 2.12 | 4/4 | 0.150 | 1 | 0.000 |
| FBED | FS-method | 20 | 0.721 | 0.833 | 2.12 | 4/4 | 0.200 | 1 | 0.000 |
| Random-Forest | FS-method | 20 | 0.715 | 0.820 | 2.07 | 4/4 | 0.300 | 3 | 0.000 |
| **pathway-4split-10** | pathway-4split | 10 | 0.708 | 0.802 | 1.95 | 4/4 | 0.200 | 0 | 0.100 |
| **pathway-4split-20** | pathway-4split | 20 | 0.708 | 0.800 | 1.99 | 4/4 | 0.450 | 4 | 0.105 |
| **ours-48** | deployed | 48 | 0.705 | 0.785 | 2.01 | 5/5 | 0.300 | 5 | 0.059 |
| IRSS-6 | published | 6 | 0.696 | 0.798 | 2.00 | 4/4 | 0.667 | 6 | 0.000 |
| LGG-4 | published | 4 | 0.635 | 0.690 | 1.55 | 4/4 | 0.750 | 2 | 0.000 |
| MKI67-only | published | 1 | 0.587 | 0.629 | 1.32 | 2/4 | 0.000 | 0 | 0.000 |

### LIHC — 15 panels (6 published, 6 FS-method, 1 deployed, 2 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| **ours-12** | deployed | 12 | 0.697 | 0.736 | 2.17 | 2/2 | 0.250 | 1 | 0.091 |
| LASSO-Cox-12 | FS-method | 12 | 0.691 | 0.738 | 2.17 | 2/2 | 0.333 | 1 | 0.100 |
| Nault-5 | published | 5 | 0.691 | 0.703 | 2.04 | 2/2 | 0.000 | 0 | 0.200 |
| SES-12 | FS-method | 12 | 0.690 | 0.736 | 2.17 | 2/2 | 0.167 | 0 | 0.100 |
| RFE-12 | FS-method | 12 | 0.685 | 0.730 | 2.05 | 2/2 | 0.500 | 5 | 0.182 |
| Univariate-Cox-12 | FS-method | 12 | 0.680 | 0.730 | 1.96 | 2/2 | 0.417 | 2 | 0.182 |
| Zhu-Metab-10 | published | 10 | 0.677 | 0.707 | 1.96 | 2/2 | 0.900 | 7 | 0.300 |
| FBED-12 | FS-method | 12 | 0.662 | 0.695 | 1.76 | 2/2 | 0.333 | 1 | 0.000 |
| Wu-Metab-6 | published | 6 | 0.658 | 0.705 | 1.80 | 2/2 | 0.833 | 4 | 0.333 |
| Hoshida-186 | published | 185 | 0.655 | 0.702 | 1.68 | 2/2 | 0.665 | 143 | 0.120 |
| Liang-Ferr-10 | published | 10 | 0.650 | 0.684 | 1.75 | 2/2 | 0.800 | 7 | 0.300 |
| **pathway4split-10** | pathway-4split | 10 | 0.636 | 0.669 | 1.70 | 1/2 | 0.500 | 6 | 0.500 |
| **pathway4split-13** | pathway-4split | 13 | 0.636 | 0.669 | 1.70 | 1/2 | 0.615 | 9 | 0.615 |
| Random-Forest-12 | FS-method | 12 | 0.633 | 0.668 | 1.79 | 1/2 | 0.417 | 2 | 0.000 |
| Xie-m6A-4 | published | 4 | 0.570 | 0.600 | 1.21 | 1/2 | 0.000 | 0 | 0.250 |

### LUAD — 13 panels (5 published, 6 FS-method, 1 deployed, 1 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| MKI67-only | published | 1 | 0.648 | 0.685 | 1.50 | 2/2 | 0.000 | 0 | 0.000 |
| RFE | FS-method | 20 | 0.644 | 0.695 | 1.49 | 2/2 | 0.250 | 2 | 0.000 |
| LASSO-Cox | FS-method | 20 | 0.633 | 0.674 | 1.52 | 2/2 | 0.150 | 0 | 0.000 |
| Univariate-Cox | FS-method | 20 | 0.632 | 0.681 | 1.44 | 2/2 | 0.250 | 2 | 0.000 |
| FBED | FS-method | 20 | 0.629 | 0.669 | 1.46 | 2/2 | 0.150 | 0 | 0.000 |
| SES | FS-method | 20 | 0.628 | 0.672 | 1.48 | 2/2 | 0.200 | 1 | 0.000 |
| **ours-23** | deployed | 23 | 0.625 | 0.683 | 1.41 | 2/2 | 0.217 | 4 | 0.053 |
| Chen-5 | published | 5 | 0.621 | 0.655 | 1.56 | 2/2 | 0.800 | 5 | 0.000 |
| Lau-3 | published | 3 | 0.610 | 0.637 | 1.40 | 2/2 | 0.333 | 0 | 0.000 |
| Random-Forest | FS-method | 20 | 0.609 | 0.633 | 1.40 | 2/2 | 0.200 | 2 | 0.000 |
| Zhu-15 | published | 13 | 0.562 | 0.593 | 1.26 | 1/2 | 0.200 | 2 | 0.077 |
| Boutros-6 | published | 6 | 0.539 | 0.572 | 1.13 | 0/2 | 0.333 | 1 | 0.167 |
| **pathway-4split-20** | pathway-4split | 1 | 0.518 | 0.541 | 1.06 | 0/2 | 0.000 | 0 | 0.000 |

### LUSC — 13 panels (5 published, 6 FS-method, 1 deployed, 1 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| **pathway-4split-20** | pathway-4split | 14 | 0.611 | 0.651 | 1.45 | 2/3 | 0.500 | 7 | 0.071 |
| Chen-5 | published | 5 | 0.590 | 0.607 | 1.27 | 1/3 | 0.800 | 5 | 0.000 |
| FBED | FS-method | 20 | 0.576 | 0.602 | 1.25 | 0/3 | 0.200 | 5 | 0.000 |
| Random-Forest | FS-method | 20 | 0.576 | 0.621 | 1.22 | 0/3 | 0.200 | 2 | 0.059 |
| SES | FS-method | 20 | 0.564 | 0.576 | 1.22 | 0/3 | 0.350 | 6 | 0.000 |
| RFE | FS-method | 20 | 0.561 | 0.576 | 1.22 | 0/3 | 0.250 | 4 | 0.000 |
| Univariate-Cox | FS-method | 20 | 0.558 | 0.573 | 1.22 | 0/3 | 0.300 | 4 | 0.000 |
| **ours-5** | deployed | 5 | 0.555 | 0.540 | 1.17 | 0/3 | 0.000 | 0 | 0.000 |
| LASSO-Cox | FS-method | 20 | 0.554 | 0.581 | 1.22 | 0/3 | 0.100 | 2 | 0.000 |
| Zhu-15 | published | 15 | 0.541 | 0.582 | 1.15 | 1/3 | 0.200 | 2 | 0.077 |
| MKI67-only | published | 1 | 0.535 | 0.503 | 1.24 | 1/3 | 0.000 | 0 | 0.000 |
| Boutros-6 | published | 6 | 0.495 | 0.475 | 0.99 | 0/3 | 0.333 | 1 | 0.167 |
| Lau-3 | published | 3 | 0.479 | 0.461 | 0.99 | 0/3 | 0.333 | 0 | 0.000 |

### MESO — 15 panels (6 published, 6 FS-method, 1 deployed, 2 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| **BIRC5+CEP55** | deployed | 2 | 0.693 | 0.784 | 1.90 | 1/1 | 0.500 | 0 | 0.500 |
| Frontiers6 | published | 6 | 0.676 | 0.782 | 1.77 | 1/1 | 0.667 | 5 | 0.167 |
| Immune5 | published | 5 | 0.674 | 0.770 | 1.76 | 1/1 | 0.800 | 1 | 0.200 |
| Chen5 | published | 5 | 0.666 | 0.773 | 1.74 | 1/1 | 0.200 | 0 | 0.200 |
| Karger10 | published | 10 | 0.660 | 0.762 | 1.69 | 1/1 | 0.500 | 9 | 0.600 |
| FrontOnc3 | published | 3 | 0.650 | 0.757 | 1.64 | 1/1 | 0.333 | 0 | 0.667 |
| FBED | FS-method | 9 | 0.637 | 0.692 | 1.60 | 1/1 | 0.300 | 1 | 0.000 |
| LASSO-Cox | FS-method | 10 | 0.637 | 0.676 | 1.63 | 1/1 | 0.100 | 0 | 0.000 |
| **pathway-4split-20** | pathway-4split | 20 | 0.624 | 0.664 | 1.46 | 1/1 | 0.400 | 7 | 0.150 |
| **pathway-4split-10** | pathway-4split | 10 | 0.621 | 0.678 | 1.53 | 1/1 | 0.200 | 0 | 0.300 |
| iScience6 | published | 6 | 0.621 | 0.724 | 1.49 | 1/1 | 0.833 | 11 | 0.000 |
| SES | FS-method | 10 | 0.620 | 0.648 | 1.65 | 1/1 | 0.200 | 1 | 0.000 |
| RFE | FS-method | 10 | 0.620 | 0.647 | 1.65 | 1/1 | 0.000 | 0 | 0.000 |
| Univariate-Cox | FS-method | 10 | 0.609 | 0.647 | 1.55 | 1/1 | 0.100 | 0 | 0.000 |
| Random-Forest | FS-method | 10 | 0.520 | 0.532 | 1.07 | 0/1 | 0.000 | 0 | 0.000 |

### OV — 9 panels (1 published, 6 FS-method, 1 deployed, 1 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| Stem7 | published | 7 | 0.577 | 0.611 | 1.25 | 1/4 | 0.571 | 2 | 0.143 |
| LASSO-Cox | FS-method | 20 | 0.559 | 0.594 | 1.18 | 1/4 | 0.150 | 0 | 0.000 |
| **pathway-4split-20** | pathway-4split | 20 | 0.558 | 0.592 | 1.13 | 1/4 | 0.650 | 14 | 0.100 |
| **ours-34** | deployed | 34 | 0.557 | 0.562 | 1.22 | 3/4 | 0.029 | 0 | 0.000 |
| SES | FS-method | 20 | 0.554 | 0.562 | 1.19 | 1/4 | 0.300 | 3 | 0.000 |
| Univariate-Cox | FS-method | 20 | 0.548 | 0.556 | 1.18 | 1/4 | 0.350 | 6 | 0.000 |
| FBED | FS-method | 20 | 0.520 | 0.546 | 1.04 | 0/4 | 0.100 | 0 | 0.000 |
| RFE | FS-method | 20 | 0.520 | 0.529 | 1.05 | 1/4 | 0.250 | 2 | 0.000 |
| Random-Forest | FS-method | 20 | 0.496 | 0.495 | 0.98 | 0/4 | 0.200 | 1 | 0.000 |

### PAAD — 8 panels (0 published, 6 FS-method, 1 deployed, 1 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| **ours** | deployed | 6 | 0.617 | 0.639 | 1.48 | 3/3 | 0.500 | 0 | 0.000 |
| **pathway4split-5** | pathway-4split | 5 | 0.611 | 0.715 | 1.46 | 3/3 | 0.200 | 0 | 0.400 |
| Univariate-Cox-12 | FS-method | 6 | 0.601 | 0.619 | 1.41 | 3/3 | 0.000 | 0 | 0.000 |
| LASSO-Cox-12 | FS-method | 6 | 0.590 | 0.618 | 1.34 | 2/3 | 0.167 | 0 | 0.000 |
| Random-Forest-12 | FS-method | 6 | 0.590 | 0.585 | 1.33 | 1/3 | 0.500 | 2 | 0.000 |
| SES-12 | FS-method | 6 | 0.588 | 0.624 | 1.33 | 2/3 | 0.000 | 0 | 0.000 |
| FBED-12 | FS-method | 6 | 0.584 | 0.658 | 1.45 | 2/3 | 0.000 | 0 | 0.000 |
| RFE-12 | FS-method | 6 | 0.579 | 0.659 | 1.36 | 2/3 | 0.500 | 0 | 0.000 |

### SKCM — 16 panels (6 published, 6 FS-method, 1 deployed, 1 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| Ayers-IFNg-10 | published | 10 | 0.635 | 0.745 | 1.59 | 3/3 | 0.800 | 19 | 0.000 |
| TIS-18 | published | 18 | 0.619 | 0.744 | 1.50 | 3/3 | 0.722 | 21 | 0.000 |
| Ferr-Ping-10 | published | 10 | 0.618 | 0.690 | 1.51 | 2/3 | 0.400 | 4 | 0.000 |
| Immune-Wang-5 | published | 5 | 0.611 | 0.687 | 1.46 | 2/3 | 0.400 | 1 | 0.000 |
| DecisionDx-31GEP | published | 27 | 0.602 | 0.688 | 1.42 | 2/3 | 0.259 | 2 | 0.037 |
| **ours-25 (MS panel)** | deployed | 25 | 0.600 | 0.703 | 1.37 | 1/3 | 0.320 | 8 | 0.000 |
| Random-Forest | FS-method | 20 | 0.587 | 0.646 | 1.36 | 2/3 | — | — | — |
| Ferr-Xu-8 | published | 8 | 0.586 | 0.681 | 1.31 | 2/3 | 0.875 | 3 | 0.000 |
| FBED | FS-method | 20 | 0.581 | 0.678 | 1.27 | 0/3 | — | — | — |
| **pathway-4split-20** | pathway-4split | 13 | 0.578 | 0.623 | 1.25 | 1/3 | 0.538 | 9 | 0.000 |
| SES | FS-method | 20 | 0.569 | 0.719 | 1.27 | 1/3 | — | — | — |
| Univariate-Cox | FS-method | 20 | 0.568 | 0.670 | 1.24 | 0/3 | — | — | — |
| naive-25 | null-control | 24 | 0.564 | — | — | — | — | — | — |
| LASSO-Cox | FS-method | 20 | 0.563 | 0.655 | 1.21 | 0/3 | — | — | — |
| RFE | FS-method | 20 | 0.546 | 0.614 | 1.17 | 0/3 | — | — | — |
| random-25 | null-control | 24 | 0.459 | — | — | — | — | — | — |

### STAD — 11 panels (3 published, 6 FS-method, 1 deployed, 1 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| Consensus9 | published | 9 | 0.623 | 0.660 | 1.62 | 3/3 | 0.222 | 0 | 0.000 |
| Robust13 | published | 13 | 0.613 | 0.635 | 1.46 | 3/3 | 0.000 | 0 | 0.000 |
| Univariate-Cox | FS-method | 20 | 0.593 | 0.607 | 1.40 | 3/3 | 0.100 | 0 | 0.000 |
| RFE | FS-method | 20 | 0.590 | 0.603 | 1.38 | 3/3 | 0.150 | 1 | 0.000 |
| FBED | FS-method | 20 | 0.589 | 0.602 | 1.37 | 3/3 | 0.150 | 0 | 0.000 |
| SES | FS-method | 20 | 0.589 | 0.603 | 1.36 | 3/3 | 0.100 | 0 | 0.000 |
| LASSO-Cox | FS-method | 20 | 0.586 | 0.599 | 1.34 | 3/3 | 0.300 | 3 | 0.000 |
| Random-Forest | FS-method | 20 | 0.575 | 0.588 | 1.28 | 3/3 | 0.300 | 2 | 0.000 |
| **ours-12** | deployed | 12 | 0.570 | 0.588 | 1.29 | 2/3 | 0.000 | 0 | 0.000 |
| **pathway-4split-20** | pathway-4split | 5 | 0.561 | 0.570 | 1.27 | 2/3 | 0.600 | 1 | 0.000 |
| Immune6 | published | 6 | 0.531 | 0.529 | 1.16 | 2/3 | 0.500 | 1 | 0.167 |

### UVM — 10 panels (2 published, 6 FS-method, 1 deployed, 1 pathway-4split)

| panel | kind | n | mean ext C | ext AUC | ext HR/SD | sig | KEGG support | n_enr | frac_dep |
|---|---|--:|--:|--:|--:|:--:|--:|--:|--:|
| RFE | FS-method | 17 | 0.734 | 0.809 | 2.48 | 1/1 | 0.294 | 2 | 0.000 |
| **ours-17** | deployed | 17 | 0.732 | 0.830 | 2.62 | 1/1 | 0.235 | 1 | 0.000 |
| LASSO-Cox | FS-method | 17 | 0.731 | 0.821 | 2.53 | 1/1 | 0.294 | 2 | 0.000 |
| DecisionDx-UM-12 | published | 12 | 0.727 | 0.796 | 2.18 | 1/1 | 0.167 | 1 | 0.000 |
| FBED | FS-method | 17 | 0.721 | 0.784 | 2.27 | 1/1 | 0.000 | 0 | 0.000 |
| Random-Forest | FS-method | 17 | 0.719 | 0.804 | 2.26 | 1/1 | 0.000 | 0 | 0.000 |
| SES | FS-method | 17 | 0.717 | 0.791 | 2.52 | 1/1 | 0.176 | 1 | 0.000 |
| Univariate-Cox | FS-method | 17 | 0.716 | 0.798 | 2.50 | 1/1 | 0.176 | 1 | 0.000 |
| **pathway-4split-20** | pathway-4split | 2 | 0.669 | 0.691 | 1.79 | 1/1 | 0.500 | 0 | 0.000 |
| PRAME-only | published | 1 | 0.596 | 0.639 | 1.38 | 1/1 | 1.000 | 0 | 0.000 |