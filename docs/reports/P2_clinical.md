# P2.6 — clinical factors (clinico-genomic model)

Protocol: `docs/P2_clinical_protocol.md` (pre-declared). Leave-one-cohort-out over 14 cohorts; comparisons on the cohorts that record clinical factors. Development evidence.

## Decision

K3 − C1 = +0.006 [-0.011, +0.022] → **C1 goes to the locked test.**

## Comparisons (AUROC within cohort × subtype; bootstrap 95% CIs)

| comparison                                    |   estimate |   ci_low |   ci_high |   base |   new |    n |
|:----------------------------------------------|-----------:|---------:|----------:|-------:|------:|-----:|
| K3 vs C1 (primary, evaluation cohorts)        |      0.006 |   -0.011 |     0.022 |  0.673 | 0.679 | 1221 |
| K3 vs K2 (expression added to clinical)       |      0.069 |    0.031 |     0.108 |  0.61  | 0.679 | 1221 |
| C1 vs K2 (expression alone vs clinical alone) |      0.063 |    0.016 |     0.111 |  0.61  | 0.673 | 1221 |
| K3 vs C1, all 14 cohorts                      |      0.002 |   -0.009 |     0.012 |  0.676 | 0.677 | 2117 |
| HER2+: K3 vs C1                               |     -0.005 |   -0.05  |     0.039 |  0.693 | 0.688 |  197 |
| HER2+: K3 vs K2                               |      0.127 |    0.043 |     0.209 |  0.561 | 0.688 |  197 |
| HR+/HER2-: K3 vs C1                           |     -0.002 |   -0.024 |     0.019 |  0.727 | 0.726 |  565 |
| HR+/HER2-: K3 vs K2                           |      0.083 |    0.026 |     0.141 |  0.643 | 0.726 |  565 |
| TNBC: K3 vs C1                                |      0.021 |   -0.007 |     0.047 |  0.597 | 0.619 |  459 |
| TNBC: K3 vs K2                                |      0.028 |   -0.042 |     0.095 |  0.591 | 0.619 |  459 |

## Clinical factor availability (fraction of included patients)

| cohort    |   cT |   cN |   grade |   age |
|:----------|-----:|-----:|--------:|------:|
| GSE16446  | 1    | 1    |    0.96 |  0    |
| GSE192341 | 0.85 | 0.85 |    0    |  0.85 |
| GSE20194  | 0.98 | 0.99 |    0.88 |  0.99 |
| GSE20271  | 0.99 | 0.99 |    0.83 |  1    |
| GSE22093  | 1    | 0.48 |    0.88 |  0.99 |
| GSE240671 | 0.99 | 0.64 |    1    |  1    |
| GSE25066  | 1    | 1    |    0.94 |  1    |
| GSE280902 | 0    | 0    |    0    |  0    |
| GSE32646  | 1    | 1    |    1    |  1    |
| GSE34138  | 0    | 0    |    0    |  0    |
| GSE341672 | 0    | 0    |    0    |  0    |
| GSE50948  | 0    | 0    |    0.99 |  1    |
| GSE66305  | 0    | 0    |    0    |  0    |
| I-SPY2    | 0    | 0    |    0    |  0    |

## Coefficients of the K3 fit on all cohorts (per SD of the centred factor)

| feature   |   coef_per_unit |   coef_per_sd |
|:----------|----------------:|--------------:|
| prolif    |          -2.94  |        -0.305 |
| immune    |          -3.282 |        -0.284 |
| cT        |           0.199 |         0.122 |
| cN        |           0.014 |         0.005 |
| grade     |          -0.361 |        -0.143 |
| age       |           0.065 |         0.053 |

## AUROC per cohort × subtype (evaluation cohorts)

| cohort    | subtype   |   n |   RD |    C1 |    K2 |    K3 |
|:----------|:----------|----:|-----:|------:|------:|------:|
| GSE16446  | HER2+     |  32 |   24 | 0.667 | 0.388 | 0.583 |
| GSE16446  | TNBC      |  82 |   74 | 0.492 | 0.482 | 0.488 |
| GSE192341 | HR+/HER2- |  35 |   32 | 0.646 | 0.562 | 0.667 |
| GSE192341 | TNBC      |  50 |   29 | 0.727 | 0.597 | 0.745 |
| GSE20194  | HER2+     |  57 |   36 | 0.63  | 0.578 | 0.643 |
| GSE20194  | HR+/HER2- |  20 |   19 | 0.895 | 0.684 | 0.842 |
| GSE20194  | TNBC      |  14 |   11 | 0.909 | 0.091 | 0.848 |
| GSE20271  | HER2+     |  26 |   19 | 0.865 | 0.902 | 0.932 |
| GSE20271  | HR+/HER2- |  93 |   87 | 0.678 | 0.538 | 0.638 |
| GSE20271  | TNBC      |  59 |   46 | 0.681 | 0.657 | 0.672 |
| GSE22093  | HER2+     |  17 |   12 | 0.483 | 0.492 | 0.483 |
| GSE22093  | HR+/HER2- |  37 |   28 | 0.881 | 0.617 | 0.81  |
| GSE22093  | TNBC      |  36 |   23 | 0.572 | 0.664 | 0.629 |
| GSE240671 | HER2+     |  31 |   14 | 0.668 | 0.513 | 0.672 |
| GSE240671 | HR+/HER2- |  30 |   26 | 0.663 | 0.856 | 0.721 |
| GSE240671 | TNBC      |  22 |   10 | 0.758 | 0.746 | 0.742 |
| GSE25066  | HR+/HER2- | 295 |  259 | 0.719 | 0.699 | 0.739 |
| GSE25066  | TNBC      | 170 |  113 | 0.544 | 0.613 | 0.589 |
| GSE32646  | HER2+     |  34 |   22 | 0.818 | 0.511 | 0.792 |
| GSE32646  | HR+/HER2- |  55 |   50 | 0.78  | 0.456 | 0.744 |
| GSE32646  | TNBC      |  26 |   16 | 0.575 | 0.666 | 0.619 |

