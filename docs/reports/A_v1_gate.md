# Model A v1 — frozen gate

Protocol `docs/A_v1_gate_protocol.md` (committed before fitting). 2849 development patients, 16 cohorts. Frozen as `frozen/model_A_v1/gate.json`.

- G1b minimum expressed universe genes (RNA-seq): 13186
- G2 OOD threshold (95th percentile of leave-one-cohort-out d²): 37.80
- G3 coherence thresholds (5th percentile per platform): Agilent 0.024, GPL570 0.013, GPL6884 0.038, GPL96 0.048, RNA-seq 0.028

## Withheld rate by cohort

`withheld_LOCO`: the OOD distance computed with the cohort left out of the gate's reference (the honest rate for a new hospital). `withheld_deployed`: with the frozen gate, whose reference includes the cohort.

| platform   | cohort    |   patients |   withheld_LOCO |   withheld_deployed |
|:-----------|:----------|-----------:|----------------:|--------------------:|
| Agilent    | I-SPY2    |        371 |           0.07  |               0.051 |
| GPL570     | GSE16446  |        114 |           0.114 |               0.114 |
| GPL570     | GSE32646  |        115 |           0.157 |               0.017 |
| GPL570     | GSE50948  |        156 |           0.064 |               0     |
| GPL570     | GSE66305  |         88 |           0.148 |               0.136 |
| GPL571     | GSE41998  |        253 |           0.13  |               0.111 |
| GPL6884    | GSE34138  |        177 |           0.09  |               0.051 |
| GPL96      | GSE20194  |         91 |           0.077 |               0.066 |
| GPL96      | GSE20271  |        178 |           0.124 |               0.045 |
| GPL96      | GSE22093  |         90 |           0.078 |               0.078 |
| GPL96      | GSE25066  |        465 |           0.017 |               0.011 |
| RNA-seq    | GSE164458 |        479 |           0.15  |               0.069 |
| RNA-seq    | GSE192341 |         85 |           0.035 |               0     |
| RNA-seq    | GSE240671 |         83 |           0.253 |               0.145 |
| RNA-seq    | GSE280902 |         55 |           0.036 |               0.018 |
| RNA-seq    | GSE341672 |         49 |           0.082 |               0.041 |

## Reasons (LOCO)

| cohort    |   module structure lost |   shown |   too few genes detected |   unlike the training samples |
|:----------|------------------------:|--------:|-------------------------:|------------------------------:|
| GSE164458 |                      27 |     407 |                        0 |                            45 |
| GSE16446  |                      13 |     101 |                        0 |                             0 |
| GSE192341 |                       0 |      82 |                        0 |                             3 |
| GSE20194  |                       2 |      84 |                        0 |                             5 |
| GSE20271  |                       6 |     156 |                        0 |                            16 |
| GSE22093  |                       7 |      83 |                        0 |                             0 |
| GSE240671 |                       3 |      62 |                        3 |                            15 |
| GSE25066  |                       5 |     457 |                        0 |                             3 |
| GSE280902 |                       1 |      53 |                        0 |                             1 |
| GSE32646  |                       0 |      97 |                        0 |                            18 |
| GSE34138  |                       9 |     161 |                        0 |                             7 |
| GSE341672 |                       0 |      45 |                        0 |                             4 |
| GSE41998  |                      28 |     220 |                        0 |                             5 |
| GSE50948  |                       0 |     146 |                        0 |                            10 |
| GSE66305  |                      11 |      75 |                        0 |                             2 |
| I-SPY2    |                      19 |     345 |                        0 |                             7 |

## Outcome rate of withheld vs shown patients (descriptive, no claim)

| group    |   patients |   residual_disease_rate |
|:---------|-----------:|------------------------:|
| shown    |       2574 |                   0.689 |
| withheld |        275 |                   0.655 |

