# P3.1 — which clinical decision could the score support?

Protocol: `docs/P3_decision_protocol.md` (committed before these numbers). No model fitted. Label 1 = residual disease. Promising = group rate at least 15 points from the subtype average, CI of the difference excluding 0.

## Summary

- **The score separates patients enough to matter in some subtypes.** In development (leave-one-cohort-out), the
  lowest fifth of HR+/HER2- tumours had twice the average pCR rate (30% vs 14%), and in HER2+ both ends were
  promising (lowest fifth 61% pCR vs 40%; highest fifth 79% residual disease vs 60%). In TNBC the development
  groups moved 10-13 points (below the 15-point bar), but on BrighTNess the lowest fifth had 75% pCR vs 49% and the
  highest fifth 74% residual disease vs 51%.
- **Advantage over clinical factors at a decision point: only one, HER2+ "likely residual disease".** Picking the
  top fifth by the gene score found 87% residual disease vs 69% when picking by T stage, node status, grade and age
  (+18 points [+1, +34], 197 HER2+ patients). It is one of eight such comparisons, not corrected for multiplicity,
  so it is a lead to confirm, not a finding. Everywhere else the gene score was better or equal on average but
  the CIs include 0. Adding the clinical factors to the score (K3) changed nothing.
- **The app's fixed percentile cut-offs do not travel between platforms.** On BrighTNess only 3 of 479 patients fell
  at or below the 20th percentile, because RNA-seq log2 input sits high relative to the training reference. Ranking
  within the cohort works (75% pCR); the fixed cut-off does not. A clinical test needs one locked assay with its own
  reference distribution and cut-offs. This is the strongest argument for P3.3 (one assay) below.
- **Candidate decision for Phase 3 (proposed, owner to decide):** HER2+ early breast cancer, identifying patients
  likely to have residual disease after standard chemotherapy plus anti-HER2 therapy (candidates for trials of
  escalated treatment), with TNBC as the second candidate. Promising here means worth a prospective study, not a
  test ready for one patient.

## Development: leave-one-cohort-out, fifths within cohort × subtype (2,117 patients)

| subtype   | group          | outcome          |   n |   rate |   ci_low |   ci_high |   subtype_average |   difference |   diff_ci_low |   diff_ci_high | promising   |
|:----------|:---------------|:-----------------|----:|-------:|---------:|----------:|------------------:|-------------:|--------------:|---------------:|:------------|
| HR+/HER2- | D1 lowest 20%  | pCR              | 166 |  0.295 |    0.225 |     0.365 |             0.140 |        0.155 |         0.098 |          0.215 | True        |
| HR+/HER2- | D2 highest 20% | residual disease | 166 |  0.946 |    0.911 |     0.977 |             0.860 |        0.086 |         0.049 |          0.122 | False       |
| HER2+     | D1 lowest 20%  | pCR              | 121 |  0.612 |    0.525 |     0.702 |             0.397 |        0.214 |         0.138 |          0.294 | True        |
| HER2+     | D2 highest 20% | residual disease | 121 |  0.785 |    0.708 |     0.858 |             0.603 |        0.182 |         0.114 |          0.255 | True        |
| TNBC      | D1 lowest 20%  | pCR              | 134 |  0.478 |    0.394 |     0.563 |             0.344 |        0.134 |         0.059 |          0.209 | False       |
| TNBC      | D2 highest 20% | residual disease | 134 |  0.754 |    0.681 |     0.821 |             0.656 |        0.097 |         0.030 |          0.160 | False       |

## Versus clinical factors (8 cohorts with T, N, grade, age; 1,221 patients)

C1 = expression model (Model A v1); K2 = clinical factors only; K3 = both. Rates are of the group's own outcome (pCR for D1, residual disease for D2); higher is better.

| subtype   | group          | outcome          |    n | comparison   |   rate_new |   rate_base |   difference |   ci_low |   ci_high | advantage   |
|:----------|:---------------|:-----------------|-----:|:-------------|-----------:|------------:|-------------:|---------:|----------:|:------------|
| HR+/HER2- | D1 lowest 20%  | pCR              |  565 | C1 vs K2     |      0.265 |       0.205 |        0.060 |   -0.011 |     0.134 | False       |
| HR+/HER2- | D1 lowest 20%  | pCR              |  565 | K3 vs K2     |      0.265 |       0.205 |        0.060 |   -0.006 |     0.128 | False       |
| HR+/HER2- | D1 lowest 20%  | pCR              |  565 | K3 vs C1     |      0.265 |       0.265 |        0.000 |   -0.041 |     0.040 | False       |
| HR+/HER2- | D2 highest 20% | residual disease |  565 | C1 vs K2     |      0.973 |       0.920 |        0.053 |   -0.002 |     0.113 | False       |
| HR+/HER2- | D2 highest 20% | residual disease |  565 | K3 vs K2     |      0.973 |       0.920 |        0.053 |   -0.003 |     0.113 | False       |
| HR+/HER2- | D2 highest 20% | residual disease |  565 | K3 vs C1     |      0.973 |       0.973 |        0.000 |   -0.022 |     0.024 | False       |
| HER2+     | D1 lowest 20%  | pCR              |  197 | C1 vs K2     |      0.553 |       0.457 |        0.095 |   -0.088 |     0.286 | False       |
| HER2+     | D1 lowest 20%  | pCR              |  197 | K3 vs K2     |      0.553 |       0.457 |        0.095 |   -0.072 |     0.266 | False       |
| HER2+     | D1 lowest 20%  | pCR              |  197 | K3 vs C1     |      0.553 |       0.553 |        0.000 |   -0.108 |     0.114 | False       |
| HER2+     | D2 highest 20% | residual disease |  197 | C1 vs K2     |      0.868 |       0.692 |        0.176 |    0.006 |     0.345 | True        |
| HER2+     | D2 highest 20% | residual disease |  197 | K3 vs K2     |      0.842 |       0.692 |        0.150 |   -0.003 |     0.303 | False       |
| HER2+     | D2 highest 20% | residual disease |  197 | K3 vs C1     |      0.842 |       0.868 |       -0.026 |   -0.114 |     0.054 | False       |
| TNBC      | D1 lowest 20%  | pCR              |  459 | C1 vs K2     |      0.418 |       0.430 |       -0.013 |   -0.142 |     0.107 | False       |
| TNBC      | D1 lowest 20%  | pCR              |  459 | K3 vs K2     |      0.429 |       0.430 |       -0.002 |   -0.105 |     0.102 | False       |
| TNBC      | D1 lowest 20%  | pCR              |  459 | K3 vs C1     |      0.429 |       0.418 |        0.011 |   -0.056 |     0.078 | False       |
| TNBC      | D2 highest 20% | residual disease |  459 | C1 vs K2     |      0.780 |       0.800 |       -0.020 |   -0.138 |     0.099 | False       |
| TNBC      | D2 highest 20% | residual disease |  459 | K3 vs K2     |      0.780 |       0.800 |       -0.020 |   -0.124 |     0.084 | False       |
| TNBC      | D2 highest 20% | residual disease |  459 | K3 vs C1     |      0.780 |       0.780 |        0.000 |   -0.050 |     0.047 | False       |
| all       | D1 lowest 20%  | pCR              | 1221 | C1 vs K2     |      0.368 |       0.326 |        0.042 |   -0.024 |     0.109 | False       |
| all       | D1 lowest 20%  | pCR              | 1221 | K3 vs K2     |      0.372 |       0.326 |        0.046 |   -0.012 |     0.107 | False       |
| all       | D1 lowest 20%  | pCR              | 1221 | K3 vs C1     |      0.372 |       0.368 |        0.004 |   -0.032 |     0.042 | False       |
| all       | D2 highest 20% | residual disease | 1221 | C1 vs K2     |      0.884 |       0.839 |        0.045 |   -0.016 |     0.105 | False       |
| all       | D2 highest 20% | residual disease | 1221 | K3 vs K2     |      0.880 |       0.839 |        0.041 |   -0.014 |     0.097 | False       |
| all       | D2 highest 20% | residual disease | 1221 | K3 vs C1     |      0.880 |       0.884 |       -0.004 |   -0.030 |     0.020 | False       |

## Locked cohorts (descriptive; opened once in P2.5)

| subtype           | group                           | outcome          |   n |   rate |   ci_low |   ci_high |   subtype_average |   difference |   diff_ci_low |   diff_ci_high | promising   |
|:------------------|:--------------------------------|:-----------------|----:|-------:|---------:|----------:|------------------:|-------------:|--------------:|---------------:|:------------|
| HR+/HER2-         | D1 lowest 20% (within stratum)  | pCR              |  21 |  0.286 |    0.100 |     0.478 |             0.115 |        0.170 |         0.014 |          0.339 | True        |
| HR+/HER2-         | D2 highest 20% (within stratum) | residual disease |  21 |  0.905 |    0.760 |     1.000 |             0.885 |        0.020 |        -0.113 |          0.125 | False       |
| HR+/HER2-         | D1 app percentile <= 20         | pCR              |  24 |  0.250 |    0.087 |     0.424 |             0.115 |        0.135 |        -0.001 |          0.275 | False       |
| HR+/HER2-         | D2 app percentile >= 80         | residual disease |  17 |  0.882 |    0.706 |     1.000 |             0.885 |       -0.002 |        -0.168 |          0.125 | False       |
| TNBC              | D1 lowest 20% (within stratum)  | pCR              | 120 |  0.708 |    0.623 |     0.791 |             0.475 |        0.233 |         0.156 |          0.307 | True        |
| TNBC              | D2 highest 20% (within stratum) | residual disease | 120 |  0.708 |    0.628 |     0.787 |             0.525 |        0.183 |         0.108 |          0.252 | True        |
| TNBC              | D1 app percentile <= 20         | pCR              |  56 |  0.446 |    0.316 |     0.580 |             0.475 |       -0.029 |        -0.155 |          0.097 | False       |
| TNBC              | D2 app percentile >= 80         | residual disease | 119 |  0.697 |    0.615 |     0.780 |             0.525 |        0.173 |         0.095 |          0.245 | True        |
| TNBC (BrighTNess) | D1 lowest 20% (within stratum)  | pCR              |  95 |  0.747 |    0.657 |     0.828 |             0.493 |        0.255 |         0.173 |          0.331 | True        |
| TNBC (BrighTNess) | D2 highest 20% (within stratum) | residual disease |  95 |  0.737 |    0.648 |     0.828 |             0.507 |        0.230 |         0.151 |          0.312 | True        |
| TNBC (BrighTNess) | D1 app percentile <= 20         | pCR              |   3 |  0.667 |    0.000 |     1.000 |             0.493 |        0.174 |        -0.497 |          0.539 | False       |
| TNBC (BrighTNess) | D2 app percentile >= 80         | residual disease | 112 |  0.705 |    0.617 |     0.788 |             0.507 |        0.198 |         0.126 |          0.277 | True        |

## Residual-disease rate by fifth of the score

| set                        |   q |   n |   residual_disease_rate |
|:---------------------------|----:|----:|------------------------:|
| HR+/HER2-                  |   1 | 166 |                   0.705 |
| HR+/HER2-                  |   2 | 166 |                   0.813 |
| HR+/HER2-                  |   3 | 166 |                   0.880 |
| HR+/HER2-                  |   4 | 166 |                   0.958 |
| HR+/HER2-                  |   5 | 166 |                   0.946 |
| HER2+                      |   1 | 121 |                   0.388 |
| HER2+                      |   2 | 123 |                   0.488 |
| HER2+                      |   3 | 121 |                   0.645 |
| HER2+                      |   4 | 123 |                   0.707 |
| HER2+                      |   5 | 121 |                   0.785 |
| TNBC                       |   1 | 134 |                   0.522 |
| TNBC                       |   2 | 138 |                   0.659 |
| TNBC                       |   3 | 134 |                   0.597 |
| TNBC                       |   4 | 138 |                   0.746 |
| TNBC                       |   5 | 134 |                   0.754 |
| HR+/HER2- (locked)         |   1 |  21 |                   0.714 |
| HR+/HER2- (locked)         |   2 |  20 |                   0.850 |
| HR+/HER2- (locked)         |   3 |  22 |                   1.000 |
| HR+/HER2- (locked)         |   4 |  20 |                   0.950 |
| HR+/HER2- (locked)         |   5 |  21 |                   0.905 |
| TNBC (locked)              |   1 | 120 |                   0.292 |
| TNBC (locked)              |   2 | 121 |                   0.554 |
| TNBC (locked)              |   3 | 122 |                   0.549 |
| TNBC (locked)              |   4 | 121 |                   0.521 |
| TNBC (locked)              |   5 | 120 |                   0.708 |
| TNBC (BrighTNess) (locked) |   1 |  95 |                   0.253 |
| TNBC (BrighTNess) (locked) |   2 |  96 |                   0.521 |
| TNBC (BrighTNess) (locked) |   3 |  97 |                   0.526 |
| TNBC (BrighTNess) (locked) |   4 |  96 |                   0.500 |
| TNBC (BrighTNess) (locked) |   5 |  95 |                   0.737 |
