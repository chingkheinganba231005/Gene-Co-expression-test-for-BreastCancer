# P2.5 — locked test of the frozen Model A v1

Protocol: `docs/P2_locked_test_protocol.md` (committed before the cohorts were opened). Run once; nothing refitted or recalibrated.

## Primary result

**Success criterion MET.** Pooled AUROC within strata of the frozen model (C1) over both locked cohorts: **0.639** [0.592, 0.685] (n = 732; one-sided permutation p = 0.0005). Development expectation: ≈ 0.68 overall, ≈ 0.61 within TNBC.

## Discrimination by set (C1 = frozen model; C2 = + module hub scores, secondary)

| set                   |   n |   residual_disease |   AUROC_C1 |   AUROC_C2 |   C1_ci_low |   C1_ci_high |   C2_minus_C1 |   delta_ci_low |   delta_ci_high |
|:----------------------|----:|-------------------:|-----------:|-----------:|------------:|-------------:|--------------:|---------------:|----------------:|
| BrighTNess arm C      | 122 |                 82 |      0.652 |      0.644 |       0.545 |        0.759 |        -0.007 |         -0.046 |           0.03  |
| BrighTNess arm B      | 121 |                 52 |      0.674 |      0.671 |       0.577 |        0.77  |        -0.002 |         -0.034 |           0.03  |
| BrighTNess arm A      | 236 |                109 |      0.664 |      0.66  |       0.589 |        0.732 |        -0.004 |         -0.03  |           0.023 |
| BrighTNess all arms   | 479 |                243 |      0.663 |      0.659 |       0.612 |        0.713 |        -0.004 |         -0.023 |           0.014 |
| GSE41998 all          | 253 |                184 |      0.594 |      0.579 |       0.495 |        0.687 |        -0.015 |         -0.045 |           0.01  |
| GSE41998 HER2+        |  24 |                 18 |      0.588 |      0.625 |       0.5   |        0.625 |         0.037 |          0     |           0.125 |
| GSE41998 HR+/HER2-    | 104 |                 92 |      0.663 |      0.634 |       0.462 |        0.857 |        -0.029 |         -0.082 |           0.016 |
| GSE41998 TNBC         | 125 |                 74 |      0.537 |      0.524 |       0.434 |        0.647 |        -0.014 |         -0.047 |           0.019 |
| TNBC (both cohorts)   | 604 |                317 |      0.637 |      0.631 |       0.592 |        0.683 |        -0.006 |         -0.022 |           0.009 |
| Pooled (both cohorts) | 732 |                427 |      0.639 |      0.631 |       0.592 |        0.685 |        -0.008 |         -0.023 |           0.006 |

## Calibration of the frozen probability (secondary)

| set                |   n |   observed_RD |   mean_predicted |   calib_intercept |   calib_slope |   mean_site_low |   mean_site_high | observed_inside_site_interval   |
|:-------------------|----:|--------------:|-----------------:|------------------:|--------------:|----------------:|-----------------:|:--------------------------------|
| BrighTNess arm C   | 122 |         0.672 |            0.697 |            -0.121 |         1.317 |           0.353 |            0.909 | True                            |
| BrighTNess arm B   | 121 |         0.43  |            0.693 |            -1.157 |         1.094 |           0.352 |            0.907 | True                            |
| BrighTNess arm A   | 236 |         0.462 |            0.694 |            -1.014 |         1.382 |           0.35  |            0.908 | True                            |
| GSE41998 HER2+     |  24 |         0.75  |            0.517 |             1.065 |         1.76  |           0.201 |            0.822 | True                            |
| GSE41998 HR+/HER2- | 104 |         0.885 |            0.812 |             0.602 |         0.842 |           0.516 |            0.948 | True                            |
| GSE41998 TNBC      | 125 |         0.592 |            0.553 |             0.167 |         0.19  |           0.232 |            0.84  | True                            |
| GSE41998 all       | 253 |         0.727 |            0.656 |             0.378 |         0.849 |           0.346 |            0.883 | True                            |

## Per stratum, with the percentile output

| cohort    | stratum                  |   n |   RD |   AUROC_C1 |   AUROC_C2 |   median_percentile_RD |   median_percentile_pCR |
|:----------|:-------------------------|----:|-----:|-----------:|-----------:|-----------------------:|------------------------:|
| GSE164458 | A                        | 236 |  109 |      0.664 |      0.66  |                  0.708 |                   0.639 |
| GSE164458 | B                        | 121 |   52 |      0.674 |      0.671 |                  0.726 |                   0.614 |
| GSE164458 | C                        | 122 |   82 |      0.652 |      0.644 |                  0.708 |                   0.587 |
| GSE41998  | HER2+|AC-ixabepilone     |  15 |   10 |      0.94  |      1     |                  0.475 |                   0.163 |
| GSE41998  | HER2+|AC-paclitaxel      |   9 |    8 |      0     |      0     |                  0.286 |                   0.8   |
| GSE41998  | HR+/HER2-|AC-ixabepilone |  53 |   47 |      0.702 |      0.656 |                  0.523 |                   0.234 |
| GSE41998  | HR+/HER2-|AC-paclitaxel  |  51 |   45 |      0.622 |      0.611 |                  0.448 |                   0.142 |
| GSE41998  | TNBC|AC-ixabepilone      |  64 |   40 |      0.59  |      0.583 |                  0.284 |                   0.18  |
| GSE41998  | TNBC|AC-paclitaxel       |  61 |   34 |      0.483 |      0.461 |                  0.247 |                   0.273 |

## Curation record

BrighTNess: 24613 symbols, 23437 mapped to Ensembl, 23398 genes; 479 patients
GSE164458 strata (class counts only):
| stratum   |   n |   residual_disease |
|:----------|----:|-------------------:|
| A         | 236 |                109 |
| B         | 121 |                 52 |
| C         | 122 |                 82 |

GSE41998 characteristic fields and value sets:
- `specimen name`: 279 distinct values
- `gender`: {'female': np.int64(279)}
- `age`: 50 distinct values
- `treatment arm`: {'Ixabepilone': np.int64(138), 'Paclitaxel': np.int64(127), 'none': np.int64(14)}
- `ac response`: {'partial response': np.int64(161), 'stable disease': np.int64(64), 'complete response': np.int64(40), 'unable to determine': np.int64(6), 'progressive disease': np.int64(5), '0': np.int64(3)}
- `basetms`: {'2 - 5 cm': np.int64(174), '> 5 cm': np.int64(99), 'not reported': np.int64(3), '< 2 cm': np.int64(3)}
- `er`: {'negative': np.int64(171), 'positive': np.int64(108)}
- `pr`: {'negative': np.int64(179), 'positive': np.int64(99), 'UNKNOWN': np.int64(1)}
- `her2stat`: {'negative': np.int64(251), 'positive': np.int64(28)}
- `her2`: {'other': np.int64(251), 'positive': np.int64(28)}
- `mnssl`: {'pre-menopausal': np.int64(136), 'post-menopausal': np.int64(124), 'peri-menopausal': np.int64(13), 'not reported': np.int64(6)}
- `pcr`: {'No': np.int64(184), 'Yes': np.int64(69), '0': np.int64(20), nan: np.int64(6)}
- `pcrrcb1`: {'No': np.int64(167), 'Yes': np.int64(86), '0': np.int64(20), nan: np.int64(6)}
Chosen fields: label `pcr`, ER `er`, PR `pr`, HER2 `her2stat`, arm `treatment arm`, timepoint `None`
Exclusions: {'NO_OUTCOME': 26}
GSE41998: 253 patients included
GSE41998 strata (class counts only):
| stratum                  |   n |   residual_disease |
|:-------------------------|----:|-------------------:|
| HER2+|AC-ixabepilone     |  15 |                 10 |
| HER2+|AC-paclitaxel      |   9 |                  8 |
| HR+/HER2-|AC-ixabepilone |  53 |                 47 |
| HR+/HER2-|AC-paclitaxel  |  51 |                 45 |
| TNBC|AC-ixabepilone      |  64 |                 40 |
| TNBC|AC-paclitaxel       |  61 |                 34 |


