# O10a — benchmark on the training studies (LODO)

Protocol: `docs/O10_benchmark_protocol.md` (pre-declared, committed before any real-label metric). BrighTNess remains locked. y = 1 residual disease.

## Primary result

**Hypothesis NOT SUPPORTED.** Decision rule (verbatim): supported if Δ > 0, permutation p < 0.05 **and** the bootstrap 95% CI excludes 0.

| quantity | value |
|---|---|
| AUROC within study × subtype, R1 (subtype + prolif + immune) | 0.612 |
| AUROC within study × subtype, R2 (+ module hub scores) | 0.587 |
| Δ = R2 − R1 (paired bootstrap 95% CI, 2000 reps) | -0.024 [-0.077, 0.027] |
| conditional permutation p (one-sided, B = 500) | 0.4770 |
| permutation null Δ: mean / 95th percentile | -0.028 / +0.005 |

## R0 — random gene sets (secondary)

200 draws of size-matched random gene sets in place of the module hub sets (R2 pipeline, elastic net): AUROC_ws mean 0.596, 5th–95th percentile 0.555–0.649. Real R2 = 0.587 (percentile 43 of the random draws); R1 = 0.612.

## All rungs and models (secondary; estimate [95% bootstrap CI])

|                                                     | enet R1              | enet R2              | enet R3              | xgb R1               | xgb R2               | xgb R3               |
|:----------------------------------------------------|:---------------------|:---------------------|:---------------------|:---------------------|:---------------------|:---------------------|
| AUROC within study×subtype (primary form)           | 0.612 [0.540, 0.676] | 0.587 [0.514, 0.655] | 0.579 [0.513, 0.645] | 0.630 [0.546, 0.711] | 0.619 [0.533, 0.701] | 0.627 [0.552, 0.703] |
| AUROC within subtype, pooled (null ≈ 0.39–0.40, O8) | 0.454 [0.422, 0.484] | 0.454 [0.421, 0.488] | 0.460 [0.420, 0.504] | 0.513 [0.455, 0.572] | 0.523 [0.456, 0.590] | 0.526 [0.473, 0.582] |
| AUROC pooled                                        | 0.649 [0.628, 0.668] | 0.603 [0.574, 0.631] | 0.584 [0.550, 0.620] | 0.681 [0.648, 0.714] | 0.637 [0.592, 0.680] | 0.575 [0.532, 0.622] |
| AUPRC pooled                                        | 0.697 [0.677, 0.721] | 0.656 [0.632, 0.683] | 0.633 [0.605, 0.669] | 0.712 [0.685, 0.753] | 0.655 [0.613, 0.710] | 0.623 [0.583, 0.670] |
| Brier (excl. GSE280902)                             | 0.237 [0.231, 0.244] | 0.242 [0.233, 0.251] | 0.258 [0.245, 0.271] | 0.222 [0.210, 0.234] | 0.238 [0.225, 0.252] | 0.255 [0.243, 0.267] |
| calibration intercept (excl. GSE280902; ideal 0)    | 0.294 [0.263, 0.325] | 0.308 [0.265, 0.349] | 0.343 [0.288, 0.399] | 0.120 [0.063, 0.179] | 0.076 [0.011, 0.143] | 0.289 [0.235, 0.345] |
| calibration slope (excl. GSE280902; ideal 1)        | 0.774 [0.592, 0.971] | 0.622 [0.412, 0.854] | 0.301 [0.089, 0.554] | 0.849 [0.644, 1.100] | 0.564 [0.349, 0.784] | 0.312 [0.031, 0.621] |

Base rate of residual disease in the training studies: 154/272 = 0.57.

## AUROC per study × subtype stratum (elastic net)

|                                    |    R1 |    R2 |    R3 |
|:-----------------------------------|------:|------:|------:|
| ('GSE192341', 'HR+/HER2-', 35, 32) | 0.646 | 0.49  | 0.651 |
| ('GSE192341', 'TNBC', 50, 29)      | 0.709 | 0.745 | 0.672 |
| ('GSE240671', 'HER2+', 31, 14)     | 0.5   | 0.5   | 0.5   |
| ('GSE240671', 'HR+/HER2-', 30, 26) | 0.5   | 0.5   | 0.5   |
| ('GSE240671', 'TNBC', 22, 10)      | 0.5   | 0.5   | 0.5   |
| ('GSE280902', 'HER2+', 18, 7)      | 0.688 | 0.623 | 0.545 |
| ('GSE280902', 'HR+/HER2-', 25, 16) | 0.625 | 0.562 | 0.528 |
| ('GSE280902', 'TNBC', 12, 5)       | 0.514 | 0.743 | 0.686 |
| ('GSE341672', 'TNBC', 49, 15)      | 0.665 | 0.604 | 0.58  |

Small strata (e.g. 3–4 pCR) give very noisy AUROCs; the primary metric weights by size.

## Per held-out study (elastic net)

| rung   | held_out_study   |   auroc_within_subtype |   observed_rd_rate |   mean_predicted |   calib_intercept |   calib_slope |
|:-------|:-----------------|-----------------------:|-------------------:|-----------------:|------------------:|--------------:|
| R1     | GSE192341        |                  0.683 |              0.718 |            0.474 |             1.237 |         1.393 |
| R1     | GSE240671        |                  0.5   |              0.602 |            0.551 |             0.213 |        79.052 |
| R1     | GSE280902        |                  0.622 |              0.509 |            0.622 |            -0.625 |         0.463 |
| R1     | GSE341672        |                  0.665 |              0.306 |            0.519 |            -0.899 |         2.608 |
| R2     | GSE192341        |                  0.64  |              0.718 |            0.487 |             1.217 |         1.238 |
| R2     | GSE240671        |                  0.5   |              0.602 |            0.508 |           nan     |       nan     |
| R2     | GSE280902        |                  0.622 |              0.509 |            0.583 |            -0.408 |         0.493 |
| R2     | GSE341672        |                  0.604 |              0.306 |            0.563 |            -1.123 |         0.779 |
| R3     | GSE192341        |                  0.664 |              0.718 |            0.44  |             1.423 |         1.192 |
| R3     | GSE240671        |                  0.5   |              0.602 |            0.513 |           nan     |       nan     |
| R3     | GSE280902        |                  0.568 |              0.509 |            0.535 |            -0.142 |         0.487 |
| R3     | GSE341672        |                  0.58  |              0.306 |            0.603 |            -1.335 |         0.482 |

Calibration per study shows the transportability of the intercept: the observed residual-disease rate differs between studies (design and population), and no study term is available online. GSE280902 is a balanced design (no calibration claims).

## Sensitivity analyses (exploratory; R1 vs R2, elastic net, AUROC within study × subtype)

| analysis                    |   n |   R1_auroc_ws |   R2_auroc_ws | delta [95% CI]         |
|:----------------------------|----:|--------------:|--------------:|:-----------------------|
| main (reference)            | 272 |         0.612 |         0.587 | -0.024 [-0.077, 0.027] |
| 1a without GSE341672 strata | 223 |         0.6   |         0.583 | -0.016 [-0.070, 0.039] |
| 1b refit without GSE341672  | 223 |         0.599 |         0.662 | 0.063 [-0.012, 0.141]  |
| 2a TNBC strata only         | 133 |         0.641 |         0.652 | 0.012 [-0.061, 0.079]  |
| 2b refit on TNBC only       | 133 |         0.579 |         0.63  | 0.051 [-0.033, 0.131]  |
| 3 + GSE163882 in training   | 272 |         0.66  |         0.646 | -0.014 [-0.055, 0.024] |

1b and 2b refit the models; feature definitions (networks) are unchanged.

## GSE163882 as an extra external set (deployment models)

| rung   | model   |   n | auroc_within_subtype [95% CI]   |   mean_predicted |   observed_rd_rate |
|:-------|:--------|----:|:--------------------------------|-----------------:|-------------------:|
| R1     | enet    | 191 | 0.704 [0.628, 0.774]            |            0.574 |              0.618 |
| R1     | xgb     | 191 | 0.607 [0.508, 0.697]            |            0.601 |              0.618 |
| R2     | enet    | 191 | 0.697 [0.615, 0.776]            |            0.543 |              0.618 |
| R2     | xgb     | 191 | 0.660 [0.567, 0.747]            |            0.565 |              0.618 |
| R3     | enet    | 191 | 0.687 [0.597, 0.772]            |            0.562 |              0.618 |
| R3     | xgb     | 191 | 0.654 [0.567, 0.736]            |            0.584 |              0.618 |

Processed by a different pipeline (NCBI counts); see the O7 coherence offset.

## Quarantined samples (descriptive)

Predictions from the LODO model that held out their study, vs the passing samples of that study.

| rung   | study     | group       |   n |   median_p |   median_coherence |
|:-------|:----------|:------------|----:|-----------:|-------------------:|
| R1     | GSE240671 | quarantined |  10 |      0.548 |              0.078 |
| R1     | GSE240671 | passing     |  83 |      0.548 |              0.182 |
| R1     | GSE280902 | quarantined |   1 |      0.528 |              0.263 |
| R1     | GSE280902 | passing     |  55 |      0.473 |              0.133 |
| R2     | GSE240671 | quarantined |  10 |      0.508 |              0.078 |
| R2     | GSE240671 | passing     |  83 |      0.508 |              0.182 |
| R2     | GSE280902 | quarantined |   1 |      0.39  |              0.263 |
| R2     | GSE280902 | passing     |  55 |      0.45  |              0.133 |
| R3     | GSE240671 | quarantined |  10 |      0.513 |              0.078 |
| R3     | GSE240671 | passing     |  83 |      0.513 |              0.182 |
| R3     | GSE280902 | quarantined |   1 |      0.348 |              0.263 |
| R3     | GSE280902 | passing     |  55 |      0.46  |              0.133 |

