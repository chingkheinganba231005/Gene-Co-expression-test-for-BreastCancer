# O10a — benchmark on the training studies (LODO)

Protocol: `docs/O10_benchmark_protocol.md` (pre-declared, committed before any real-label metric). BrighTNess remains locked. y = 1 residual disease.

## Primary result

**Hypothesis NOT SUPPORTED.** Decision rule (verbatim): supported if Δ > 0, permutation p < 0.05 **and** the bootstrap 95% CI excludes 0.

| quantity | value |
|---|---|
| AUROC within study × subtype, R1 (subtype + prolif + immune) | 0.612 |
| AUROC within study × subtype, R2 (+ module hub scores) | 0.587 |
| Δ = R2 − R1 (paired bootstrap 95% CI, 30 reps) | -0.024 [-0.063, 0.014] |
| conditional permutation p (one-sided, B = 3) | 0.7500 |
| permutation null Δ: mean / 95th percentile | -0.016 / +0.008 |

## R0 — random gene sets (secondary)

3 draws of size-matched random gene sets in place of the module hub sets (R2 pipeline, elastic net): AUROC_ws mean 0.549, 5th–95th percentile 0.528–0.577. Real R2 = 0.587 (percentile 100 of the random draws); R1 = 0.612.

## All rungs and models (secondary; estimate [95% bootstrap CI])

|                                                     | enet R1              | enet R2              | enet R3              | xgb R1               | xgb R2               | xgb R3               |
|:----------------------------------------------------|:---------------------|:---------------------|:---------------------|:---------------------|:---------------------|:---------------------|
| AUROC within study×subtype (primary form)           | 0.612 [0.528, 0.673] | 0.587 [0.519, 0.643] | 0.579 [0.535, 0.632] | 0.630 [0.568, 0.691] | 0.619 [0.528, 0.682] | 0.627 [0.568, 0.687] |
| AUROC within subtype, pooled (null ≈ 0.39–0.40, O8) | 0.454 [0.419, 0.483] | 0.454 [0.427, 0.481] | 0.460 [0.423, 0.488] | 0.513 [0.472, 0.547] | 0.523 [0.461, 0.585] | 0.526 [0.483, 0.559] |
| AUROC pooled                                        | 0.649 [0.626, 0.668] | 0.603 [0.582, 0.633] | 0.584 [0.551, 0.620] | 0.681 [0.648, 0.703] | 0.637 [0.594, 0.664] | 0.575 [0.531, 0.604] |
| AUPRC pooled                                        | 0.697 [0.680, 0.719] | 0.656 [0.643, 0.679] | 0.633 [0.612, 0.662] | 0.712 [0.692, 0.742] | 0.655 [0.620, 0.701] | 0.623 [0.596, 0.653] |
| Brier (excl. GSE280902)                             | 0.237 [0.231, 0.244] | 0.242 [0.235, 0.248] | 0.258 [0.247, 0.266] | 0.222 [0.210, 0.234] | 0.238 [0.224, 0.249] | 0.255 [0.245, 0.265] |
| calibration intercept (excl. GSE280902; ideal 0)    | 0.294 [0.259, 0.309] | 0.308 [0.269, 0.337] | 0.343 [0.283, 0.399] | 0.120 [0.081, 0.146] | 0.076 [0.017, 0.114] | 0.289 [0.235, 0.326] |
| calibration slope (excl. GSE280902; ideal 1)        | 0.774 [0.602, 0.974] | 0.622 [0.481, 0.805] | 0.301 [0.185, 0.511] | 0.849 [0.635, 1.090] | 0.564 [0.401, 0.776] | 0.312 [0.085, 0.561] |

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
| main (reference)            | 272 |         0.612 |         0.587 | -0.024 [-0.063, 0.014] |
| 1a without GSE341672 strata | 223 |         0.6   |         0.583 | -0.016 [-0.059, 0.026] |
| 1b refit without GSE341672  | 223 |         0.599 |         0.662 | 0.063 [-0.016, 0.111]  |
| 2a TNBC strata only         | 133 |         0.641 |         0.652 | 0.012 [-0.051, 0.080]  |
| 2b refit on TNBC only       | 133 |         0.579 |         0.63  | 0.051 [-0.027, 0.126]  |
| 3 + GSE163882 in training   | 272 |         0.66  |         0.646 | -0.014 [-0.042, 0.022] |

1b and 2b refit the models; feature definitions (networks) are unchanged.

## GSE163882 as an extra external set (deployment models)

| rung   | model   |   n | auroc_within_subtype [95% CI]   |   mean_predicted |   observed_rd_rate |
|:-------|:--------|----:|:--------------------------------|-----------------:|-------------------:|
| R1     | enet    | 191 | 0.704 [0.643, 0.762]            |            0.574 |              0.618 |
| R1     | xgb     | 191 | 0.607 [0.541, 0.707]            |            0.601 |              0.618 |
| R2     | enet    | 191 | 0.697 [0.618, 0.768]            |            0.543 |              0.618 |
| R2     | xgb     | 191 | 0.660 [0.594, 0.761]            |            0.565 |              0.618 |
| R3     | enet    | 191 | 0.687 [0.605, 0.757]            |            0.562 |              0.618 |
| R3     | xgb     | 191 | 0.654 [0.587, 0.729]            |            0.584 |              0.618 |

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

