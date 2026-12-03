# O9 — uncertainty and abstention

Protocol: `docs/O9_uncertainty_protocol.md` (pre-declared). Base models: elastic net R1 and R2, inner tuning on AUROC within study × subtype (E1 criterion), nested in the LODO folds. Calibration metrics exclude GSE280902 (balanced design).

## Targets

| rung   | target                                          | pass   | detail                                                  |
|:-------|:------------------------------------------------|:-------|:--------------------------------------------------------|
| R1     | T1 Venn–Abers calibration (pooled)              | False  | slope 0.52 [0.42, 0.63]; intercept 0.13 [0.07, 0.20]    |
| R1     | T2 site interval covers study RD rate (≥3 of 4) | True   | 3 of 4                                                  |
| R1     | T3 gate: ≤15% of included, more of quarantined  | True   | included 11.0%; quarantined 90.9%                       |
| R1     | T4 gate catches the largest FFPE-like shifts    | True   | withheld 52.4% of top-10% |Δp| vs 36.2% of the rest     |
| R2     | T1 Venn–Abers calibration (pooled)              | False  | slope 0.79 [0.74, 0.83]; intercept -0.15 [-0.17, -0.14] |
| R2     | T2 site interval covers study RD rate (≥3 of 4) | True   | 3 of 4                                                  |
| R2     | T3 gate: ≤15% of included, more of quarantined  | True   | included 11.0%; quarantined 90.9%                       |
| R2     | T4 gate catches the largest FFPE-like shifts    | True   | withheld 39.7% of top-10% |Δp| vs 37.7% of the rest     |

## 1. Venn–Abers calibration (pooled LODO held-out, excl. GSE280902)

| rung   | probability   | metric                  |   estimate |   ci_low |   ci_high |
|:-------|:--------------|:------------------------|-----------:|---------:|----------:|
| R1     | p_raw         | brier                   |      0.213 |    0.205 |     0.221 |
| R1     | p_raw         | logloss                 |      0.612 |    0.595 |     0.631 |
| R1     | p_raw         | calib_intercept         |      0.149 |    0.111 |     0.187 |
| R1     | p_raw         | calib_slope             |      1.011 |    0.84  |     1.192 |
| R1     | p_va          | brier                   |      0.233 |    0.221 |     0.246 |
| R1     | p_va          | logloss                 |      0.664 |    0.632 |     0.7   |
| R1     | p_va          | calib_intercept         |      0.132 |    0.066 |     0.198 |
| R1     | p_va          | calib_slope             |      0.519 |    0.42  |     0.628 |
| R1     | p_raw         | auroc_ws (all held-out) |      0.667 |  nan     |   nan     |
| R1     | p_va          | auroc_ws (all held-out) |      0.61  |  nan     |   nan     |
| R2     | p_raw         | brier                   |      0.213 |    0.207 |     0.221 |
| R2     | p_raw         | logloss                 |      0.613 |    0.597 |     0.631 |
| R2     | p_raw         | calib_intercept         |      0.036 |   -0.002 |     0.074 |
| R2     | p_raw         | calib_slope             |      1.134 |    0.93  |     1.342 |
| R2     | p_va          | brier                   |      0.229 |    0.226 |     0.232 |
| R2     | p_va          | logloss                 |      0.641 |    0.634 |     0.647 |
| R2     | p_va          | calib_intercept         |     -0.153 |   -0.168 |    -0.138 |
| R2     | p_va          | calib_slope             |      0.79  |    0.743 |     0.834 |
| R2     | p_raw         | auroc_ws (all held-out) |      0.642 |  nan     |   nan     |
| R2     | p_va          | auroc_ws (all held-out) |      0.571 |  nan     |   nan     |

## Per study (LODO held-out; GSE163882 scored by the `all` fold)

`covered_*`: observed residual-disease rate inside the mean interval.

| rung   | study     |   n |   observed_RD_rate |   mean_p_raw |   mean_p_va |   mean_p0 |   mean_p1 |   mean_site_lo |   mean_site_hi |   width_va_median |   width_va_p90 |   width_site_median |   auroc_raw |   auroc_va | covered_va   | covered_site   |   brier_raw |   logloss_raw |   calib_intercept_raw |   calib_slope_raw |   brier_va |   logloss_va |   calib_intercept_va |   calib_slope_va |
|:-------|:----------|----:|-------------------:|-------------:|------------:|----------:|----------:|---------------:|---------------:|------------------:|---------------:|--------------------:|------------:|-----------:|:-------------|:---------------|------------:|--------------:|----------------------:|------------------:|-----------:|-------------:|---------------------:|-----------------:|
| R1     | GSE163882 | 191 |              0.618 |        0.59  |       0.594 |     0.584 |     0.617 |          0.074 |          0.973 |             0.019 |          0.086 |               0.927 |       0.702 |      0.671 | False        | True           |       0.204 |         0.588 |                 0.135 |             1.073 |      0.204 |        0.589 |                0.118 |            0.97  |
| R1     | GSE192341 |  85 |              0.718 |        0.496 |       0.483 |     0.42  |     0.525 |          0.321 |          0.652 |             0.1   |          0.19  |               0.272 |       0.683 |      0.694 | False        | False          |       0.217 |         0.621 |                 1.106 |             1.424 |      0.246 |        0.711 |                1.708 |            0.651 |
| R1     | GSE240671 |  83 |              0.602 |        0.629 |       0.626 |     0.608 |     0.69  |          0.007 |          0.998 |             0.041 |          0.195 |               0.994 |       0.675 |      0.651 | False        | True           |       0.188 |         0.557 |                -0.129 |             1.371 |      0.188 |        0.557 |               -0.117 |            1.275 |
| R1     | GSE280902 |  55 |              0.509 |        0.631 |       0.639 |     0.635 |     0.653 |          0.065 |          0.985 |             0.009 |          0.027 |               0.958 |       0.631 |      0.528 | False        | True           |     nan     |       nan     |               nan     |           nan     |    nan     |      nan     |              nan     |          nan     |
| R1     | GSE341672 |  49 |              0.306 |        0.506 |       0.568 |     0.558 |     0.582 |          0.018 |          0.989 |             0.02  |          0.02  |               0.971 |       0.667 |      0.487 | False        | True           |       0.246 |         0.688 |                -0.865 |             1.006 |      0.285 |        0.764 |               -1.097 |           -2.237 |
| R2     | GSE163882 | 191 |              0.618 |        0.544 |       0.597 |     0.592 |     0.62  |          0.059 |          0.983 |             0.007 |          0.091 |               0.956 |       0.692 |      0.594 | True         | True           |       0.219 |         0.625 |                 0.331 |             1.126 |      0.22  |        0.625 |                0.101 |            0.704 |
| R2     | GSE192341 |  85 |              0.718 |        0.52  |       0.609 |     0.596 |     0.651 |          0.039 |          0.991 |             0.011 |          0.1   |               0.979 |       0.65  |      0.528 | False        | True           |       0.211 |         0.609 |                 0.939 |             1.647 |      0.191 |        0.55  |                0.634 |            0.797 |
| R2     | GSE240671 |  83 |              0.602 |        0.64  |       0.613 |     0.601 |     0.633 |          0.002 |          0.999 |             0.027 |          0.034 |               0.998 |       0.665 |      0.668 | True         | True           |       0.183 |         0.546 |                -0.188 |             1.46  |      0.218 |        0.627 |               -0.046 |            5.573 |
| R2     | GSE280902 |  55 |              0.509 |        0.616 |       0.657 |     0.653 |     0.678 |          0.057 |          0.989 |             0.007 |          0.072 |               0.967 |       0.607 |      0.566 | False        | True           |     nan     |       nan     |               nan     |           nan     |    nan     |      nan     |              nan     |          nan     |
| R2     | GSE341672 |  49 |              0.306 |        0.55  |       0.621 |     0.612 |     0.636 |          0.369 |          0.825 |             0.019 |          0.019 |               0.454 |       0.625 |      0.485 | False        | False          |       0.27  |         0.733 |                -1.02  |             6.574 |      0.313 |        0.821 |               -1.313 |          -63.797 |

## Fold parameters (between-study SD τ, gate thresholds, chosen hyperparameters)

| fold           | rung   |   tau |   ood_threshold |   coh_threshold |   ood_ref_skipped |   calibration_n |     C |   l1_ratio |
|:---------------|:-------|------:|----------------:|----------------:|------------------:|----------------:|------:|-----------:|
| lodo_GSE192341 | R1     | 0.523 |          59.359 |           0.043 |                 0 |             132 | 0.032 |          0 |
| lodo_GSE240671 | R1     | 2.956 |          41.268 |           0.037 |                18 |             134 | 0.032 |          0 |
| lodo_GSE280902 | R1     | 1.957 |          57.615 |           0.048 |                31 |             217 | 0.01  |          0 |
| lodo_GSE341672 | R1     | 2.151 |          31.028 |           0.018 |                 0 |             168 | 0.1   |          0 |
| all            | R1     | 1.716 |          50.34  |           0.037 |                 0 |             217 | 0.316 |          0 |
| lodo_GSE192341 | R2     | 2.335 |          59.359 |           0.043 |                 0 |             132 | 0.001 |          0 |
| lodo_GSE240671 | R2     | 3.531 |          41.268 |           0.037 |                18 |             134 | 0.032 |          0 |
| lodo_GSE280902 | R2     | 2.078 |          57.615 |           0.048 |                31 |             217 | 0.001 |          0 |
| lodo_GSE341672 | R2     | 0.507 |          31.028 |           0.018 |                 0 |             168 | 0.001 |          0 |
| all            | R2     | 1.931 |          50.34  |           0.037 |                 0 |             217 | 0.001 |          0 |

## 2. Withheld fractions (gate)

| rung   | group                 |   n |   withheld_ood |   withheld_coh |   withheld |   median_ood_d2 |   median_coherence |
|:-------|:----------------------|----:|---------------:|---------------:|-----------:|----------------:|-------------------:|
| R1     | GSE163882 (external)  | 191 |          0     |          0.366 |      0.366 |          13.22  |              0.048 |
| R1     | held-out: GSE192341   |  85 |          0     |          0     |      0     |          11.245 |              0.188 |
| R1     | held-out: GSE240671   |  83 |          0.301 |          0.012 |      0.301 |          33.372 |              0.182 |
| R1     | held-out: GSE280902   |  55 |          0     |          0.036 |      0.036 |          23.316 |              0.133 |
| R1     | held-out: GSE341672   |  49 |          0     |          0.061 |      0.061 |           4.131 |              0.099 |
| R1     | quarantined (QC fail) |  11 |          0.909 |          0     |      0.909 |          69.213 |              0.084 |
| R2     | GSE163882 (external)  | 191 |          0     |          0.366 |      0.366 |          13.22  |              0.048 |
| R2     | held-out: GSE192341   |  85 |          0     |          0     |      0     |          11.245 |              0.188 |
| R2     | held-out: GSE240671   |  83 |          0.301 |          0.012 |      0.301 |          33.372 |              0.182 |
| R2     | held-out: GSE280902   |  55 |          0     |          0.036 |      0.036 |          23.316 |              0.133 |
| R2     | held-out: GSE341672   |  49 |          0     |          0.061 |      0.061 |           4.131 |              0.099 |
| R2     | quarantined (QC fail) |  11 |          0.909 |          0     |      0.909 |          69.213 |              0.084 |
| R1     | all included held-out | 272 |          0.092 |          0.022 |      0.11  |          16.897 |              0.162 |
| R2     | all included held-out | 272 |          0.092 |          0.022 |      0.11  |          16.897 |              0.162 |

### FFPE vs fresh-frozen (included held-out + GSE163882; confounded with study)

| rung   | preservation   |   n |   withheld_ood |   withheld_coh |   withheld |   median_ood_d2 |   median_coherence |   median_width |
|:-------|:---------------|----:|---------------:|---------------:|-----------:|----------------:|-------------------:|---------------:|
| R1     | FFPE           | 329 |          0.076 |          0.222 |      0.295 |          17.732 |              0.084 |          0.019 |
| R1     | fresh-frozen   | 134 |          0     |          0.022 |      0.022 |           8.294 |              0.164 |          0.059 |
| R2     | FFPE           | 329 |          0.076 |          0.222 |      0.295 |          17.732 |              0.084 |          0.007 |
| R2     | fresh-frozen   | 134 |          0     |          0.022 |      0.022 |           8.294 |              0.164 |          0.019 |

### Accepted vs all (AUROC within study × subtype, held-out)

| rung   |   n_all |   n_accepted |   auroc_ws_all |   auroc_ws_accepted |   difference |   ci_low |   ci_high |
|:-------|--------:|-------------:|---------------:|--------------------:|-------------:|---------:|----------:|
| R1     |     272 |          242 |          0.61  |               0.607 |       -0.003 |   -0.023 |     0.018 |
| R2     |     272 |          242 |          0.571 |               0.562 |       -0.008 |   -0.027 |     0.008 |

### Risk–coverage

| rung   |   coverage |   coherence |   ood_d2 |   width |
|:-------|-----------:|------------:|---------:|--------:|
| R1     |       0.5  |       0.634 |    0.611 |   0.497 |
| R1     |       0.55 |       0.61  |    0.61  |   0.502 |
| R1     |       0.6  |       0.595 |    0.606 |   0.506 |
| R1     |       0.65 |       0.604 |    0.606 |   0.551 |
| R1     |       0.7  |       0.636 |    0.606 |   0.575 |
| R1     |       0.75 |       0.626 |    0.595 |   0.587 |
| R1     |       0.8  |       0.62  |    0.597 |   0.564 |
| R1     |       0.85 |       0.619 |    0.595 |   0.557 |
| R1     |       0.9  |       0.625 |    0.602 |   0.599 |
| R1     |       0.95 |       0.62  |    0.606 |   0.604 |
| R1     |       1    |       0.61  |    0.61  |   0.61  |
| R2     |       0.5  |       0.571 |    0.513 |   0.483 |
| R2     |       0.55 |       0.566 |    0.53  |   0.485 |
| R2     |       0.6  |       0.565 |    0.538 |   0.486 |
| R2     |       0.65 |       0.563 |    0.545 |   0.49  |
| R2     |       0.7  |       0.562 |    0.553 |   0.535 |
| R2     |       0.75 |       0.562 |    0.546 |   0.532 |
| R2     |       0.8  |       0.565 |    0.555 |   0.534 |
| R2     |       0.85 |       0.569 |    0.557 |   0.566 |
| R2     |       0.9  |       0.574 |    0.561 |   0.563 |
| R2     |       0.95 |       0.577 |    0.568 |   0.56  |
| R2     |       1    |       0.571 |    0.571 |   0.571 |

## 3. Degradation simulation (LODO held-out patients, 3 replicates)

Undegraded withheld fraction (same path, recomputed from counts):

| rung   |   withheld |   withheld_ood |   withheld_coh |
|:-------|-----------:|---------------:|---------------:|
| R1     |       0.11 |          0.092 |          0.022 |
| R2     |       0.11 |          0.092 |          0.022 |

| rung   | kind      |      level |   n_samples |   dp_median |   dp_p90 |   dlogit_median |   dlogit_p90 |   auroc_ws |   auroc_ws_undegraded_same_samples |   auroc_ws_raw |   auroc_ws_raw_undegraded |   withheld_ood |   withheld_coh |   withheld |   dp_median_withheld |   dp_median_accepted |
|:-------|:----------|-----------:|------------:|------------:|---------:|----------------:|-------------:|-----------:|-----------------------------------:|---------------:|--------------------------:|---------------:|---------------:|-----------:|---------------------:|---------------------:|
| R1     | depth     |      1e+07 |         146 |       0     |    0     |           0.011 |        0.046 |      0.583 |                              0.587 |          0.692 |                     0.693 |          0     |          0.039 |      0.039 |                0     |                0     |
| R1     | depth     |      5e+06 |         208 |       0     |    0.024 |           0.025 |        0.079 |      0.622 |                              0.632 |          0.708 |                     0.713 |          0.006 |          0.037 |      0.043 |                0     |                0     |
| R1     | depth     |      2e+06 |         257 |       0     |    0.059 |           0.069 |        0.149 |      0.614 |                              0.612 |          0.676 |                     0.679 |          0.071 |          0.047 |      0.114 |                0     |                0     |
| R1     | depth     |      1e+06 |         272 |       0     |    0.097 |           0.112 |        0.225 |      0.628 |                              0.609 |          0.661 |                     0.667 |          0.137 |          0.038 |      0.172 |                0     |                0     |
| R1     | depth     | 500000     |         272 |       0     |    0.156 |           0.174 |        0.307 |      0.634 |                              0.609 |          0.666 |                     0.667 |          0.189 |          0.037 |      0.223 |                0     |                0     |
| R1     | depth     | 250000     |         272 |       0.003 |    0.196 |           0.239 |        0.378 |      0.632 |                              0.609 |          0.672 |                     0.667 |          0.252 |          0.044 |      0.295 |                0     |                0.01  |
| R1     | depth     | 100000     |         272 |       0.015 |    0.285 |           0.331 |        0.517 |      0.63  |                              0.609 |          0.659 |                     0.667 |          0.295 |          0.055 |      0.348 |                0     |                0.018 |
| R1     | length    |      0.25  |         272 |       0     |    0     |           0.003 |        0.008 |      0.609 |                              0.609 |          0.664 |                     0.667 |          0.092 |          0.022 |      0.11  |                0     |                0     |
| R1     | length    |      0.5   |         272 |       0     |    0     |           0.005 |        0.016 |      0.61  |                              0.609 |          0.663 |                     0.667 |          0.089 |          0.022 |      0.108 |                0     |                0     |
| R1     | length    |      1     |         272 |       0     |    0     |           0.008 |        0.029 |      0.61  |                              0.609 |          0.662 |                     0.667 |          0.091 |          0.026 |      0.113 |                0     |                0     |
| R1     | dropout   |      0.05  |         272 |       0     |    0.053 |           0.059 |        0.193 |      0.599 |                              0.609 |          0.651 |                     0.667 |          0.091 |          0.109 |      0.197 |                0     |                0     |
| R1     | dropout   |      0.1   |         272 |       0     |    0.116 |           0.098 |        0.298 |      0.578 |                              0.609 |          0.617 |                     0.667 |          0.119 |          0.263 |      0.37  |                0     |                0     |
| R1     | dropout   |      0.2   |         272 |       0     |    0.217 |           0.194 |        0.507 |      0.586 |                              0.609 |          0.595 |                     0.667 |          0.121 |          0.6   |      0.686 |                0.006 |                0     |
| R1     | dropout   |      0.4   |         272 |       0.024 |    0.349 |           0.358 |        0.843 |      0.566 |                              0.609 |          0.583 |                     0.667 |          0.173 |          0.832 |      0.881 |                0.027 |                0     |
| R1     | ffpe_like |      0     |         272 |       0     |    0.139 |           0.132 |        0.361 |      0.623 |                              0.609 |          0.645 |                     0.667 |          0.112 |          0.275 |      0.379 |                0     |                0     |
| R2     | depth     |      1e+07 |         146 |       0     |    0     |           0.004 |        0.008 |      0.537 |                              0.542 |          0.673 |                     0.669 |          0     |          0.039 |      0.039 |                0     |                0     |
| R2     | depth     |      5e+06 |         208 |       0     |    0     |           0.01  |        0.021 |      0.55  |                              0.554 |          0.682 |                     0.681 |          0.006 |          0.037 |      0.043 |                0     |                0     |
| R2     | depth     |      2e+06 |         257 |       0     |    0     |           0.023 |        0.047 |      0.536 |                              0.569 |          0.65  |                     0.644 |          0.071 |          0.047 |      0.114 |                0     |                0     |
| R2     | depth     |      1e+06 |         272 |       0     |    0     |           0.035 |        0.073 |      0.53  |                              0.571 |          0.65  |                     0.642 |          0.137 |          0.038 |      0.172 |                0     |                0     |
| R2     | depth     | 500000     |         272 |       0     |    0     |           0.052 |        0.099 |      0.526 |                              0.571 |          0.651 |                     0.642 |          0.189 |          0.037 |      0.223 |                0     |                0     |
| R2     | depth     | 250000     |         272 |       0     |    0.004 |           0.075 |        0.147 |      0.53  |                              0.571 |          0.653 |                     0.642 |          0.252 |          0.044 |      0.295 |                0     |                0     |
| R2     | depth     | 100000     |         272 |       0     |    0.01  |           0.08  |        0.24  |      0.528 |                              0.571 |          0.638 |                     0.642 |          0.295 |          0.055 |      0.348 |                0     |                0     |
| R2     | length    |      0.25  |         272 |       0     |    0     |           0.001 |        0.007 |      0.575 |                              0.571 |          0.643 |                     0.642 |          0.092 |          0.022 |      0.11  |                0     |                0     |
| R2     | length    |      0.5   |         272 |       0     |    0     |           0.001 |        0.014 |      0.576 |                              0.571 |          0.643 |                     0.642 |          0.089 |          0.022 |      0.108 |                0     |                0     |
| R2     | length    |      1     |         272 |       0     |    0     |           0.002 |        0.028 |      0.571 |                              0.571 |          0.642 |                     0.642 |          0.091 |          0.026 |      0.113 |                0     |                0     |
| R2     | dropout   |      0.05  |         272 |       0     |    0     |           0.016 |        0.076 |      0.56  |                              0.571 |          0.642 |                     0.642 |          0.091 |          0.109 |      0.197 |                0     |                0     |
| R2     | dropout   |      0.1   |         272 |       0     |    0     |           0.023 |        0.137 |      0.535 |                              0.571 |          0.639 |                     0.642 |          0.119 |          0.263 |      0.37  |                0     |                0     |
| R2     | dropout   |      0.2   |         272 |       0     |    0     |           0.041 |        0.205 |      0.525 |                              0.571 |          0.624 |                     0.642 |          0.121 |          0.6   |      0.686 |                0     |                0     |
| R2     | dropout   |      0.4   |         272 |       0     |    0.013 |           0.067 |        0.364 |      0.545 |                              0.571 |          0.643 |                     0.642 |          0.173 |          0.832 |      0.881 |                0     |                0     |
| R2     | ffpe_like |      0     |         272 |       0     |    0     |           0.037 |        0.131 |      0.538 |                              0.571 |          0.652 |                     0.642 |          0.112 |          0.275 |      0.379 |                0     |                0     |

Derived depth rule (lowest tested depth with 90th percentile |Δp| ≤ 0.05, all higher depths too): {'R1': 5000000.0, 'R2': 100000.0}.

## Interpretation (written after the results; not part of the pre-declared analysis)

- **Venn–Abers did not help here (T1 fails).** The isotonic calibrator, fitted on 130–220 inner out-of-fold scores from 2–3 studies with different outcome rates, turns the scores into a few flat steps: discrimination drops (AUROC within study × subtype R1 0.667 → 0.610, R2 0.642 → 0.571), Brier and log-loss get worse, and the calibration slope falls to 0.52 (R1). The raw E1 probabilities are better calibrated (slope 1.01, intercept 0.15).
- **The steps also mask shifts in the degradation table**: |Δp| on the Venn–Abers scale is 0 for most samples because degraded and clean samples land on the same step. |Δ logit| and the raw AUROC columns are the informative ones; the derived depth rule, which the protocol defines on |Δp|, inherits this problem and should not be adopted as is.
- **Between-study shift is large** (τ 0.5–3.5 on the logit scale; 1.7–1.9 in the deployment fit). The site-adjusted interval therefore spans most of [0, 1]: T2 passes, but only because the interval is nearly uninformative. Absolute probabilities do not transport between sites with these data; the within-subtype percentile is the transportable output.
- **The gate catches technical failures, not hard patients.** It withholds 91% of QC-failed samples and 11% of included ones (T3), responds strongly to gene dropout and to lower depth, and ignores fragmentation-type length bias, which the single-sample representation removes (|Δ logit| ≤ 0.03 at λ = 1). It does not raise discrimination among accepted patients (−0.003 [−0.023, 0.018], R1), and it withholds whole groups that are merely different: 30% of GSE240671 (out-of-distribution) and 37% of GSE163882 (low coherence from pipeline offsets).
- **Ranking is robust to depth, less so to gene dropout.** On the raw probabilities, AUROC within study × subtype barely moves from full depth down to 100k counts (R1 0.667 → 0.659), whereas losing 20–40% of genes costs up to 0.08 (R1); the coherence gate withholds most of those samples (69–88%).
- For O12: use raw model probabilities (or a smoother calibrator) instead of the isotonic Venn–Abers output, report the within-subtype percentile as the main number, define the depth rule on |Δ logit|, and pre-declare these choices as an amendment.

