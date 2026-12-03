# P2.3 — development on 14 pooled cohorts

Protocol: `docs/P2_development_protocol.md` (pre-declared). Leave-one-cohort-out; within-stratum learning; tuning on AUROC within cohort × subtype. **Development evidence**: some cohorts were analysed before (O8–O10b); the confirmatory test is the locked cohorts.

2117 patients, 14 cohorts, 5 platforms.

## Primary development test (C2 vs C1: do module hub scores add to subtype + proliferation + immune?)

**NOT SUPPORTED in development.** AUROC within cohort × subtype: C1 0.676, C2 0.676; Δ = +0.000 [-0.012, +0.012] (bootstrap 95% CI); permutation p = 0.0697 (B = 200; null mean -0.004, 95th pct +0.001).

## Comparisons (bootstrap 95% CIs)

| comparison                         |   estimate |   ci_low |   ci_high |   base |   new |    n |
|:-----------------------------------|-----------:|---------:|----------:|-------:|------:|-----:|
| C2 vs C1 (primary)                 |      0     |   -0.012 |     0.012 |  0.676 | 0.676 | 2117 |
| C3 vs C1                           |      0.002 |   -0.005 |     0.009 |  0.676 | 0.677 | 2117 |
| C4 vs C3                           |     -0.004 |   -0.018 |     0.009 |  0.677 | 0.673 | 2117 |
| C4 vs C2                           |     -0.003 |   -0.011 |     0.006 |  0.676 | 0.673 | 2117 |
| C4 vs C1                           |     -0.003 |   -0.017 |     0.012 |  0.676 | 0.673 | 2117 |
| TNBC: C2 vs C1                     |     -0.012 |   -0.032 |     0.008 |  0.614 | 0.602 |  678 |
| TNBC: C4 vs C3                     |     -0.026 |   -0.048 |    -0.005 |  0.615 | 0.589 |  678 |
| TNBC: C4 vs C1                     |     -0.025 |   -0.048 |    -0.002 |  0.614 | 0.589 |  678 |
| HR+/HER2-: C2 vs C1                |      0.01  |   -0.01  |     0.032 |  0.725 | 0.735 |  830 |
| HER2+: C2 vs C1                    |     -0     |   -0.019 |     0.019 |  0.677 | 0.677 |  609 |
| RNA-seq test cohorts: C2 vs C1     |     -0.012 |   -0.048 |     0.025 |  0.672 | 0.66  |  272 |
| without GSE34138 (refit): C2 vs C1 |     -0.006 |   -0.018 |     0.008 |  0.675 | 0.67  | 1940 |

## Model chosen for the locked test (pre-declared rule)

- C2 vs C1: +0.000 [-0.012, +0.012] -> no
- C3 vs C1: +0.002 [-0.005, +0.009] -> no

**Chosen: C1** (final C = 0.01).

## Calibration of the chosen form on held-out cohorts (secondary)

Held-out cohort scored with the training subtype intercepts (mean over cohorts) and platform × subtype feature centres (subtype centres when the platform is new). GSE280902 excluded.

| cohort    |   n |   observed_RD |   mean_predicted |   calib_intercept |   intercept_se |   calib_slope | platform_centre_available   |
|:----------|----:|--------------:|-----------------:|------------------:|---------------:|--------------:|:----------------------------|
| GSE16446  | 114 |         0.86  |            0.68  |             1.077 |          0.271 |        -0.815 | True                        |
| GSE192341 |  85 |         0.718 |            0.603 |             0.556 |          0.249 |         2.305 | True                        |
| GSE20194  |  91 |         0.725 |            0.659 |             0.348 |          0.247 |         1.119 | True                        |
| GSE20271  | 178 |         0.854 |            0.841 |             0.143 |          0.249 |         0.286 | True                        |
| GSE22093  |  90 |         0.7   |            0.635 |             0.33  |          0.243 |         0.752 | True                        |
| GSE240671 |  83 |         0.602 |            0.833 |            -1.452 |          0.253 |         1.04  | True                        |
| GSE25066  | 465 |         0.8   |            0.718 |             0.528 |          0.124 |         0.847 | True                        |
| GSE32646  | 115 |         0.765 |            0.674 |             0.48  |          0.226 |         1.835 | True                        |
| GSE34138  | 177 |         0.672 |            0.855 |            -1.069 |          0.162 |         3.631 | False                       |
| GSE341672 |  49 |         0.306 |            0.573 |            -1.166 |          0.318 |         0.665 | True                        |
| GSE50948  | 156 |         0.66  |            0.766 |            -0.541 |          0.173 |         1.682 | True                        |
| GSE66305  |  88 |         0.693 |            0.386 |             1.344 |          0.236 |         0.504 | True                        |
| I-SPY2    | 371 |         0.674 |            0.535 |             0.592 |          0.111 |         3.875 | False                       |

Between-cohort SD of the calibration intercept τ = 0.77 (logit scale, DerSimonian–Laird over 13 cohorts).

## AUROC per cohort × subtype (LOCO)

| cohort    | platform   | subtype   |   n |   RD |    C1 |    C2 |    C3 |    C4 |
|:----------|:-----------|:----------|----:|-----:|------:|------:|------:|------:|
| GSE16446  | GPL570     | HER2+     |  32 |   24 | 0.667 | 0.651 | 0.625 | 0.641 |
| GSE16446  | GPL570     | TNBC      |  82 |   74 | 0.492 | 0.478 | 0.49  | 0.449 |
| GSE192341 | RNA-seq    | HR+/HER2- |  35 |   32 | 0.646 | 0.615 | 0.656 | 0.604 |
| GSE192341 | RNA-seq    | TNBC      |  50 |   29 | 0.727 | 0.77  | 0.731 | 0.79  |
| GSE20194  | GPL96      | HER2+     |  57 |   36 | 0.63  | 0.639 | 0.632 | 0.663 |
| GSE20194  | GPL96      | HR+/HER2- |  20 |   19 | 0.895 | 0.947 | 0.895 | 1     |
| GSE20194  | GPL96      | TNBC      |  14 |   11 | 0.909 | 0.848 | 0.909 | 0.818 |
| GSE20271  | GPL96      | HER2+     |  26 |   19 | 0.865 | 0.902 | 0.947 | 0.977 |
| GSE20271  | GPL96      | HR+/HER2- |  93 |   87 | 0.678 | 0.705 | 0.703 | 0.724 |
| GSE20271  | GPL96      | TNBC      |  59 |   46 | 0.681 | 0.709 | 0.681 | 0.689 |
| GSE22093  | GPL96      | HER2+     |  17 |   12 | 0.483 | 0.467 | 0.517 | 0.433 |
| GSE22093  | GPL96      | HR+/HER2- |  37 |   28 | 0.881 | 0.857 | 0.817 | 0.829 |
| GSE22093  | GPL96      | TNBC      |  36 |   23 | 0.572 | 0.619 | 0.579 | 0.542 |
| GSE240671 | RNA-seq    | HER2+     |  31 |   14 | 0.668 | 0.723 | 0.681 | 0.727 |
| GSE240671 | RNA-seq    | HR+/HER2- |  30 |   26 | 0.663 | 0.529 | 0.654 | 0.558 |
| GSE240671 | RNA-seq    | TNBC      |  22 |   10 | 0.758 | 0.692 | 0.758 | 0.725 |
| GSE25066  | GPL96      | HR+/HER2- | 295 |  259 | 0.719 | 0.735 | 0.736 | 0.743 |
| GSE25066  | GPL96      | TNBC      | 170 |  113 | 0.544 | 0.543 | 0.546 | 0.562 |
| GSE280902 | RNA-seq    | HER2+     |  18 |    7 | 0.558 | 0.532 | 0.636 | 0.584 |
| GSE280902 | RNA-seq    | HR+/HER2- |  25 |   16 | 0.674 | 0.736 | 0.688 | 0.743 |
| GSE280902 | RNA-seq    | TNBC      |  12 |    5 | 0.571 | 0.543 | 0.6   | 0.514 |
| GSE32646  | GPL570     | HER2+     |  34 |   22 | 0.818 | 0.795 | 0.811 | 0.803 |
| GSE32646  | GPL570     | HR+/HER2- |  55 |   50 | 0.78  | 0.836 | 0.78  | 0.84  |
| GSE32646  | GPL570     | TNBC      |  26 |   16 | 0.575 | 0.562 | 0.581 | 0.556 |
| GSE34138  | GPL6884    | HR+/HER2- | 120 |   95 | 0.683 | 0.693 | 0.676 | 0.677 |
| GSE34138  | GPL6884    | TNBC      |  57 |   24 | 0.707 | 0.693 | 0.696 | 0.663 |
| GSE341672 | RNA-seq    | TNBC      |  49 |   15 | 0.667 | 0.641 | 0.669 | 0.653 |
| GSE50948  | GPL570     | HER2+     | 114 |   70 | 0.668 | 0.662 | 0.667 | 0.655 |
| GSE50948  | GPL570     | HR+/HER2- |  26 |   22 | 0.898 | 0.852 | 0.909 | 0.841 |
| GSE50948  | GPL570     | TNBC      |  16 |   11 | 0.436 | 0.418 | 0.436 | 0.382 |
| GSE66305  | GPL570     | HER2+     |  88 |   61 | 0.616 | 0.604 | 0.612 | 0.61  |
| I-SPY2    | Agilent    | HER2+     | 192 |  102 | 0.706 | 0.707 | 0.676 | 0.688 |
| I-SPY2    | Agilent    | HR+/HER2- |  94 |   80 | 0.729 | 0.746 | 0.738 | 0.75  |
| I-SPY2    | Agilent    | TNBC      |  85 |   68 | 0.649 | 0.563 | 0.65  | 0.51  |

