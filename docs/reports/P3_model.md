# P3.4 — model v2 development (leave-one-cohort-out, 24 cohorts, 4,305 patients)

Protocol: `docs/P3_model_protocol.md` (committed before fitting). Development evidence only.

## Declared comparisons (AUROC within cohort × subtype; bootstrap 95% CI)

| comparison                             |   estimate |   ci_low |   ci_high |   base |    new |    n |
|:---------------------------------------|-----------:|---------:|----------:|-------:|-------:|-----:|
| V1 - V0, overall (V1 rule)             |     0.0048 |  -0.0012 |    0.0106 | 0.6677 | 0.6724 | 4305 |
| V2 - V1, HER2+ (V2 rule)               |     0.0314 |   0.0073 |    0.0556 | 0.6281 | 0.6596 | 1075 |
| V2 - V1, overall (V2 guard: >= -0.005) |     0.0067 |   0.0007 |    0.0129 | 0.6724 | 0.6792 | 4305 |
| V3 - V2, overall (V3 rule)             |     0.0034 |  -0.0014 |    0.0085 | 0.6792 | 0.6826 | 4305 |
| V2 - V0, overall                       |     0.0115 |   0.0034 |    0.0197 | 0.6677 | 0.6792 | 4305 |
| V2 - V0, HER2+                         |     0.0387 |   0.0124 |    0.0652 | 0.6209 | 0.6596 | 1075 |
| V2 - V0, TNBC                          |     0.0143 |   0.0050 |    0.0237 | 0.6289 | 0.6431 | 1755 |
| V2 - V0, HR+/HER2-                     |    -0.0116 |  -0.0222 |   -0.0006 | 0.7480 | 0.7364 | 1475 |
| V1 - V0, HER2+                         |     0.0072 |  -0.0038 |    0.0182 | 0.6209 | 0.6281 | 1075 |
| V1 - V0, TNBC                          |     0.0141 |   0.0049 |    0.0235 | 0.6289 | 0.6430 | 1755 |
| V1 - V0, HR+/HER2-                     |    -0.0082 |  -0.0184 |    0.0024 | 0.7480 | 0.7398 | 1475 |

## AUROC within cohort × subtype, by subtype

|           |    V0 |    V1 |    V2 |    V3 |
|:----------|------:|------:|------:|------:|
| HER2+     | 0.621 | 0.628 | 0.660 | 0.661 |
| TNBC      | 0.629 | 0.643 | 0.643 | 0.643 |
| HR+/HER2- | 0.748 | 0.740 | 0.736 | 0.746 |

## By cohort

|           |       n |    V0 |    V1 |    V2 |    V3 |
|:----------|--------:|------:|------:|------:|------:|
| GSE123845 | 112.000 | 0.678 | 0.665 | 0.663 | 0.660 |
| GSE163882 | 191.000 | 0.706 | 0.705 | 0.735 | 0.749 |
| GSE164458 | 479.000 | 0.659 | 0.684 | 0.682 | 0.681 |
| GSE16446  | 114.000 | 0.537 | 0.535 | 0.446 | 0.445 |
| GSE192341 |  85.000 | 0.684 | 0.684 | 0.683 | 0.696 |
| GSE20194  |  91.000 | 0.726 | 0.725 | 0.752 | 0.764 |
| GSE20271  | 178.000 | 0.765 | 0.790 | 0.763 | 0.744 |
| GSE22093  |  90.000 | 0.685 | 0.688 | 0.681 | 0.663 |
| GSE231629 | 109.000 | 0.846 | 0.849 | 0.848 | 0.865 |
| GSE240671 |  83.000 | 0.675 | 0.683 | 0.706 | 0.691 |
| GSE243375 | 129.000 | 0.552 | 0.553 | 0.574 | 0.552 |
| GSE25066  | 465.000 | 0.650 | 0.649 | 0.642 | 0.655 |
| GSE280902 |  55.000 | 0.631 | 0.627 | 0.639 | 0.649 |
| GSE32646  | 115.000 | 0.763 | 0.763 | 0.771 | 0.796 |
| GSE34138  | 177.000 | 0.689 | 0.689 | 0.690 | 0.696 |
| GSE341672 |  49.000 | 0.671 | 0.671 | 0.673 | 0.651 |
| GSE37946  |  50.000 | 0.651 | 0.654 | 0.676 | 0.667 |
| GSE41656  |  59.000 | 0.551 | 0.550 | 0.683 | 0.699 |
| GSE41998  | 253.000 | 0.599 | 0.583 | 0.588 | 0.591 |
| GSE42822  |  88.000 | 0.564 | 0.562 | 0.617 | 0.660 |
| GSE4779   | 102.000 | 0.621 | 0.621 | 0.611 | 0.583 |
| GSE50948  | 156.000 | 0.661 | 0.663 | 0.675 | 0.687 |
| GSE66305  |  88.000 | 0.614 | 0.638 | 0.670 | 0.672 |
| I-SPY2    | 987.000 | 0.688 | 0.695 | 0.711 | 0.715 |

## Target decision (fifths within cohort × subtype; rates with bootstrap CIs)

HER2+ treated with anti-HER2 therapy: the top fifth should have a high residual-disease rate. K2 = clinical factors only (cT, cN, grade, age + treatment), on cohorts recording at least two of cT, cN, grade.

| set                                | group       | outcome          | model   |    n |   rate |   ci_low |   ci_high |   average |
|:-----------------------------------|:------------|:-----------------|:--------|-----:|-------:|---------:|----------:|----------:|
| HER2+ anti-HER2                    | lowest 20%  | pCR              | V0      |  737 |  0.617 |    0.539 |     0.694 |     0.463 |
| HER2+ anti-HER2                    | lowest 20%  | pCR              | V2      |  737 |  0.611 |    0.532 |     0.688 |     0.463 |
| HER2+ anti-HER2                    | lowest 20%  | pCR              | V2 - V0 |  737 | -0.007 |   -0.078 |     0.067 |   nan     |
| HER2+ anti-HER2                    | highest 20% | residual disease | V0      |  737 |  0.658 |    0.578 |     0.727 |     0.537 |
| HER2+ anti-HER2                    | highest 20% | residual disease | V2      |  737 |  0.772 |    0.701 |     0.834 |     0.537 |
| HER2+ anti-HER2                    | highest 20% | residual disease | V2 - V0 |  737 |  0.114 |    0.057 |     0.175 |   nan     |
| HER2+ anti-HER2 (clinical cohorts) | lowest 20%  | pCR              | V0      |  103 |  0.619 |    0.409 |     0.824 |     0.515 |
| HER2+ anti-HER2 (clinical cohorts) | lowest 20%  | pCR              | V2      |  103 |  0.619 |    0.400 |     0.818 |     0.515 |
| HER2+ anti-HER2 (clinical cohorts) | lowest 20%  | pCR              | K2      |  103 |  0.500 |    0.286 |     0.706 |     0.515 |
| HER2+ anti-HER2 (clinical cohorts) | lowest 20%  | pCR              | V2 - V0 |  103 |  0.000 |   -0.240 |     0.228 |   nan     |
| HER2+ anti-HER2 (clinical cohorts) | lowest 20%  | pCR              | V2 - K2 |  103 |  0.119 |   -0.124 |     0.364 |   nan     |
| HER2+ anti-HER2 (clinical cohorts) | highest 20% | residual disease | V0      |  103 |  0.619 |    0.429 |     0.800 |     0.485 |
| HER2+ anti-HER2 (clinical cohorts) | highest 20% | residual disease | V2      |  103 |  0.714 |    0.518 |     0.895 |     0.485 |
| HER2+ anti-HER2 (clinical cohorts) | highest 20% | residual disease | K2      |  103 |  0.429 |    0.222 |     0.647 |     0.485 |
| HER2+ anti-HER2 (clinical cohorts) | highest 20% | residual disease | V2 - V0 |  103 |  0.095 |   -0.119 |     0.305 |   nan     |
| HER2+ anti-HER2 (clinical cohorts) | highest 20% | residual disease | V2 - K2 |  103 |  0.286 |    0.033 |     0.537 |   nan     |
| TNBC                               | lowest 20%  | pCR              | V0      | 1755 |  0.586 |    0.533 |     0.638 |     0.417 |
| TNBC                               | lowest 20%  | pCR              | V2      | 1755 |  0.617 |    0.565 |     0.666 |     0.417 |
| TNBC                               | lowest 20%  | pCR              | V2 - V0 | 1755 |  0.031 |   -0.001 |     0.065 |   nan     |
| TNBC                               | highest 20% | residual disease | V0      | 1755 |  0.726 |    0.680 |     0.772 |     0.583 |
| TNBC                               | highest 20% | residual disease | V2      | 1755 |  0.734 |    0.687 |     0.781 |     0.583 |
| TNBC                               | highest 20% | residual disease | V2 - V0 | 1755 |  0.009 |   -0.014 |     0.031 |   nan     |
| TNBC (clinical cohorts)            | lowest 20%  | pCR              | V0      |  572 |  0.456 |    0.366 |     0.547 |     0.325 |
| TNBC (clinical cohorts)            | lowest 20%  | pCR              | V2      |  572 |  0.465 |    0.379 |     0.553 |     0.325 |
| TNBC (clinical cohorts)            | lowest 20%  | pCR              | K2      |  572 |  0.429 |    0.333 |     0.521 |     0.325 |
| TNBC (clinical cohorts)            | lowest 20%  | pCR              | V2 - V0 |  572 |  0.009 |   -0.025 |     0.039 |   nan     |
| TNBC (clinical cohorts)            | lowest 20%  | pCR              | V2 - K2 |  572 |  0.036 |   -0.074 |     0.149 |   nan     |
| TNBC (clinical cohorts)            | highest 20% | residual disease | V0      |  572 |  0.719 |    0.633 |     0.797 |     0.675 |
| TNBC (clinical cohorts)            | highest 20% | residual disease | V2      |  572 |  0.719 |    0.633 |     0.798 |     0.675 |
| TNBC (clinical cohorts)            | highest 20% | residual disease | K2      |  572 |  0.722 |    0.638 |     0.795 |     0.675 |
| TNBC (clinical cohorts)            | highest 20% | residual disease | V2 - V0 |  572 |  0.000 |   -0.021 |     0.020 |   nan     |
| TNBC (clinical cohorts)            | highest 20% | residual disease | V2 - K2 |  572 | -0.002 |   -0.106 |     0.103 |   nan     |

## Decision

- V1 (treatment block): not accepted.
- V2 (her2amp, er in HER2+): accepted.
- V3 (stable network-v2 modules): not accepted.
- **Frozen form: V2.**

Interpretation note. V2 is compared with V1 and passed its own rule, while V1 itself was not accepted over V0. The protocol says the chosen model is the last accepted step; this is read as "the last candidate whose own rule passed", so V2 (which contains the V1 treatment block) is frozen. A strict sequential reading — stop at the first rejected step — would freeze V0. Both readings are reported here; V0 predictions stay in the tables above for comparison. Direct check, V2 − V0 overall: +0.0115 [+0.0034, +0.0197].

V3 note. The three stable modules are immune (M1), cell cycle (M3) and interferon (M8). M1 and M3 are near-copies of the immune and proliferation scores already in the model, so V3 adds little beyond them (see `docs/reports/P3_network.md`).
