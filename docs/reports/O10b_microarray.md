# O10b — microarray external validation (GSE25066, I-SPY2)

Protocol: `docs/O10b_microarray_protocol.md` (pre-declared, committed before any feature–outcome association was computed). Models refitted within each cohort by repeated stratified 5-fold CV on frozen module definitions; metric = AUROC within strata.

## Primary result

**Hypothesis NOT SUPPORTED in O10b.** Decision rule (verbatim): supported if Δ_comb > 0, permutation p < 0.05 and the bootstrap CI excludes 0.

| | GSE25066 | I-SPY2 (treatment-rule arms) |
|---|---|---|
| n | 465 | 371 |
| R1 AUROC within strata | 0.704 | 0.697 |
| R2 AUROC within strata | 0.736 | 0.686 |
| Δ | +0.031 | -0.011 |

Combined (patient-weighted): Δ_comb = +0.013 [-0.015, +0.045] (bootstrap 95% CI, 2000 reps); conditional permutation p = 0.0050 (B = 200; null mean -0.024, 95th pct -0.008).

Reading the two tests together: the permutation null is centred below 0 because R2 with permuted hub scores is R1 plus uninformative features, which costs discrimination. A small permutation p therefore says the hub scores carry more than noise; the bootstrap CI asks whether R2 beats R1 itself, and it does not exclude 0. Both are required by the rule.

## Cohorts and gene coverage

| cohort          |   n |   residual_disease |   strata |   genes_mapped | features                                                                                        | coverage                                                                                                                                                                |
|:----------------|----:|-------------------:|---------:|---------------:|:------------------------------------------------------------------------------------------------|:------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| GSE25066        | 465 |                372 |        8 |          12263 | prolif, immune, hub_M1, hub_M2, hub_M3, hub_M4, hub_M6, hub_M7, hub_M8, hub_M9, hub_M10         | prolif 10/11; immune 15/18; hub_M1 19/25; hub_M2 22/25; hub_M3 23/25; hub_M4 8/13; hub_M5 8/19; hub_M6 21/25; hub_M7 19/25; hub_M8 13/19; hub_M9 18/25; hub_M10 17/21   |
| I-SPY2          | 371 |                250 |        6 |          18646 | prolif, immune, hub_M1, hub_M2, hub_M3, hub_M4, hub_M5, hub_M6, hub_M7, hub_M8, hub_M9, hub_M10 | prolif 11/11; immune 18/18; hub_M1 24/25; hub_M2 25/25; hub_M3 25/25; hub_M4 13/13; hub_M5 18/19; hub_M6 25/25; hub_M7 25/25; hub_M8 19/19; hub_M9 25/25; hub_M10 20/21 |
| I-SPY2 all arms | 987 |                668 |       22 |          18646 | prolif, immune, hub_M1, hub_M2, hub_M3, hub_M4, hub_M5, hub_M6, hub_M7, hub_M8, hub_M9, hub_M10 | prolif 11/11; immune 18/18; hub_M1 24/25; hub_M2 25/25; hub_M3 25/25; hub_M4 13/13; hub_M5 18/19; hub_M6 25/25; hub_M7 25/25; hub_M8 19/19; hub_M9 25/25; hub_M10 20/21 |

## Secondary analyses (estimates; no tests)

| analysis                                                               |   n |    R1 |    R2 |   delta |   ci_low |   ci_high |
|:-----------------------------------------------------------------------|----:|------:|------:|--------:|---------:|----------:|
| I-SPY2 all arms                                                        | 987 | 0.692 | 0.702 |   0.01  |   -0.009 |     0.031 |
| GSE25066 TNBC only                                                     | 170 | 0.49  | 0.573 |   0.083 |   -0.039 |     0.164 |
| I-SPY2 TNBC only                                                       |  85 | 0.533 | 0.678 |   0.145 |    0.018 |     0.287 |
| I-SPY2 all arms TNBC only                                              | 363 | 0.636 | 0.626 |  -0.01  |   -0.047 |     0.031 |
| GSE25066 frozen O8 deployment models (cohort z-scored features)        | 465 | 0.628 | 0.675 |   0.047 |  nan     |   nan     |
| I-SPY2 frozen O8 deployment models (cohort z-scored features)          | 371 | 0.706 | 0.653 |  -0.053 |  nan     |   nan     |
| I-SPY2 all arms frozen O8 deployment models (cohort z-scored features) | 987 | 0.704 | 0.663 |  -0.041 |  nan     |   nan     |

Frozen transfer z-scores each feature within the cohort (a cohort-level bridge between platforms) and applies the O8 deployment models; features absent from the array are set to the training mean.

## AUROC per stratum (primary sets)

| cohort   | stratum                                     |   n |   residual_disease |    R1 |    R2 |
|:---------|:--------------------------------------------|----:|-------------------:|------:|------:|
| GSE25066 | ISPY|HR+/HER2-                              |  35 |                 32 | 0.729 | 0.677 |
| GSE25066 | ISPY|TNBC                                   |  25 |                 19 | 0.509 | 0.465 |
| GSE25066 | LBJ/IN/GEI|HR+/HER2-                        |  37 |                 31 | 0.645 | 0.871 |
| GSE25066 | LBJ/IN/GEI|TNBC                             |  20 |                 15 | 0.493 | 0.853 |
| GSE25066 | MDACC|HR+/HER2-                             | 193 |                174 | 0.821 | 0.823 |
| GSE25066 | MDACC|TNBC                                  | 105 |                 69 | 0.589 | 0.625 |
| GSE25066 | USO|HR+/HER2-                               |  30 |                 22 | 0.852 | 0.841 |
| GSE25066 | USO|TNBC                                    |  20 |                 10 | 0.6   | 0.57  |
| I-SPY2   | Paclitaxel + Neratinib|HER2+                |  65 |                 39 | 0.654 | 0.648 |
| I-SPY2   | Paclitaxel + Pertuzumab + Trastuzumab|HER2+ |  44 |                 18 | 0.799 | 0.761 |
| I-SPY2   | Paclitaxel + Trastuzumab|HER2+              |  31 |                 23 | 0.674 | 0.625 |
| I-SPY2   | Paclitaxel|HR+/HER2-                        |  94 |                 80 | 0.734 | 0.714 |
| I-SPY2   | Paclitaxel|TNBC                             |  85 |                 68 | 0.636 | 0.647 |
| I-SPY2   | T-DM1 + Pertuzumab|HER2+                    |  52 |                 22 | 0.72  | 0.741 |

