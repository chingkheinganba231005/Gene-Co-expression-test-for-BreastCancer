# O8 — models (fitting diagnostics)

Protocol: `docs/O8_model_protocol.md` (pre-declared). As declared, this report contains **no discrimination or calibration metric on real labels**; those are computed in O10.

## Chosen hyperparameters (inner leave-one-study-out, log-loss)

### Elastic net

| fold           | rung   |   n_features |   l1_ratio |         C |   nonzero | converged   |
|:---------------|:-------|-------------:|-----------:|----------:|----------:|:------------|
| lodo_GSE192341 | R1     |            4 |        0   | 100       |         4 | True        |
| lodo_GSE192341 | R2     |           17 |        0   |   0.0316  |        17 | True        |
| lodo_GSE192341 | R3     |           40 |        1   |   0.1     |        12 | True        |
| lodo_GSE240671 | R1     |            4 |        1   |   0.00316 |         1 | True        |
| lodo_GSE240671 | R2     |           14 |        1   |   0.001   |         0 | True        |
| lodo_GSE240671 | R3     |           34 |        0.5 |   0.001   |         0 | True        |
| lodo_GSE280902 | R1     |            4 |        0.5 |   0.1     |         4 | True        |
| lodo_GSE280902 | R2     |           16 |        0   |   0.01    |        16 | True        |
| lodo_GSE280902 | R3     |           38 |        0   |   0.01    |        38 | True        |
| lodo_GSE341672 | R1     |            4 |        0   |   0.01    |         4 | True        |
| lodo_GSE341672 | R2     |            8 |        0   |   0.0316  |         8 | True        |
| lodo_GSE341672 | R3     |           22 |        0   |   0.01    |        22 | True        |
| all            | R1     |            4 |        0   |   0.0316  |         4 | True        |
| all            | R2     |           14 |        0   |   0.01    |        14 | True        |
| all            | R3     |           34 |        0   |   0.00316 |        34 | True        |

### XGBoost

| fold           | rung   |   n_features |   max_depth |   n_estimators |
|:---------------|:-------|-------------:|------------:|---------------:|
| lodo_GSE192341 | R1     |            4 |           1 |            100 |
| lodo_GSE192341 | R2     |           17 |           1 |            100 |
| lodo_GSE192341 | R3     |           40 |           1 |             50 |
| lodo_GSE240671 | R1     |            4 |           1 |            100 |
| lodo_GSE240671 | R2     |           14 |           1 |             50 |
| lodo_GSE240671 | R3     |           34 |           1 |             50 |
| lodo_GSE280902 | R1     |            4 |           1 |            100 |
| lodo_GSE280902 | R2     |           16 |           1 |            100 |
| lodo_GSE280902 | R3     |           38 |           1 |            100 |
| lodo_GSE341672 | R1     |            4 |           2 |             50 |
| lodo_GSE341672 | R2     |            8 |           2 |            100 |
| lodo_GSE341672 | R3     |           22 |           1 |             50 |
| all            | R1     |            4 |           2 |             50 |
| all            | R2     |           14 |           2 |             50 |
| all            | R3     |           34 |           1 |             50 |

Elastic-net fits that did not converge: 0.

## Deployment elastic-net coefficients (`all` fit, per SD of each feature)

Positive = higher probability of residual disease. Subtype coefficients are per SD of the dummy (TNBC reference). Module labels from O6.

### R1 (C = 0.0316, l1_ratio = 0.0)

|               |   coef | module_label   |
|:--------------|-------:|:---------------|
| sub_HER2+     | -0.168 |                |
| sub_HR+/HER2- |  0.664 |                |
| prolif        | -0.176 |                |
| immune        | -0.251 |                |

### R2 (C = 0.01, l1_ratio = 0.0)

|               |   coef | module_label                                 |
|:--------------|-------:|:---------------------------------------------|
| sub_HER2+     | -0.138 |                                              |
| sub_HR+/HER2- |  0.651 |                                              |
| prolif        | -0.042 |                                              |
| immune        | -0.081 |                                              |
| hub_M1        | -0.067 | allograft rejection                          |
| hub_M2        | -0.065 | g2m checkpoint                               |
| hub_M3        |  0.056 | kras signaling up                            |
| hub_M4        |  0.059 | estrogen response early                      |
| hub_M5        |  0.018 | Extension of Telomeres                       |
| hub_M6        |  0.092 | epithelial mesenchymal transition            |
| hub_M7        |  0.058 | negative regulation of developmental process |
| hub_M8        |  0.052 | tgf beta signaling                           |
| hub_M9        |  0.06  | adipogenesis                                 |
| hub_M10       | -0.077 | il6 jak stat3 signaling                      |

### R3 (C = 0.00316, l1_ratio = 0.0)

|                        |   coef | module_label                                 |
|:-----------------------|-------:|:---------------------------------------------|
| sub_HER2+              | -0.063 |                                              |
| sub_HR+/HER2-          |  0.685 |                                              |
| prolif                 | -0.019 |                                              |
| immune                 | -0.022 |                                              |
| hub_M1                 | -0.015 | allograft rejection                          |
| hub_M2                 | -0.02  | g2m checkpoint                               |
| hub_M3                 |  0.021 | kras signaling up                            |
| hub_M4                 |  0.024 | estrogen response early                      |
| hub_M5                 | -0.007 | Extension of Telomeres                       |
| hub_M6                 |  0.028 | epithelial mesenchymal transition            |
| hub_M7                 |  0.021 | negative regulation of developmental process |
| hub_M8                 |  0.011 | tgf beta signaling                           |
| hub_M9                 |  0.017 | adipogenesis                                 |
| hub_M10                | -0.019 | il6 jak stat3 signaling                      |
| coh_M1                 |  0.002 | allograft rejection                          |
| coh_M2                 | -0.013 | g2m checkpoint                               |
| coh_M3                 | -0.011 | kras signaling up                            |
| coh_M4                 | -0.001 | estrogen response early                      |
| coh_M5                 | -0.019 | Extension of Telomeres                       |
| coh_M6                 |  0.005 | epithelial mesenchymal transition            |
| coh_M7                 | -0.016 | negative regulation of developmental process |
| coh_M8                 |  0.002 | tgf beta signaling                           |
| coh_M9                 | -0.007 | adipogenesis                                 |
| coh_M10                | -0.045 | il6 jak stat3 signaling                      |
| pair PLXDC1 > INPP5D   |  0.054 |                                              |
| pair ARHGEF15 > KLRC2  |  0.06  |                                              |
| pair ADGRA2 > NCKAP1L  |  0.05  |                                              |
| pair LAMA4 > KIF20A    |  0.068 |                                              |
| pair TLR8 > RHOJ       | -0.052 |                                              |
| pair ITGAL > NOTCH4    | -0.046 |                                              |
| pair MSRB3 > TIGIT     |  0.051 |                                              |
| pair LRRC32 > ARHGAP25 |  0.037 |                                              |
| pair TNFSF13B > ADAM12 | -0.057 |                                              |
| pair DLGAP5 > ESAM     | -0.042 |                                              |

## Selected k-TSP hub pairs (outer training sets)

Module numbers are fold-specific (see O7 §6 for their match to the final modules).

**lodo_GSE192341:** PLXDC1 > ALDH16A1 (M7–M2); SYDE1 > ZNF524 (M12–M4); NTHL1 > CLMP (M4–M8); PAFAH1B3 > COL10A1 (M4–M10); CCN4 > TMC8 (M8–M1); EFNB1 > DCHS1 (M12–M7); ADGRA2 > IGSF6 (M7–M5); ADAM12 > IGFBP6 (M10–M12); ASPN > CD2 (M10–M5); LRRC32 > PDCD1LG2 (M7–M5)

**lodo_GSE240671:** MEDAG > DOCK2 (M6–M1); FASLG > CNN1 (M3–M6); PLXDC1 > INPP5D (M4–M1); IRAG1 > HK3 (M9–M3); TMEM150B > LHFPL6 (M3–M4); AURKA > SRPX (M2–M6); NCF2 > EDNRA (M3–M9); CD274 > NRN1 (M3–M6); CD48 > TGFB1I1 (M1–M10); IL12RB1 > FOXF2 (M1–M6)

**lodo_GSE280902:** FHL1 > ARHGAP11A (M9–M3); HK3 > GEM (M10–M9); CCR1 > SDC2 (M10–M12); CILP > IGLL5 (M11–M10); IKZF1 > NOTCH4 (M1–M5); ICAM1 > TMEM119 (M10–M11); AOC3 > SLA (M9–M1); CHRDL1 > EXO1 (M11–M3); FAP > FCGR1BP (M7–M10); INPP5D > COL14A1 (M1–M11)

**lodo_GSE341672:** DOCK8 > RGS5 (M1–M4); LAMA4 > KIF20A (M2–M3); ARHGAP25 > CD34 (M1–M4); ITGAL > NOTCH4 (M1–M4); NCAPH > MMRN2 (M3–M4); FYB1 > PRRX1 (M1–M2); DIPK2B > SPN (M4–M1); ESPL1 > ESAM (M3–M4); CORO1A > AQP1 (M1–M4); DOCK2 > FZD4 (M1–M4)

**all:** PLXDC1 > INPP5D (M3–M1); ARHGEF15 > KLRC2 (M9–M10); ADGRA2 > NCKAP1L (M3–M1); LAMA4 > KIF20A (M6–M2); TLR8 > RHOJ (M10–M3); ITGAL > NOTCH4 (M1–M9); MSRB3 > TIGIT (M6–M1); LRRC32 > ARHGAP25 (M3–M1); TNFSF13B > ADAM12 (M10–M6); DLGAP5 > ESAM (M2–M9)

## Stability of module coefficients across folds (R2 elastic net)

Fold modules are matched to final modules when Jaccard ≥ 0.3; `—` = no matching module in that fold; `+0.00` = matched but shrunk to zero. Agreement counts only non-zero coefficients.

| final_module   | label                                        | lodo_GSE192341   | lodo_GSE240671   | lodo_GSE280902   | lodo_GSE341672   |   all | sign_agreement   |
|:---------------|:---------------------------------------------|:-----------------|:-----------------|:-----------------|:-----------------|------:|:-----------------|
| M1             | allograft rejection                          | -0.04            | +0.00            | -0.05            | -0.20            | -0.07 | 4/4              |
| M2             | g2m checkpoint                               | -0.05            | +0.00            | -0.04            | -0.17            | -0.07 | 4/4              |
| M3             | kras signaling up                            | +0.07            | +0.00            | —                | —                |  0.06 | 2/2              |
| M4             | estrogen response early                      | +0.07            | +0.00            | —                | —                |  0.06 | 2/2              |
| M5             | Extension of Telomeres                       | +0.05            | +0.00            | -0.01            | —                |  0.02 | 2/3              |
| M6             | epithelial mesenchymal transition            | +0.13            | +0.00            | +0.06            | —                |  0.09 | 3/3              |
| M7             | negative regulation of developmental process | +0.04            | —                | —                | —                |  0.06 | 2/2              |
| M8             | tgf beta signaling                           | -0.04            | —                | —                | —                |  0.05 | 1/2              |
| M9             | adipogenesis                                 | —                | —                | —                | —                |  0.06 | 1/1              |
| M10            | il6 jak stat3 signaling                      | —                | —                | -0.06            | —                | -0.08 | 2/2              |

## Explanation summary

| rung   | model   | top groups by mean |logit contribution| (held-out patients)                                                                                                  |
|:-------|:--------|:-------------------------------------------------------------------------------------------------------------------------------------------------------------|
| R1     | enet    | subtype 0.45, immune 0.15, prolif 0.12                                                                                                                       |
| R1     | xgb     | subtype 0.42, immune 0.32, prolif 0.23                                                                                                                       |
| R2     | enet    | subtype 0.46, unmatched module 0.22, immune 0.06, M6 epithelial mesenchymal 0.05, M1 allograft rejection 0.04, M2 g2m checkpoint 0.04                        |
| R2     | xgb     | unmatched module 0.39, subtype 0.27, immune 0.14, M2 g2m checkpoint 0.11, prolif 0.07, M4 estrogen response earl 0.06                                        |
| R3     | enet    | subtype 0.47, unmatched module 0.22, M5 Extension of Telomeres 0.09, M3 kras signaling up 0.07, M1 allograft rejection 0.07, M8 tgf beta signaling 0.05      |
| R3     | xgb     | unmatched module 0.30, subtype 0.20, M1 allograft rejection 0.09, M3 kras signaling up 0.07, M10 il6 jak stat3 signalin 0.06, M5 Extension of Telomeres 0.05 |

Fold-specific modules are named by their matched final module (Jaccard ≥ 0.3); others are pooled as `unmatched module`. Absolute contributions are summed within a group, then averaged over held-out patients.

## Leak check: labels permuted within study × subtype (R3, full nested pipeline)

Protocol Amendment 1. **Within study × subtype** is the leak test (expected 0.5). **Within subtype** (pooled across studies, the form of the O10 primary metric) and **pooled** keep the subtype and study outcome-rate structure, so their null differs from 0.5 without any leak. Within subtype it falls *below* 0.5: with no study term, a held-out study with a high residual-disease rate is predicted by a model trained on lower-rate studies, so pooled out-of-fold predictions are anti-correlated with study outcome rates. This value is the permutation null carried into O10.

|                             |   enet |   xgb |
|:----------------------------|-------:|------:|
| within_study_x_subtype mean |  0.5   | 0.49  |
| within_study_x_subtype std  |  0.026 | 0.05  |
| within_study_x_subtype min  |  0.472 | 0.434 |
| within_study_x_subtype max  |  0.565 | 0.607 |
| within_subtype mean         |  0.391 | 0.404 |
| within_subtype std          |  0.006 | 0.043 |
| within_subtype min          |  0.383 | 0.34  |
| within_subtype max          |  0.402 | 0.487 |
| pooled mean                 |  0.553 | 0.551 |
| pooled std                  |  0.007 | 0.041 |
| pooled min                  |  0.547 | 0.46  |
| pooled max                  |  0.568 | 0.59  |

