# P3 — v2 locked test (run once)

Protocol: `docs/P3_locked_test_protocol.md`, committed before any locked file was downloaded. Frozen models: `frozen/model_A_v2/` (A_v2, A_v2_panel, K2) and `frozen/model_A_v1/C1.json`. Nothing refitted, recalibrated or re-chosen.

## Primary result (the target decision)

**Success criterion NOT MET.** HER2+ patients treated with anti-HER2 therapy in GSE230881 and GSE130786 (n = 141, 73 with residual disease):

1. AUROC within strata of Model A v2 = **0.667** [0.574, 0.758], one-sided permutation p = 0.0015 → met.
2. Residual-disease rate in the top fifth = **64%** [48%, 81%] (n = 28) vs 52% on average; difference +13% [-4%, +30%] → not met.

Development expectation (leave-one-cohort-out): HER2+ AUROC 0.66; top fifth 77% vs 54%.

## Reading (written after the one-time run; no number above was changed)

- **The primary criterion is not met.** Discrimination replicated: AUROC 0.667 in the target group, the
  same as in development (0.66), p = 0.0015. The second part, a top fifth with more residual disease
  than average, points the right way (+13 points) but its interval includes zero. With 141 patients the
  top fifth holds only 28, so the interval is about ±17 points wide: the test could not confirm an
  effect of the size seen in development (+23 points). This is a power shortfall, not a reversal,
  but the pre-declared rule says not met and that stands.
- **v2 beats v1 where it was meant to.** In the target group v2 − v1 = +0.089 [+0.013, +0.160]: the
  HER2-amplicon and ER terms added for HER2+ tumours work on new patients. This also answers the V1/V2
  rule-reading question from development in favour of V2.
- **Panel version: positive on real panel data.** On TRYPHAENA (NanoString, trastuzumab + pertuzumab,
  173 patients) the frozen panel model gives AUROC 0.650 [0.563, 0.732], p = 0.0005, and a top fifth
  with 63% residual disease vs 41% on average (+22 points [+8, +36]). This is secondary evidence, but it
  is the first test of the score on a clinical-style gene panel rather than a whole-transcriptome array.
- **Against clinical factors (GSE230881):** v2 0.799 vs K2 0.697 over all subtypes (difference +0.10
  [−0.03, +0.26]); in HER2+ both models' top fifths reached 80%. Too few patients to separate them.
- **TNBC (secondary):** 23 patients, AUROC 0.43; no conclusion possible. HR+/HER2− has only 3 pCRs, so
  its AUROC (0.92) means little.
- **App percentiles do not transfer between platforms.** On the Agilent two-colour tumour channel
  (GSE130786, no matching development platform, so subtype centres were used) most patients fell below
  the 20th training percentile (49 of 141 in the target set vs 7 above the 80th). Rates inside the
  app bands still ran the right way (pCR 61% at ≤ 20th; residual disease 71% at ≥ 80th). Fifths within
  the cohort, as in the protocol, do not have this problem. A deployed test needs one fixed platform
  with its own reference set.
- **Calibration:** observed residual-disease rates were inside the site interval in every set except
  HR+/HER2− (96% observed; almost everyone had residual disease).

**What it means for the project.** The score's ranking ability is real and transfers to new hospitals,
new platforms and a clinical panel. The specific claim "the top fifth of HER2+ patients is enriched for
residual disease" is supported in development (737 patients) and on TRYPHAENA (173), but was not
confirmed in the 141-patient locked set. The next confirmatory step needs a larger HER2+ cohort
(≈ 400+ patients for a ±10-point interval on the top fifth), ideally on one fixed panel.

## Discrimination (AUROC within strata, bootstrap 95% CI)

| set                                              |   n |   residual_disease |   AUROC v2 |   v2 lo |   v2 hi |   AUROC v1 |   v1 lo |   v1 hi |   AUROC K2 |   K2 lo |   K2 hi |
|:-------------------------------------------------|----:|-------------------:|-----------:|--------:|--------:|-----------:|--------:|--------:|-----------:|--------:|--------:|
| Primary: HER2+ anti-HER2 (GSE230881 + GSE130786) | 141 |                 73 |      0.667 |   0.574 |   0.758 |      0.578 |   0.475 |   0.681 |    nan     | nan     | nan     |
| GSE130786 (HER2+, all arms)                      | 110 |                 63 |      0.642 |   0.53  |   0.746 |      0.55  |   0.437 |   0.67  |    nan     | nan     | nan     |
| GSE230881 HER2+ trastuzumab                      |  31 |                 10 |      0.757 |   0.562 |   0.914 |      0.676 |   0.471 |   0.862 |    nan     | nan     | nan     |
| GSE230881 all subtypes                           | 146 |                109 |      0.799 |   0.725 |   0.867 |      0.775 |   0.701 |   0.843 |      0.697 |   0.52  |   0.842 |
| GSE230881 HER2+                                  |  49 |                 23 |      0.788 |   0.654 |   0.908 |      0.761 |   0.62  |   0.881 |      0.706 |   0.544 |   0.839 |
| GSE230881 HR+/HER2-                              |  74 |                 71 |      0.92  |   0.831 |   0.986 |      0.911 |   0.817 |   0.986 |      0.744 |   0.437 |   1     |
| GSE230881 TNBC                                   |  23 |                 15 |      0.433 |   0.2   |   0.675 |      0.367 |   0.158 |   0.592 |      0.529 |   0.275 |   0.767 |

## Paired differences

| comparison   | set                    |   n |   estimate |   ci_low |   ci_high |
|:-------------|:-----------------------|----:|-----------:|---------:|----------:|
| v2 − v1      | Primary set            | 141 |      0.089 |    0.013 |     0.16  |
| v2 − v1      | GSE230881 all subtypes | 146 |      0.024 |   -0.013 |     0.064 |
| v2 − K2      | GSE230881 all subtypes | 146 |      0.102 |   -0.03  |     0.261 |
| v2 − K2      | GSE230881 HER2+        |  49 |      0.082 |   -0.094 |     0.258 |

## Panel model on TRYPHAENA (NanoString)

AUROC 0.650 [0.563, 0.732], n = 173 (70 residual disease), one-sided permutation p = 0.0005.

## Top and bottom fifths (fifths within stratum)

| set                     | model    | group       | outcome          |   n |   n_group |   rate |   ci_low |   ci_high |   average |   difference |   diff_lo |   diff_hi |
|:------------------------|:---------|:------------|:-----------------|----:|----------:|-------:|---------:|----------:|----------:|-------------:|----------:|----------:|
| Primary set             | v2       | highest 20% | residual disease | 141 |        28 |  0.643 |    0.48  |     0.815 |     0.518 |        0.125 |    -0.038 |     0.297 |
| Primary set             | v1       | highest 20% | residual disease | 141 |        28 |  0.464 |    0.3   |     0.64  |     0.518 |       -0.053 |    -0.218 |     0.122 |
| Primary set             | v2       | lowest 20%  | pCR              | 141 |        28 |  0.643 |    0.478 |     0.8   |     0.482 |        0.161 |    -0.004 |     0.318 |
| GSE230881 HER2+         | v2       | highest 20% | residual disease |  49 |        10 |  0.8   |    0.556 |     1     |     0.469 |        0.331 |     0.086 |     0.531 |
| GSE230881 HER2+         | v2       | lowest 20%  | pCR              |  49 |        10 |  0.9   |    0.7   |     1     |     0.531 |        0.369 |     0.169 |     0.469 |
| GSE230881 HER2+         | K2       | highest 20% | residual disease |  49 |        10 |  0.8   |    0.555 |     1     |     0.469 |        0.331 |     0.086 |     0.531 |
| GSE230881 HER2+         | K2       | lowest 20%  | pCR              |  49 |         9 |  0.889 |    0.667 |     1     |     0.531 |        0.358 |     0.136 |     0.469 |
| GSE230881 TNBC          | v2       | highest 20% | residual disease |  23 |         5 |  0.6   |    0     |     1     |     0.652 |       -0.052 |    -0.652 |     0.348 |
| GSE230881 TNBC          | v2       | lowest 20%  | pCR              |  23 |         5 |  0.4   |    0     |     1     |     0.348 |        0.052 |    -0.348 |     0.652 |
| GSE230881 TNBC          | K2       | highest 20% | residual disease |  23 |         4 |  0.75  |    0.25  |     1     |     0.652 |        0.098 |    -0.402 |     0.348 |
| GSE230881 TNBC          | K2       | lowest 20%  | pCR              |  23 |         4 |  0.25  |    0     |     1     |     0.348 |       -0.098 |    -0.348 |     0.652 |
| TRYPHAENA (panel model) | v2_panel | highest 20% | residual disease | 173 |        35 |  0.629 |    0.481 |     0.767 |     0.405 |        0.224 |     0.077 |     0.362 |

## What the app shows (fixed percentile cut-offs from the training patients)

| set            |   n |   n ≤ 20th pct |   pCR rate ≤ 20th |   n ≥ 80th pct |   RD rate ≥ 80th |   average RD |
|:---------------|----:|---------------:|------------------:|---------------:|-----------------:|-------------:|
| Primary set    | 141 |             49 |             0.612 |              7 |            0.714 |        0.518 |
| GSE230881 TNBC |  23 |              1 |             0     |              5 |            0.6   |        0.652 |

## Calibration of the v2 probability

| set                 |   n |   observed_RD |   mean_predicted |   calib_intercept |   calib_slope |   mean_site_low |   mean_site_high | observed_inside_site_interval   |
|:--------------------|----:|--------------:|-----------------:|------------------:|--------------:|----------------:|-----------------:|:--------------------------------|
| GSE230881 all       | 146 |         0.747 |            0.687 |             0.362 |         1.477 |           0.436 |            0.868 | True                            |
| GSE230881 HER2+     |  49 |         0.469 |            0.535 |            -0.338 |         0.964 |           0.297 |            0.773 | True                            |
| GSE230881 HR+/HER2- |  74 |         0.959 |            0.817 |             1.737 |         2.894 |           0.57  |            0.94  | False                           |
| GSE230881 TNBC      |  23 |         0.652 |            0.597 |             0.253 |        -0.334 |           0.304 |            0.839 | True                            |
| GSE130786           | 110 |         0.573 |            0.433 |             0.631 |         0.812 |           0.186 |            0.714 | True                            |

## Per stratum

| stratum                    |   n |   RD |   AUROC v2_panel |   AUROC v2 |   AUROC v1 |
|:---------------------------|----:|-----:|-----------------:|-----------:|-----------:|
| GSE109710|HER2+|all        | 173 |   70 |             0.65 |    nan     |    nan     |
| GSE130786|HER2+|TCH        |  31 |   16 |           nan    |      0.638 |      0.504 |
| GSE130786|HER2+|TCHTy      |  50 |   25 |           nan    |      0.696 |      0.627 |
| GSE130786|HER2+|TCTy       |  29 |   22 |           nan    |      0.552 |      0.468 |
| GSE230881|HER2+|wP-FEC     |  49 |   23 |           nan    |      0.788 |      0.761 |
| GSE230881|HR+/HER2-|wP-FEC |  74 |   71 |           nan    |      0.92  |      0.911 |
| GSE230881|TNBC|wP-FEC      |  23 |   15 |           nan    |      0.433 |      0.367 |

## Curation record

GSE230881: 146 Prospective.Validation samples; duplicates of GPL570 development samples (rank r > 0.99): 0
GSE130786 response values: ['PCR', 'RD']
GSE130786: 110 arrays, 41000 non-control probes (tumour channel rProcessedSignal); no development cohort on GPL6480, so no duplicate check applies
GSE109710 pcr values: ['0', '1']; arm not annotated → one stratum
GSE109710: 815 panel genes, 759 mapped to Ensembl
Exclusions: {}

Strata (class counts only):

| stratum                    |   n |   residual_disease |
|:---------------------------|----:|-------------------:|
| GSE109710|HER2+|all        | 173 |                 70 |
| GSE130786|HER2+|TCH        |  31 |                 16 |
| GSE130786|HER2+|TCHTy      |  50 |                 25 |
| GSE130786|HER2+|TCTy       |  29 |                 22 |
| GSE230881|HER2+|wP-FEC     |  49 |                 23 |
| GSE230881|HR+/HER2-|wP-FEC |  74 |                 71 |
| GSE230881|TNBC|wP-FEC      |  23 |                 15 |


