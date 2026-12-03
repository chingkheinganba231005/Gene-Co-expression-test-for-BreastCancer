# O11 — drug-evidence layer (reduced scope)

Protocol: `docs/O11_drug_layer_protocol.md` (committed before any statistic). Context only: nothing here changes the resistance score or recommends a treatment.

Patients: 2849 (16 cohorts; Phase 2 development + the two former locked cohorts).

## Does the RNA level agree with the clinical marker?

AUROC within cohort (patient-weighted over cohorts with ≥ 10 per class), bootstrap 95% CI.

| marker   |   auroc |   ci_low |   ci_high |   patients |   cohorts | target               | pass   |
|:---------|--------:|---------:|----------:|-----------:|----------:|:---------------------|:-------|
| ERBB2    |   0.88  |    0.848 |     0.908 |       1302 |         8 | ≥ 0.85 (lower ≥ 0.8) | True   |
| ESR1     |   0.91  |    0.895 |     0.926 |       1606 |        12 | ≥ 0.9 (lower ≥ 0.85) | True   |
| PGR      |   0.819 |    0.798 |     0.84  |       1606 |        12 | none (descriptive)   |        |

<details><summary>ERBB2 by cohort</summary>

| cohort    | platform   |   n |   pos |   AUROC |
|:----------|:-----------|----:|------:|--------:|
| GSE20194  | GPL96      |  91 |    57 |   0.889 |
| GSE20271  | GPL96      | 178 |    26 |   0.72  |
| GSE240671 | RNA-seq    |  83 |    31 |   0.862 |
| GSE280902 | RNA-seq    |  55 |    18 |   0.939 |
| GSE32646  | GPL570     | 115 |    34 |   0.914 |
| GSE41998  | GPL571     | 253 |    24 |   0.881 |
| GSE50948  | GPL570     | 156 |   114 |   0.917 |
| I-SPY2    | Agilent    | 371 |   192 |   0.922 |

</details>

<details><summary>ESR1 by cohort</summary>

| cohort    | platform   |   n |   pos |   AUROC |
|:----------|:-----------|----:|------:|--------:|
| GSE192341 | RNA-seq    |  85 |    35 |   1     |
| GSE20194  | GPL96      |  34 |    20 |   0.554 |
| GSE20271  | GPL96      | 152 |    93 |   0.87  |
| GSE22093  | GPL96      |  73 |    37 |   0.824 |
| GSE240671 | RNA-seq    |  52 |    30 |   0.97  |
| GSE25066  | GPL96      | 465 |   295 |   0.887 |
| GSE280902 | RNA-seq    |  37 |    25 |   0.973 |
| GSE32646  | GPL570     |  81 |    55 |   0.982 |
| GSE34138  | GPL6884    | 177 |   120 |   0.963 |
| GSE41998  | GPL571     | 229 |   104 |   0.934 |
| GSE50948  | GPL570     |  42 |    26 |   0.904 |
| I-SPY2    | Agilent    | 179 |    94 |   0.92  |

</details>

<details><summary>PGR by cohort</summary>

| cohort    | platform   |   n |   pos |   AUROC |
|:----------|:-----------|----:|------:|--------:|
| GSE192341 | RNA-seq    |  85 |    35 |   0.947 |
| GSE20194  | GPL96      |  34 |    20 |   0.684 |
| GSE20271  | GPL96      | 152 |    93 |   0.76  |
| GSE22093  | GPL96      |  73 |    37 |   0.667 |
| GSE240671 | RNA-seq    |  52 |    30 |   0.905 |
| GSE25066  | GPL96      | 465 |   295 |   0.754 |
| GSE280902 | RNA-seq    |  37 |    25 |   0.933 |
| GSE32646  | GPL570     |  81 |    55 |   0.922 |
| GSE34138  | GPL6884    | 177 |   120 |   0.956 |
| GSE41998  | GPL571     | 229 |   104 |   0.825 |
| GSE50948  | GPL570     |  42 |    26 |   0.796 |
| I-SPY2    | Agilent    | 179 |    94 |   0.831 |

</details>

## Subtype check (descriptive)

Flag when the RNA level is past the median of the opposite clinical group on the same platform (only for markers that passed their target).

| ref_platform   | subtype   |   patients |   flag_rate |
|:---------------|:----------|-----------:|------------:|
| Agilent        | HER2+     |        192 |       0.036 |
| Agilent        | HR+/HER2- |         94 |       0.085 |
| Agilent        | TNBC      |         85 |       0.012 |
| GPL570         | HER2+     |        268 |       0.067 |
| GPL570         | HR+/HER2- |         81 |       0.025 |
| GPL570         | TNBC      |        124 |       0.024 |
| GPL6884        | HR+/HER2- |        120 |       0     |
| GPL6884        | TNBC      |         57 |       0.035 |
| GPL96          | HER2+     |        124 |       0.145 |
| GPL96          | HR+/HER2- |        549 |       0.12  |
| GPL96          | TNBC      |        404 |       0.067 |
| RNA-seq        | HER2+     |         49 |       0.061 |
| RNA-seq        | HR+/HER2- |         90 |       0.222 |
| RNA-seq        | TNBC      |        612 |       0.283 |

| flag                        |   patients |
|:----------------------------|-----------:|
| ERBB2 high for stated HER2− |        209 |
| ESR1 low for stated HR+     |         67 |
| ERBB2 low for stated HER2+  |         46 |
| ESR1 high for stated TNBC   |         26 |

### Post-hoc display guard (decided after seeing the flag rates above)

Absolute RNA levels shift between studies even on one platform (e.g. ERBB2 ranks near 0.85–0.89 in TNBC on RNA-seq vs ≈ 0.5 on microarrays; the RNA-seq HER2+ reference is two small cohorts), so a median rule can flag many patients whose subtype is right. The app shows the subtype check for a marker on a platform only if it flags ≤ 10% of patients in each clinical group there; otherwise it shows the level alone.

| platform   | marker   |   flag_rate_HER2+ |   flag_rate_HER2- | shown   |   flag_rate_HR+/HER2- |   flag_rate_TNBC |
|:-----------|:---------|------------------:|------------------:|:--------|----------------------:|-----------------:|
| Agilent    | ERBB2    |             0.036 |             0.006 | True    |               nan     |          nan     |
| Agilent    | ESR1     |           nan     |           nan     | True    |                 0.085 |            0     |
| GPL570     | ERBB2    |             0.076 |             0.041 | True    |               nan     |          nan     |
| GPL570     | ESR1     |           nan     |           nan     | True    |                 0     |            0     |
| GPL6884    | ESR1     |           nan     |           nan     | True    |                 0     |            0.035 |
| GPL96      | ERBB2    |             0.168 |             0.015 | False   |               nan     |          nan     |
| GPL96      | ESR1     |           nan     |           nan     | False   |                 0.104 |            0.057 |
| RNA-seq    | ERBB2    |             0.061 |             0.271 | False   |               nan     |          nan     |
| RNA-seq    | ESR1     |           nan     |           nan     | True    |                 0.022 |            0.002 |

## Drug evidence

US FDA label indications (openFDA) and Hong Kong Drug Office registered products, retrieved 2026-12-03 (HK database last updated 27-Nov-2026). Registration is not an approved indication or reimbursement.

| marker   | drug                   | fda_brand         |   fda_label_date | mentions_breast   | mentions_HER2   | mentions_HR   | mentions_PD-L1   | mentions_TNBC   | mentions_DNA marker   | shown   | statement                                                                                                                           | hk_registered   |   hk_products | hk_reg_nos                                                              |
|:---------|:-----------------------|:------------------|-----------------:|:------------------|:----------------|:--------------|:-----------------|:----------------|:----------------------|:--------|:------------------------------------------------------------------------------------------------------------------------------------|:----------------|--------------:|:------------------------------------------------------------------------|
| ERBB2    | trastuzumab            | Herceptin         |         20260529 | True              | True            | False         | False            | False           | False                 | True    | label requires HER2-positive disease (for at least one indication)                                                                  | True            |            16 | HK-50617 HK-50618 HK-56694 HK-62822 HK-63486 HK-63487 HK-64165 HK-66513 |
| ERBB2    | pertuzumab             | PERJETA           |         20260430 | True              | True            | False         | False            | False           | False                 | True    | label requires HER2-positive disease (for at least one indication)                                                                  | True            |             3 | HK-62758 HK-67118 HK-67119                                              |
| ERBB2    | trastuzumab emtansine  | KADCYLA           |         20260401 | True              | True            | False         | False            | False           | False                 | True    | label requires HER2-positive disease (for at least one indication)                                                                  | True            |             2 | HK-63486 HK-63487                                                       |
| ERBB2    | trastuzumab deruxtecan | Enhertu           |         20260515 | True              | True            | True          | False            | False           | False                 | True    | label requires HER2-positive disease (for at least one indication)                                                                  | True            |             1 | HK-67288                                                                |
| ERBB2    | lapatinib              | TYKERB            |         20260127 | True              | True            | True          | False            | False           | False                 | True    | label requires HER2-positive disease (for at least one indication)                                                                  | True            |             4 | HK-56194 HK-66822 HK-67443 HK-69038                                     |
| ERBB2    | neratinib              | Nerlynx           |         20260702 | True              | True            | False         | False            | False           | False                 | True    | label requires HER2-positive disease (for at least one indication)                                                                  | True            |             1 | HK-66416                                                                |
| ERBB2    | tucatinib              | TUKYSA            |         20261014 | True              | True            | False         | False            | False           | False                 | True    | label requires HER2-positive disease (for at least one indication)                                                                  | True            |             2 | HK-67458 HK-67459                                                       |
| ESR1     | tamoxifen              | Tamoxifen Citrate |         20260430 | True              | False           | False         | False            | False           | False                 | True    | breast-cancer label, not selected by this marker                                                                                    | True            |            14 | HK-19529 HK-29460 HK-36023 HK-36024 HK-37218 HK-40706 HK-59254 HK-64015 |
| ESR1     | letrozole              | LETROZOLE         |         20261103 | True              | False           | True          | False            | False           | False                 | True    | label requires hormone-receptor-positive disease (for at least one indication)                                                      | True            |            12 | HK-42537 HK-58595 HK-59879 HK-61538 HK-61622 HK-62001 HK-64679 HK-65626 |
| ESR1     | anastrozole            | Anastrozole       |         20261110 | True              | False           | True          | False            | False           | False                 | True    | label requires hormone-receptor-positive disease (for at least one indication)                                                      | True            |            12 | HK-42327 HK-59104 HK-59880 HK-59928 HK-61106 HK-61332 HK-61539 HK-64974 |
| ESR1     | exemestane             | EXEMESTANE        |         20261019 | True              | False           | True          | False            | False           | False                 | True    | label requires hormone-receptor-positive disease (for at least one indication)                                                      | True            |             6 | HK-46969 HK-61725 HK-62482 HK-65012 HK-65667 HK-69259                   |
| ESR1     | fulvestrant            | Fulvestrant       |         20261122 | True              | True            | True          | False            | False           | False                 | True    | label requires hormone-receptor-positive disease (for at least one indication)                                                      | True            |             9 | HK-57103 HK-65886 HK-66527 HK-66730 HK-67531 HK-67537 HK-67587 HK-68330 |
| ESR1     | palbociclib            | Ibrance           |         20260706 | True              | True            | True          | False            | False           | True                  | True    | label requires hormone-receptor-positive disease (for at least one indication); label also requires a DNA test for some indications | True            |             3 | HK-66989 HK-66990 HK-66991                                              |
| ESR1     | ribociclib             | KISQALI           |         20260701 | True              | True            | True          | False            | False           | False                 | True    | label requires hormone-receptor-positive disease (for at least one indication)                                                      | True            |             1 | HK-65561                                                                |
| ESR1     | abemaciclib            | Verzenio          |         20260918 | True              | True            | True          | False            | False           | False                 | True    | label requires hormone-receptor-positive disease (for at least one indication)                                                      | True            |             3 | HK-66494 HK-66495 HK-66496                                              |
| ESR1     | elacestrant            | ORSERDU           |         20261111 | True              | True            | True          | False            | False           | True                  | True    | label requires hormone-receptor-positive disease (for at least one indication); label also requires a DNA test for some indications | True            |             2 | HK-68498 HK-68499                                                       |
| ESR1     | alpelisib              | PIQRAY            |         20261028 | True              | True            | True          | False            | False           | True                  | True    | label requires hormone-receptor-positive disease (for at least one indication); label also requires a DNA test for some indications | True            |             3 | HK-66925 HK-66926 HK-66927                                              |
| ESR1     | capivasertib           | TRUQAP            |         20260916 | True              | True            | True          | False            | False           | True                  | True    | label requires hormone-receptor-positive disease (for at least one indication); label also requires a DNA test for some indications | True            |             2 | HK-68506 HK-68507                                                       |
| ESR1     | everolimus             | EVEROLIMUS        |         20260630 | True              | True            | True          | False            | False           | False                 | True    | label requires hormone-receptor-positive disease (for at least one indication)                                                      | True            |            14 | HK-54333 HK-54334 HK-54335 HK-59060 HK-59061 HK-61710 HK-63765 HK-63766 |
| CD274    | pembrolizumab          | KEYTRUDA          |         20261016 | True              | False           | False         | True             | True            | False                 | True    | label requires PD-L1-positive disease (for at least one indication)                                                                 | True            |             1 | HK-64228                                                                |
| CD274    | atezolizumab           | TECENTRIQ         |         20261013 | False             | False           | False         | False            | False           | False                 | False   | not shown (no breast-cancer indication in the current US label)                                                                     | True            |             4 | HK-65567 HK-66341 HK-66613 HK-69008                                     |
| TACSTD2  | sacituzumab govitecan  | TRODELVY          |         20260624 | True              | True            | True          | True             | True            | False                 | True    | breast-cancer label, not selected by this marker                                                                                    | True            |             1 | HK-67599                                                                |
| TACSTD2  | datopotamab deruxtecan | DATROWAY          |         20260527 | True              | True            | True          | True             | True            | False                 | True    | breast-cancer label, not selected by this marker                                                                                    | True            |             1 | HK-69101                                                                |

Frozen reference for the app: `frozen/model_A_v1/markers.json`.

