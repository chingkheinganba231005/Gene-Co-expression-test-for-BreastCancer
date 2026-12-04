# P3 — v2 development cohorts

Built by `python -m coexpr.phase3.cohorts`, `python -m coexpr.phase3.newdata`, `python -m coexpr.phase3.combine` (protocol `docs/P3_data_protocol.md`). The v2 locked sets (GSE230881, GSE130786, GSE109710) are not read.

**Included: 4305 patients in 24 cohorts, 8 platforms** (2893 residual disease; HER2+ 1075, TNBC 1755, HR+/HER2- 1475).

| cohort    | platform     |   n |   residual_disease |   HER2+ |   HR+/HER2- |   TNBC |
|:----------|:-------------|----:|-------------------:|--------:|------------:|-------:|
| GSE123845 | RNA-seq      | 112 |                 70 |      42 |          31 |     39 |
| GSE163882 | RNA-seq      | 191 |                118 |      56 |          53 |     82 |
| GSE164458 | RNA-seq log2 | 479 |                243 |       0 |           0 |    479 |
| GSE16446  | GPL570       | 114 |                 98 |      32 |           0 |     82 |
| GSE192341 | RNA-seq      |  85 |                 61 |       0 |          35 |     50 |
| GSE20194  | GPL96        |  91 |                 66 |      57 |          20 |     14 |
| GSE20271  | GPL96        | 178 |                152 |      26 |          93 |     59 |
| GSE22093  | GPL96        |  90 |                 63 |      17 |          37 |     36 |
| GSE231629 | GPL570       | 109 |                 99 |       0 |         109 |      0 |
| GSE240671 | RNA-seq      |  83 |                 50 |      31 |          30 |     22 |
| GSE243375 | RNA-seq      | 129 |                 65 |     129 |           0 |      0 |
| GSE25066  | GPL96        | 465 |                372 |       0 |         295 |    170 |
| GSE280902 | RNA-seq      |  55 |                 28 |      18 |          25 |     12 |
| GSE32646  | GPL570       | 115 |                 88 |      34 |          55 |     26 |
| GSE34138  | GPL6884      | 177 |                119 |       0 |         120 |     57 |
| GSE341672 | RNA-seq      |  49 |                 15 |       0 |           0 |     49 |
| GSE37946  | GPL96        |  50 |                 23 |      50 |           0 |      0 |
| GSE41656  | GPL6884      |  59 |                 33 |      59 |           0 |      0 |
| GSE41998  | GPL571       | 253 |                184 |      24 |         104 |    125 |
| GSE42822  | GPL96        |  88 |                 51 |      34 |          30 |     24 |
| GSE4779   | GPL1352      | 102 |                 63 |      19 |          33 |     50 |
| GSE50948  | GPL570       | 156 |                103 |     114 |          26 |     16 |
| GSE66305  | GPL570       |  88 |                 61 |      88 |           0 |      0 |
| I-SPY2    | Agilent      | 987 |                668 |     245 |         379 |    363 |

## Treatment coding (included patients)

|         |   taxane |   anthracycline |   platinum |   immunotherapy |
|:--------|---------:|----------------:|-----------:|----------------:|
| yes     |     2923 |            3610 |        496 |             118 |
| no      |      796 |             199 |       3809 |            4187 |
| unknown |      586 |             496 |          0 |               0 |

HER2+ anti-HER2 therapy: dual 87, none 228, single 469, tdm1 181, unknown 110

Other agents: veliparib 307, trebananib 134, ixabepilone 132, ganitumab 106, MK-2206 94, ganetespib 93, olaparib 49, neratinib 49

## Clinical factors recorded (fraction of included patients)

| cohort    |   cT |   cN |   grade |   age |
|:----------|-----:|-----:|--------:|------:|
| GSE123845 | 0.95 | 0.95 |    0.73 |  1    |
| GSE163882 | 0    | 0    |    0    |  0    |
| GSE164458 | 0    | 0    |    0    |  0    |
| GSE16446  | 1    | 1    |    0.96 |  0    |
| GSE192341 | 0.85 | 0.85 |    0    |  0.85 |
| GSE20194  | 0.98 | 0.99 |    0.88 |  0.99 |
| GSE20271  | 0.99 | 0.99 |    0.83 |  1    |
| GSE22093  | 1    | 0.48 |    0.88 |  0.99 |
| GSE231629 | 0    | 1    |    0    |  0    |
| GSE240671 | 0.99 | 0.64 |    1    |  1    |
| GSE243375 | 0    | 0    |    0    |  0    |
| GSE25066  | 1    | 1    |    0.94 |  1    |
| GSE280902 | 0    | 0    |    0    |  0    |
| GSE32646  | 1    | 1    |    1    |  1    |
| GSE34138  | 0    | 0    |    0    |  0    |
| GSE341672 | 0    | 0    |    0    |  0    |
| GSE37946  | 0    | 0    |    0    |  1    |
| GSE41656  | 0    | 0    |    0    |  0    |
| GSE41998  | 1    | 0    |    0    |  1    |
| GSE42822  | 1    | 0.97 |    0.85 |  1    |
| GSE4779   | 0.97 | 0.97 |    0    |  0    |
| GSE50948  | 0    | 0    |    0.99 |  1    |
| GSE66305  | 0    | 0    |    0    |  0    |
| I-SPY2    | 0    | 0    |    0    |  0    |

## Exclusions

| cohort    |   DUPLICATE |   NO_EXPRESSION |   NO_OUTCOME |   NO_SUBTYPE |   QC_DEPTH |   QC_FAIL_AUTHOR |   QC_OUTLIER |   TOO_FEW_HER2 |   WRONG_TIMEPOINT |   WRONG_TREATMENT |
|:----------|------------:|----------------:|-------------:|-------------:|-----------:|-----------------:|-------------:|---------------:|------------------:|------------------:|
| GSE163882 |           0 |               4 |            0 |            0 |         18 |                0 |            9 |              0 |                 0 |                 0 |
| GSE16446  |           0 |               0 |            6 |            0 |          0 |                0 |            0 |              0 |                 0 |                 0 |
| GSE192341 |           0 |               0 |            2 |            0 |          0 |                0 |            0 |              0 |                 0 |                 0 |
| GSE20194  |         186 |               0 |            0 |            0 |          0 |                0 |            0 |              0 |                 0 |                 1 |
| GSE22093  |           7 |               0 |            6 |            0 |          0 |                0 |            0 |              0 |                 0 |                 0 |
| GSE23988  |          54 |               0 |            0 |            7 |          0 |                0 |            0 |              0 |                 0 |                 0 |
| GSE240671 |           0 |               0 |            0 |            0 |          0 |                0 |            0 |              0 |                27 |                 2 |
| GSE243375 |           0 |               0 |            1 |            0 |          0 |                0 |            0 |              0 |                 0 |                 0 |
| GSE25066  |           0 |               0 |           20 |           18 |          0 |                0 |            0 |              5 |                 0 |                 0 |
| GSE280902 |           0 |               2 |            0 |            0 |          0 |                0 |            0 |              0 |                 0 |                 0 |
| GSE34138  |           0 |               0 |            1 |            0 |          0 |                0 |            0 |              0 |                 0 |                 0 |
| GSE341672 |           0 |               0 |            0 |            0 |          0 |                5 |            0 |              0 |               106 |                 0 |
| GSE41656  |           0 |               0 |            1 |            0 |          0 |                0 |            0 |              0 |                 0 |                 0 |
| GSE42822  |           0 |               0 |            0 |            3 |          0 |                0 |            0 |              0 |                 0 |                 0 |

## Duplicate checks (rank correlation > 0.99)

- U133A cohorts as in P2 (GSE20194 187, GSE22093 7, GSE23988 54); GSE42822 and GSE37946: none.
- GSE231629: 0 duplicated in earlier same-platform cohorts
- GSE41656: 0 duplicated in earlier same-platform cohorts

## Curation notes

- I-SPY2: all arms. Neratinib replaces trastuzumab for HER2+ (coded single anti-HER2); T-DM1 + pertuzumab replaces paclitaxel (taxane = no).
- BrighTNess: arms A (veliparib + carboplatin), B (carboplatin), C (paclitaxel alone), all then AC.
- GSE41998: AC then paclitaxel or ixabepilone (ixabepilone coded taxane = no, other agent).
- GSE41656 (NKI, HER2+, paclitaxel-trastuzumab-carboplatin): pCR = complete response in breast and nodes; breast-only response with positive nodes counted as residual disease.
- GSE243375 (HER2+, T-DM1 + pertuzumab, no chemotherapy): the first pre-treatment core per patient.
- GSE123845 (Samsung): pre-treatment (T1) samples; `pcr_status` 1 = residual disease (checked against tumour size at surgery).
- GSE231629 (ER+, HER2-normal): pCR = RCB 0; regimen not reported.
- GSE4779 (FEC): HER2 from ERBB2 expression (two-component mixture, as GSE22093).
- GSE21974, GSE18728 (clinical response, not pathological), GSE21997 and GSE22226 (two-colour ratios: within-sample ranks would describe the ratio to the reference RNA, not the tumour) were not added.
