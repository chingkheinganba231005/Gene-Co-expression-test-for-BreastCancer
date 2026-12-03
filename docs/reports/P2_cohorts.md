# P2.1 — development cohorts

Built by `python -m coexpr.phase2.cohorts`. Locked and never read: GSE164458 (BrighTNess), GSE41998.
Features are single-sample singscores on the frozen `all`-fold gene sets (≥ 50% of a set's genes present, otherwise missing).

**Included: 2117 patients in 14 cohorts** (1526 residual disease).

| cohort    | platform   |   n |   residual_disease |   HER2+ |   HR+/HER2- |   TNBC |
|:----------|:-----------|----:|-------------------:|--------:|------------:|-------:|
| GSE16446  | GPL570     | 114 |                 98 |      32 |           0 |     82 |
| GSE192341 | RNA-seq    |  85 |                 61 |       0 |          35 |     50 |
| GSE20194  | GPL96      |  91 |                 66 |      57 |          20 |     14 |
| GSE20271  | GPL96      | 178 |                152 |      26 |          93 |     59 |
| GSE22093  | GPL96      |  90 |                 63 |      17 |          37 |     36 |
| GSE240671 | RNA-seq    |  83 |                 50 |      31 |          30 |     22 |
| GSE25066  | GPL96      | 465 |                372 |       0 |         295 |    170 |
| GSE280902 | RNA-seq    |  55 |                 28 |      18 |          25 |     12 |
| GSE32646  | GPL570     | 115 |                 88 |      34 |          55 |     26 |
| GSE34138  | GPL6884    | 177 |                119 |       0 |         120 |     57 |
| GSE341672 | RNA-seq    |  49 |                 15 |       0 |           0 |     49 |
| GSE50948  | GPL570     | 156 |                103 |     114 |          26 |     16 |
| GSE66305  | GPL570     |  88 |                 61 |      88 |           0 |      0 |
| I-SPY2    | Agilent    | 371 |                250 |     192 |          94 |     85 |

## Exclusions

| cohort    |   DUPLICATE |   NO_OUTCOME |   NO_RAW (no matching count column) |   NO_SUBTYPE |   QC_FAIL_AUTHOR |   TOO_FEW_HER2 |   WRONG_TIMEPOINT |   WRONG_TREATMENT |
|:----------|------------:|-------------:|------------------------------------:|-------------:|-----------------:|---------------:|------------------:|------------------:|
| GSE16446  |           0 |            6 |                                   0 |            0 |                0 |              0 |                 0 |                 0 |
| GSE192341 |           0 |            2 |                                   0 |            0 |                0 |              0 |                 0 |                 0 |
| GSE20194  |         186 |            0 |                                   0 |            0 |                0 |              0 |                 0 |                 1 |
| GSE22093  |           7 |            6 |                                   0 |            0 |                0 |              0 |                 0 |                 0 |
| GSE23988  |          54 |            0 |                                   0 |            7 |                0 |              0 |                 0 |                 0 |
| GSE240671 |           0 |            0 |                                   0 |            0 |                0 |              0 |                27 |                 2 |
| GSE25066  |           0 |           20 |                                   0 |           18 |                0 |              5 |                 0 |                 0 |
| GSE280902 |           0 |            0 |                                   2 |            0 |                0 |              0 |                 0 |                 0 |
| GSE34138  |           0 |            1 |                                   0 |            0 |                0 |              0 |                 0 |                 0 |
| GSE341672 |           0 |            0 |                                   0 |            0 |                5 |              0 |               106 |                 0 |
| I-SPY2    |           0 |            0 |                                   0 |            0 |                0 |              0 |                 0 |               616 |

## Same-platform duplicates (U133A, rank correlation > 0.99)

- GSE20194: 187 samples duplicated in an earlier series
- GSE22093: 7 samples duplicated in an earlier series
- GSE23988: 54 samples duplicated in an earlier series

## Feature gene coverage

| cohort   | platform   | prolif   | immune   | hub_M1   | hub_M2   | hub_M3   | hub_M4   | hub_M5   | hub_M6   | hub_M7   | hub_M8   | hub_M9   | hub_M10   |
|:---------|:-----------|:---------|:---------|:---------|:---------|:---------|:---------|:---------|:---------|:---------|:---------|:---------|:----------|
| GSE25066 | GPL96      | 10/11    | 15/18    | 19/25    | 22/25    | 23/25    | 8/13     | 8/19     | 21/25    | 19/25    | 13/19    | 18/25    | 17/21     |
| I-SPY2   | Agilent    | 11/11    | 18/18    | 24/25    | 25/25    | 25/25    | 13/13    | 18/19    | 25/25    | 25/25    | 19/19    | 25/25    | 20/21     |
| GSE16446 | GPL570     | 11/11    | 18/18    | 25/25    | 25/25    | 25/25    | 13/13    | 18/19    | 25/25    | 25/25    | 17/19    | 25/25    | 19/21     |
| GSE20194 | GPL96      | 10/11    | 15/18    | 19/25    | 22/25    | 23/25    | 8/13     | 8/19     | 21/25    | 19/25    | 13/19    | 18/25    | 17/21     |
| GSE20271 | GPL96      | 10/11    | 15/18    | 19/25    | 22/25    | 23/25    | 8/13     | 8/19     | 21/25    | 19/25    | 13/19    | 18/25    | 17/21     |
| GSE22093 | GPL96      | 10/11    | 15/18    | 19/25    | 22/25    | 23/25    | 8/13     | 8/19     | 21/25    | 19/25    | 13/19    | 18/25    | 17/21     |
| GSE23988 | GPL96      | 10/11    | 15/18    | 19/25    | 22/25    | 23/25    | 8/13     | 8/19     | 21/25    | 19/25    | 13/19    | 18/25    | 17/21     |
| GSE32646 | GPL570     | 11/11    | 18/18    | 25/25    | 25/25    | 25/25    | 13/13    | 18/19    | 25/25    | 25/25    | 17/19    | 25/25    | 19/21     |
| GSE34138 | GPL6884    | 11/11    | 17/18    | 24/25    | 25/25    | 25/25    | 11/13    | 17/19    | 20/25    | 25/25    | 16/19    | 23/25    | 20/21     |
| GSE50948 | GPL570     | 11/11    | 18/18    | 25/25    | 25/25    | 25/25    | 13/13    | 18/19    | 25/25    | 25/25    | 17/19    | 25/25    | 19/21     |
| GSE66305 | GPL570     | 11/11    | 18/18    | 25/25    | 25/25    | 25/25    | 13/13    | 18/19    | 25/25    | 25/25    | 17/19    | 25/25    | 19/21     |

## Curation notes

- GSE16446 (TOP): ER-negative by eligibility; HER2 by FISH, else the authors' ERBB2 expression call.
- GSE22093: HER2 not reported → ERBB2 expression call (2-component mixture); PR not reported.
- GSE34138: label = breast response (pCR or near-pCR in the breast vs partial/no response): a different definition from ypT0/is ypN0.
- GSE20194: trastuzumab use parsed from the treatment code / comments.
- I-SPY2: arms meeting the Model A treatment rule only (as in O10b).
- GSE25066: HER2+ (n = 6) excluded, as in O10b.
