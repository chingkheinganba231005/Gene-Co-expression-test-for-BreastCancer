# Model B — development (relapse after standard treatment)

Protocol: `docs/MB_protocol.md` and Amendment 1, declared before any relapse data was downloaded. Development only; METABRIC stays locked.

## Data

- **SCAN-B** (GSE202203): RNA-seq of the surgical specimen; endpoint = relapse-free interval as given in the series. Subtype from the series' clinical groups (ER/HER2). Adjuvant chemotherapy and endocrine therapy recorded; anti-HER2 not recorded (constant within HER2+ strata in Swedish practice, so it does not enter the stratified model). No neoadjuvant flag is given in the series.
- **TCGA-BRCA** (GDC STAR counts, one primary tumour per patient): endpoint = progression-free interval (TCGA-CDR, Liu et al. 2018). Subtype from IHC/FISH. Treatment from the drug table (known to be incomplete; patients without a record and without an explicit 'no adjuvant therapy' are unknown → 0 after centring). Grade is not recorded (Amendment 1).
- Follow-up censored at 10 years. Exclusions: neoadjuvant therapy, M1, male, subtype or endpoint unknown, no follow-up.

| cohort   | subtype   |   patients |   events |
|:---------|:----------|-----------:|---------:|
| SCANB    | HER2+     |        387 |       28 |
| SCANB    | HR+/HER2- |       2204 |       84 |
| SCANB    | TNBC      |        302 |       43 |
| TCGA     | HER2+     |        180 |       18 |
| TCGA     | HR+/HER2- |        568 |       47 |
| TCGA     | TNBC      |        155 |       26 |

| cohort   |   median follow-up of event-free (years) | event-free followed ≥ 5 years   |
|:---------|-----------------------------------------:|:--------------------------------|
| SCANB    |                                     2.12 | 42%                             |
| TCGA     |                                     2.08 | 21%                             |

| cohort   | reason                       |   excluded |
|:---------|:-----------------------------|-----------:|
| SCANB    | endpoint missing             |        146 |
| SCANB    | subtype unknown              |        168 |
| TCGA     | endpoint missing             |          1 |
| TCGA     | male                         |         11 |
| TCGA     | metastatic at diagnosis (M1) |         21 |
| TCGA     | neoadjuvant therapy          |         13 |
| TCGA     | no follow-up                 |         10 |
| TCGA     | subtype unknown              |        135 |

The 5-year time-dependent AUC is **not estimable** by the Amendment 1 rule (fewer than half of event-free patients followed for 5 years in either cohort).

## Harrell's C within subtype (test cohort)

| train   | test   | model   |   lambda |     C |   C HER2+ |   C HR+/HER2- |   C TNBC |
|:--------|:-------|:--------|---------:|------:|----------:|--------------:|---------:|
| SCANB   | TCGA   | B0      |     0.03 | 0.636 |     0.588 |         0.631 |    0.711 |
| SCANB   | TCGA   | B1      |     0.1  | 0.652 |     0.609 |         0.674 |    0.622 |
| SCANB   | TCGA   | B2      |     0.3  | 0.635 |     0.611 |         0.657 |    0.584 |
| TCGA    | SCANB  | B0      |     0.03 | 0.626 |     0.668 |         0.61  |    0.695 |
| TCGA    | SCANB  | B1      |     0.3  | 0.618 |     0.698 |         0.592 |    0.707 |
| TCGA    | SCANB  | B2      |     0.1  | 0.608 |     0.692 |         0.579 |    0.707 |

## Decision rule (B4)

- B1 − B0 (CI must be above 0 in both directions): train SCANB → test TCGA: +0.017 [-0.023, +0.057]; train TCGA → test SCANB: -0.008 [-0.031, +0.016] → **not accepted**
- B2 − B1: train SCANB → test TCGA: -0.017 [-0.034, -0.001]; train TCGA → test SCANB: -0.010 [-0.020, -0.001] → **not accepted**
- **Chosen: B0 (no expression model accepted).**

## What this means

Gene-expression signatures (proliferation, immune, ER, HER2 amplicon) did not add to stage, nodes, grade, age and treatment in a way that replicated across the two cohorts. The point estimates disagree in sign (SCAN-B-trained model gains on TCGA; TCGA-trained model loses on SCAN-B), and both intervals cover zero. Short follow-up (median about 2 years among event-free patients) and few events (TCGA 91) limit power: the intervals are about ±0.03 to ±0.04 wide, so a true gain of the size reported for commercial signatures (about +0.02 to +0.03 over clinical factors) cannot be ruled in or out here.

By the protocol, no expression model goes to the locked test; **METABRIC is not opened**. Model B stays a development result until a cohort with longer follow-up is available (METABRIC itself is that cohort, so it is kept locked for a future, better-powered candidate rather than spent now).

## Network modules (B2)

Adding the stable network-v2 modules (immune M1, cell cycle M3, interferon M8) made the model worse in both directions (intervals below zero): extra, largely redundant inputs cost more in estimation noise than they add in signal with this many events. Modules are not used in Model B.

