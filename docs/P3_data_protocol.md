# P3 data: v2 development cohorts and the v2 locked test (declared 2026-12-03)

Declared after a GEO screen that read only sample annotations (`src/coexpr/phase3/screen.py`,
`data/curation/p3_geo_screen.tsv`) and before any expression value of a new cohort was read.

## Target decision (P3.2)
The project owner asked to push ahead without choosing, so the proposal from P3.1 is adopted
(the owner can change it before the v2 locked test is opened):
- **Primary:** HER2+ early breast cancer treated with chemotherapy plus anti-HER2 therapy:
  identify patients likely to have residual disease (top fifth of the score).
- **Secondary:** TNBC, both ends (likely pCR / likely residual disease).

## v2 locked test (never downloaded until the v2 final test)
| set | why | content (from annotations) |
|---|---|---|
| **GSE230881** — Prospective.Validation samples only (146) | all subtypes; cT, cN, grade recorded (clinical comparison possible); an Asian (Japanese) population | GPL570; wP-FEC ± trastuzumab; pCR = ypT0/N0. The Training and Validation samples (117) are left out: they are very likely the Osaka patients already in GSE32646. |
| **GSE130786** — baseline biopsies (110) | HER2+, two weeks of trastuzumab, lapatinib or both, then docetaxel-carboplatin with the same anti-HER2 drugs: the target decision | Agilent 4x44K two-colour; downloaded in P2 as part of the GSE130788 superseries but never parsed (excluded at the annotation step) |
| **GSE109710** — TRYPHAENA (173), *panel test only* | HER2+, chemotherapy + trastuzumab + pertuzumab, on a NanoString panel (790 genes): tests a panel version of the score (P3.3) | all 11 proliferation genes, 10 of 18 immune genes on the panel |

Before unlocking, a label-blind duplicate check (expression rank correlation > 0.99 against
every development sample) removes repeated patients. Nothing else is looked at.

> *Amendment (2026-12-03, before any download):* GSE66399 (CHER-LOB) was first listed as a
> locked set, but CHER-LOB is already in development as GSE66305. It is replaced by GSE130786,
> and GSE130788 (its superseries) moves out of the development list.

## v2 development data
Everything already analysed plus new cohorts. Each is curated with the P2 rules (pre-treatment
biopsy, pCR/RD, clinical subtype; duplicates removed; reasons logged).
| cohort | platform | content |
|---|---|---|
| 14 P2 development cohorts | 5 platforms | 2,117 patients (unchanged) |
| GSE164458 BrighTNess, GSE41998 | RNA-seq log2, GPL571 | opened in P2.5; now development (732) |
| I-SPY2 (GSE194040) all arms | Agilent | adds the 616 patients on arms outside the Model A rule (pembrolizumab, neratinib, veliparib-carboplatin, T-DM1-pertuzumab, trastuzumab-pertuzumab, MK-2206, ganitumab, ganetespib, AMG 386) |
| GSE163882 | RNA-seq (NCBI counts) | 222 pre-treatment, multi-centre |
| GSE22226 I-SPY1 | Agilent 44K | AC ± T (± trastuzumab) |
| GSE243375 | RNA-seq | HER2+, T-DM1 + pertuzumab; pre-treatment cores, one per patient |
| GSE123845 | RNA-seq | NAC, pCR recorded |
| GSE37946, GSE41656 | GPL96, GPL6884 | HER2+, trastuzumab-based chemotherapy |
| GSE21997, GSE231629, GSE21974, GSE18728, GSE4779, GSE42822 | various | smaller or older cohorts; GSE231629 uses RCB 0 as pCR |

GSE180962, GSE181574, GSE149322 and GSE32603 are subsets of I-SPY2 or I-SPY1 and are not added
again. NanoString sets other than TRYPHAENA, Xenium and on-treatment-only series are excluded.

## Treatment coding (new, used by v2)
Each patient gets: taxane (y/n), anthracycline (y/n), platinum (y/n), anti-HER2
(none / trastuzumab or lapatinib alone / dual: trastuzumab with pertuzumab or lapatinib /
T-DM1-based), immunotherapy (y/n), other investigational agent (named). Missing → unknown, never
imputed. In I-SPY2 and BrighTNess, treatment is randomised, which makes its effect estimable
apart from study.

Outputs: `data/curation/p3_samples.tsv`, `data/processed/phase3/`, `docs/reports/P3_cohorts.md`.
