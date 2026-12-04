# P3 — v2 locked test (pre-declared 2026-12-03, before any v2 locked file was downloaded)

The locked sets are fixed in `docs/P3_data_protocol.md` (and its amendment). They are evaluated
**once**, with the frozen Model A v2 (`frozen/model_A_v2/`), the frozen v2 panel model, the
frozen clinical-factor model K2 and the frozen Model A v1. Nothing is refitted, recalibrated or
re-chosen after unlocking.

## Step 1 — curation (label-blind)
- **GSE230881:** samples whose source is `Prospective.Validation…` only. Subtype from IHC
  (`ihc.subtype`), regimen wP-FEC ± trastuzumab, pCR = ypT0/N0. Clinical factors: cT, cN, grade;
  age is only given as ≤ 50 / > 50, coded 4.5 / 6.0 decades.
- **GSE130786:** baseline biopsies only. Expression = the tumour channel's processed signal
  (Agilent Feature Extraction `ProcessedSignal` of the channel annotated as the tumour), log2,
  probes collapsed to genes as for the other Agilent cohorts. Subtype HER2+; ER/PR from IHC;
  regimen docetaxel-carboplatin + trastuzumab, lapatinib or both (dual = both); pCR as given.
- **GSE109710 (TRYPHAENA, panel only):** NanoString counts; HER2+; FEC then docetaxel in two
  arms, docetaxel-carboplatin in the third; all with trastuzumab + pertuzumab (dual). Arm is
  used as a stratum if the annotation gives it, otherwise the cohort is one stratum. Scored with
  the frozen rank-based panel model over the codeset.
- Label-blind duplicate check against all development samples of the same platform (rank
  correlation > 0.99). Only class counts are printed before step 2.

## Step 2 — evaluation (once)
Strata: cohort × subtype (× arm where randomised). Metric: AUROC within strata.

**Primary (the target decision), HER2+ anti-HER2-treated patients of GSE230881 and GSE130786:**
1. AUROC within strata of Model A v2 > 0.5 (one-sided permutation p < 0.05 within strata), and
2. residual-disease rate in the top fifth (fifths within stratum) above the HER2+ average, with
   the bootstrap 95% CI of the difference above 0.
Both must hold for **success**.

**Secondary:**
- v2 − v1 AUROC in the same patients (bootstrap CI); all subtypes of GSE230881 for v2 and v1.
- v2 vs clinical factors (K2) on GSE230881: AUROC and the top-fifth rates.
- Panel: frozen panel model on TRYPHAENA, AUROC within arms > 0.5 and the top-fifth rate.
- What the app shows: the app percentile (fixed cut-offs ≤ 20th / ≥ 80th) and calibration
  (intercept, slope; observed rate inside the site interval).

Outputs: `docs/reports/P3_locked_test.md`, `data/curation/p3_locked_*.tsv`.
