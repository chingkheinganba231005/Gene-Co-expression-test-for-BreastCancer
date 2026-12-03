# Model A v1 — frozen "withheld" gate for the app (pre-declared 2026-12-03)

Written before the gate was fitted. The gate decides whether the app shows a score or withholds
it with a reason. It never changes a score, and no reported AUROC is recomputed with it. Design
carried over from O9 (`docs/O9_uncertainty_protocol.md`, T3 passed: the O9 gate withheld 91% of
QC-failed samples vs 11% of included ones), refitted for the frozen v1 on all development data.

## Data
All 2,849 development patients since P2.5 (Phase 2 included patients + BrighTNess + GSE41998),
features computed by the frozen single-sample scorer from each patient's own expression.

## Rules (a sample is withheld if any rule fires; the first reason is shown)
- **G1 Input.** (a) fewer than 50% of the genes of any scored gene set present (scorer error);
  (b) RNA-seq input: fewer expressed universe genes (value > 0) than the 1st percentile of
  development RNA-seq samples on the counts path.
- **G2 Unlike training (OOD).** Squared Mahalanobis distance of the 11 frozen C2 features
  (proliferation, immune, 9 module hub scores), centred by platform × subtype (centres from all
  development patients; GPL571 → GPL96; a platform × subtype without development patients uses
  the subtype centre), with a Ledoit–Wolf precision fitted on the centred features. Threshold:
  the 95th percentile of leave-one-cohort-out distances (the left-out cohort removed from the
  centres and the precision; its platform × subtype falls back to the subtype centre if no other
  cohort has it).
- **G3 Structure lost (coherence).** Median over the 10 modules of the O7 coherence score
  (frozen `all`-fold definitions; genes absent on a platform are dropped and the weights kept for
  the genes present) below the 5th percentile of development patients **on the same platform**.

## Reported (descriptive)
Withheld rate by cohort, platform and rule; whether withheld patients differ in outcome rate
(no claim). Outputs: `frozen/model_A_v1/gate.json`, `docs/reports/A_v1_gate.md`,
`data/curation/a_v1_gate.tsv`.
