# O10 exploratory analysis E1 — inner tuning on the outer metric (pre-declared 2026-12-03)

**Status: exploratory.** E1 never replaces the primary O10 result, which is reported as
pre-declared (`docs/O10_benchmark_protocol.md`).

## Why
In the primary analysis the elastic net is tuned by **log-loss** of the pooled inner
out-of-fold predictions (O8 protocol). With GSE240671 held out, this picked the strongest
penalty in the grid and shrank R2/R3 to zero coefficients and R1 to the subtype dummy only,
so all 83 GSE240671 patients received one prediction per subtype and every GSE240671 stratum
scored AUROC = 0.5. Diagnosis: pooled inner log-loss is dominated by differences in
residual-disease rate between studies (even the best setting, 0.705, was worse than a constant
0.5, 0.693), so it rewards the flattest model. The outer metric, AUROC within
study × subtype, is insensitive to those rate differences.

Declared before any E1 number was computed, and before the GSE240671-excluded Δ of the
primary analysis was looked at (it has not been computed).

## The one change
Inner criterion = **AUROC within study × subtype** of the pooled inner out-of-fold predictions
(patient-weighted mean over inner strata with both classes), maximised. Ties (within 1e-9) →
smaller C, then smaller l1_ratio. Everything else is identical to O8/O10: features, folds,
grid (`l1_ratio` ∈ {0, 0.5, 1} × C ∈ 10^[−3, 2]), standardization, subtype scaling, outer LODO.

## Scope and outputs
- Rungs R1 and R2, elastic net.
- Δ = AUROC_ws(R2) − AUROC_ws(R1) with the O10 paired bootstrap (2,000; within
  study × subtype × class) and the O10 conditional permutation test (B = 500, hub block
  permuted within study × subtype, R2 refitted with the E1 criterion). p and CI are reported
  as descriptive; no confirmatory decision is drawn.
- Per fold: chosen hyperparameters and number of non-zero coefficients (did the collapse go away?).
- Because AUROC tuning ignores calibration, E1 also reports Brier and calibration
  intercept/slope (excl. GSE280902) next to the primary models' values.
- Per-stratum AUROC table.

## Known risks (stated in advance)
- Inner strata are small (3 inner studies per fold), so the AUROC-based choice is noisy and
  may select weak regularisation; expect worse calibration (O9 handles recalibration).
- E1 is one of several conceivable fixes; it was chosen because it aligns the inner and outer
  criteria and changes nothing else. Other fixes are not run.

Output: `docs/reports/O10_E1.md`, `data/curation/o10_e1_*.tsv`.
