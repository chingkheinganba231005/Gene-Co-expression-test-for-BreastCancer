# P2.3 — development on the pooled cohorts (pre-declared 2026-12-03)

Declared after curating the development cohorts (`docs/reports/P2_cohorts.md`: 2,117 patients,
14 cohorts, 6 platforms) and before any feature–outcome association was computed on the new
cohorts. GSE25066, I-SPY2 and the 4 RNA-seq cohorts were analysed in O8–O10b, so results here
are **development evidence**; the confirmatory test is the locked cohorts (GSE164458, GSE41998).

## Data
- Included patients of `data/curation/p2_samples.tsv`; features from
  `data/processed/phase2/features.parquet` (single-sample singscores, frozen `all`-fold sets).
- **`hub_M5` is dropped** from every model: fewer than 50% of its genes are on U133A (GPL96),
  which carries 824 patients. Features: `prolif`, `immune`, `hub_M1–M4`, `hub_M6–M10`.

## Model form (all candidates)
- L2-penalised logistic regression (lbfgs); C ∈ 10^[−3, 2] (11 values).
- **Within-stratum learning:** features are centred within cohort × subtype, then scaled by the
  training SD; each cohort × subtype stratum has its own intercept (dummy scaled ×10, nearly
  unpenalised). Coefficients are therefore learned only from differences between patients of
  the same cohort and subtype — the comparison the metric makes — and cohort-level platform
  offsets or outcome-rate differences cannot leak into them.
- Treatment covariates (scaled ×10): `no_taxane` (anthracycline without taxane) and
  `her2_no_antiher2` (HER2+ without anti-HER2 therapy); unknown → 0.
- At deployment a patient's features are centred by a frozen platform × subtype reference
  (single-sample); this does not affect discrimination and is evaluated with calibration (below).

## Candidates (nested)
| | features | subtype-specific slopes |
|---|---|---|
| **C1** (= R1) | prolif, immune | no |
| **C2** (= R2) | + 9 hub scores | no |
| **C3** | prolif, immune | yes |
| **C4** | + 9 hub scores | yes |
Subtype-specific slopes = a shared slope plus a penalised deviation per subtype (feature ×
subtype indicator), so a TNBC-specific signal is learned with shrinkage toward the shared one.

## Validation
- **Leave-one-cohort-out (LOCO)** over the 14 cohorts. Inside each training set, C is tuned by
  inner LOCO maximising AUROC within cohort × subtype of the pooled inner predictions (ties →
  smaller C).
- Metric: **AUROC within cohort × subtype** (patient-weighted mean over strata with both
  classes) of the LOCO predictions.
- Paired bootstrap of Δ (2,000; resampling patients within cohort × subtype × class).

## Primary development test (the module hypothesis, re-tested with ~8× the data)
Δ = AUROC_ws(C2) − AUROC_ws(C1). Conditional permutation: the hub block permuted jointly within
cohort × subtype, full LOCO refit with tuning, B = 200; one-sided p. **Supported in development**
if Δ > 0, p < 0.05 and the bootstrap CI excludes 0 (same rule as O10).

## Secondary (estimates with bootstrap CIs)
1. C4 − C3 and C3 − C1 (subtype-specific slopes).
2. Within TNBC strata only: C2 − C1 and C4 − C3 (the O10a/O10b TNBC lead).
3. Per cohort and per subtype AUROC tables; per-platform results.
4. Sensitivity: without GSE34138 (different response definition); RNA-seq cohorts only as test
   folds (the deployment platform).
5. Calibration (O9 lessons): held-out cohorts predicted with the training subtype intercepts
   averaged across cohorts and platform × subtype feature centres; calibration intercept and slope
   per cohort; between-cohort SD τ of the intercept (DerSimonian–Laird) from 14 cohorts.

## Model chosen for the locked test (rule fixed now)
Start from C1. Move to a more complex nested candidate only if its LOCO Δ over the simpler one
has a bootstrap 95% CI entirely above 0: C1 → C2 (or C3) → C4. If both C2 and C3 qualify, take
the one with the larger Δ, then test C4 against it. The chosen form is refitted on all 14 cohorts
(with inner-LOCO tuning) and frozen. A protocol for the locked test is committed before
unlocking.

Outputs: `docs/reports/P2_development.md`, `data/curation/p2_*.tsv`.
