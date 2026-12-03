# P3.1 — which clinical decision could the score support? (pre-declared 2026-12-03)

First step of the clinical path (ROADMAP, Phase 3). Declared before any of the tables below
were computed. An AUROC says how well the score ranks patients on average; a clinical test has
to change one decision. This analysis asks, for each subtype, whether the frozen model (C1,
Model A v1) picks out a group of patients whose outcome is different enough from the subtype
average to matter, and whether it does that better than the clinical factors doctors already
have (T stage, node status, grade, age).

No model is fitted or changed here. Inputs are existing out-of-fold or frozen predictions.

## Candidate decisions
| | group | what it could support | reported |
|---|---|---|---|
| **D1** | lowest 20% of the score | "likely complete response": candidates for de-escalation trials, or reassurance | pCR rate in the group vs the subtype average |
| **D2** | highest 20% of the score | "likely residual disease": candidates for escalation (added platinum / immunotherapy) or trials of new drugs | residual-disease rate in the group vs the subtype average |

Also reported: outcome rate in each fifth of the score (quintiles), per subtype.

## How groups are formed
- **Development (primary):** leave-one-cohort-out predictions of C1 on 2,117 patients in 14
  cohorts (`data/curation/p2_loco_predictions.tsv`). Fifths are formed by rank **within cohort ×
  subtype**, the same strata as the AUROC metric. This assumes the score's position is known
  relative to similar patients at the same hospital; it measures discrimination, not
  calibration.
- **Versus clinical factors:** the same groups from C1, K2 (clinical only: T, N, grade, age plus
  subtype and treatment) and K3 (both) on the 8 cohorts that record clinical factors
  (1,221 patients, `data/curation/p2_clinical_predictions.tsv`).
- **Locked cohorts (descriptive):** BrighTNess and GSE41998 were opened once in P2.5 and are now
  known data, so these numbers are descriptive, not a test. Two versions: (a) fifths within the
  locked-test strata; (b) what the app actually shows — its percentile among same-subtype
  training patients, with fixed cut-offs ≤ 20th and ≥ 80th percentile. Version (b) includes
  the platform and hospital shift a real user would meet.

## Statistics
Rates with 95% CIs from a bootstrap of patients within stratum (2,000 resamples). Differences
between models (C1 − K2, K3 − K2) at the same 20% group size are paired over the same bootstrap
resamples.

## What counts as promising (fixed now)
A decision group is called **promising** for a subtype if its outcome rate differs from that
subtype's average by **at least 15 percentage points** and the 95% CI of the difference
excludes 0. It is called an **advantage over clinical factors** if the C1 − K2 difference in
that group's rate has a 95% CI that excludes 0 in the useful direction.

Promising here only means worth pursuing in a prospective study. A decision for one patient
needs far more (ROADMAP, Phase 3).

Outputs: `docs/reports/P3_decision.md`, `data/curation/p3_decision*.tsv`,
`src/coexpr/phase3/decision.py`.
