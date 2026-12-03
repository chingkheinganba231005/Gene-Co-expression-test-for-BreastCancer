# O8 — model protocol (pre-declared 2026-12-03, before any model is fitted to labels)

Outcome: `y = 1` residual disease (resistance, no pCR / RCB-I–III), `y = 0` pCR (RCB-0).
Training data: the 272 included training patients (4 studies). Features: O7 per-fold definitions.

## Rungs (feature sets) — defined here, compared in O10
| Rung | Features |
|---|---|
| R1 | subtype (HER2+, HR+/HER2− dummies; TNBC reference) + `prolif` + `immune` |
| R2 | R1 + `hub_M<k>` for every module of the fold |
| R3 | R2 + `coh_M<k>` + k-TSP hub-pair features (k = 10) |

R0 (random gene sets) and R4 (Venn–Abers + abstention) are defined in O10 / O9.
No study or regimen term: neither is available to a single-sample online model.

## Cross-validation and leakage control
- **Outer:** leave-one-dataset-out (4 folds). Each fold uses its own O7 definition (modules,
  hubs, coherence references fitted without the held-out study). Out-of-fold predictions
  are pooled for O10.
- **Inner (tuning):** leave-one-study-out across the outer fold's training studies; the
  criterion is the log-loss of the pooled inner out-of-fold predictions. Every label-using step
  (standardization, k-TSP pair selection, the model) is refitted inside each inner split.
  Stated limitation: the fold's module definitions are not refitted inside inner splits
  (affects tuning only; the outer evaluation stays leak-free).
- **Deployment fit:** the same procedure on all 4 studies (`all` definition, inner LOSO over 4).
- **Leak check:** the whole pipeline is rerun with labels permuted within study × subtype
  (10 permutations); pooled out-of-fold AUROC must centre on 0.5.

## Preprocessing (frozen per training set)
- Continuous and pair features standardized with the training set's mean and SD.
- Subtype dummies are standardized and then multiplied by 10, which reduces their effective
  L1 penalty ≥ 10× and L2 penalty ≥ 100× (subtype is an adjustment covariate, ~unpenalized).

## k-TSP pair selection (training data only)
- Candidates: the fold's across-module hub pairs (O7). Feature: 1[r_i > r_j], 0.5 on a tie.
- Score: within each subtype with ≥ 5 patients in each class,
  Δ_s = P(r_i > r_j | y=1) − P(r_i > r_j | y=0); Δ = patient-weighted mean of Δ_s over those
  subtypes (within-subtype contrast, so pairs do not re-encode subtype).
- Greedy selection by |Δ| with no gene used twice; k = 10 (fixed, not tuned). Ties: lexicographic gene IDs.

## Models
- **Primary — elastic-net logistic regression** (scikit-learn `LogisticRegression`, `saga`,
  `penalty="elasticnet"`, `max_iter=50000`, `tol=1e-6`). Grid: `l1_ratio` ∈ {0, 0.5, 1} ×
  `C` ∈ 10^[−3, 2] (11 log-spaced values). Minimum inner log-loss; ties → smaller C.
  No class weights (probabilities are kept on the natural scale for O9).
- **Comparison — constrained XGBoost** (`binary:logistic`, `hist`, learning_rate 0.05,
  subsample 0.8, colsample_bytree 0.8, min_child_weight 5, reg_lambda 5, seed 2026).
  Grid: `max_depth` ∈ {1, 2} × `n_estimators` ∈ {50, 100, 200, 400}. Same inner criterion.

## Explanations
- Elastic net: exact additive contributions on the logit scale, `β_f × standardized x_f`
  (relative to the average training patient); logit = intercept + Σ contributions.
- XGBoost: TreeSHAP (`pred_contribs`), logit scale.
- Reported per patient and aggregated to groups: subtype, `prolif`, `immune`, and one group per
  module (hub score + coherence + half of each selected pair that touches the module).

## What O8 reports (no performance metrics)
Chosen hyperparameters per fold, number of non-zero coefficients, selected pairs, coefficient
sign agreement across folds for modules matched to the final network (O7 §6), convergence, and
the permutation leak check. Discrimination and calibration are computed **only in O10**, by its
own pre-declared protocol, so that no model choice here is made after seeing performance.
Predictions are also stored for GSE163882 and quarantined samples (deployment model) for O10's
sensitivity analyses. BrighTNess is not scored.

## Amendment 1 (2026-12-03) — leak-check metric
Made after the first leak-check run and **before any metric on real labels was computed**.
The declared check compared the *pooled* out-of-fold AUROC on permuted labels with 0.5. That
expectation was wrong: permuting within study × subtype deliberately preserves the
subtype–outcome association (HR+/HER2− is mostly residual disease) and the study-level outcome
rates, and subtype is a model input, so the pooled null AUROC exceeds 0.5 without any leak
(observed ≈ 0.55 for both models, with SD 0.006 for the elastic net — its predictions are
dominated by subtype, which no permutation changes). The check now reports three AUROCs on the
permuted labels:
- **within study × subtype** (patient-weighted mean over strata with both classes) — the
  leak test proper; expected 0.5;
- **within subtype**, pooled across studies — the form of the O10 primary metric; its distance
  from 0.5 measures how much study differences in outcome rate bias that metric, and is carried
  into the O10 protocol as its permutation null;
- pooled — for reference only.
Permutation predictions are stored (`permutation_predictions.tsv.gz`).

**Result (recorded after the rerun).** Within study × subtype: 0.50 (elastic net) and 0.49
(XGBoost) — no leak. Within subtype pooled across studies: 0.39 / 0.40, i.e. biased *below* 0.5
(the amendment text above originally guessed "above"; corrected). Mechanism: with no study term,
a held-out study with a high residual-disease rate is predicted by a model trained on studies
with a lower rate, so pooled out-of-fold predictions are anti-correlated with study outcome
rates (the known pooled leave-out bias). This bears directly on the O10 primary metric.
