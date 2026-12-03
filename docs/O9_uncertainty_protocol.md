# O9 — uncertainty and abstention (pre-declared 2026-12-03)

Declared before any O9 quantity was computed. O9 builds the uncertainty layer that sits on top
of a model: a calibrated probability with an interval, and a rule that withholds a prediction
when the sample is outside what the model was trained on. It tests no hypothesis; it reports
how well each piece works, against targets fixed here.

## Base models
- Elastic net, rungs **R1** and **R2** (both reported; O9 draws no R1-vs-R2 comparison; the
  deployed rung is chosen at O12).
- Inner tuning criterion: **AUROC within study × subtype** (the E1 criterion). Reason: the
  log-loss-tuned models give constant predictions for GSE240671 (O10), so an interval or a
  calibrator on them would be degenerate. This choice is for O9 only; the O12 deployment
  criterion still needs its own amendment.
- Everything is nested in the same LODO folds as O8/O10. A held-out study never contributes
  to its own calibrator, gate threshold or model.

## 1. Venn–Abers probability intervals
- Inductive Venn–Abers predictor (IVAP). Calibration scores = the inner leave-one-study-out
  out-of-fold predictions of the fold's training patients at the chosen hyperparameters (already
  produced by the tuning step). For a test score s: isotonic regression on the calibration set
  plus (s, 0) gives p0, plus (s, 1) gives p1. Interval = [p0, p1]; point estimate
  p = p1 / (1 − p0 + p1).
- **GSE280902 is excluded from every calibration set** (balanced 29/29 design: its outcome rate
  is set by sampling, so it would bias absolute probabilities). It is still used for model
  fitting, as in O8.
- **Between-study shift.** O10 found calibration intercepts from −0.9 to +1.2 across studies,
  so a new site's outcome rate is not transportable. In each fold, each training study t
  (except GSE280902) gets a calibration-in-the-large intercept δ_t: a Venn–Abers calibrator is
  fitted on the other calibration studies and applied to t's inner scores, and δ_t is the
  intercept of a logistic model with the logit of that calibrator's output as offset. τ² is the
  DerSimonian–Laird between-study variance of the δ_t (0 if fewer than two). The
  **site-adjusted interval** is
  [expit(logit p0 − 1.96 τ), expit(logit p1 + 1.96 τ)].
  With two or three calibration studies per fold, τ is very imprecise; this is stated, not fixed.
- Transport-robust output (no evaluation needed): the patient's score percentile among the
  training patients of the same subtype, since ranking within subtype is the quantity O10
  validated.

## 2. Abstention gate (label-free)
- **Out-of-distribution score:** squared Mahalanobis distance in module-score space
  (`prolif`, `immune`, `hub_M1…M10`), after centering on the training subtype means, with a
  Ledoit–Wolf covariance from the fold's training samples. Threshold: the **95th percentile
  of inner leave-one-study-out distances** (each training study scored against mean and
  covariance from the other training studies), i.e. "more unusual than 95% of patients from
  an unseen but accepted study".
- **Coherence:** per-sample median of `coh_M1…M10`. Threshold: the **5th percentile** of the
  fold's training samples. (O7 showed coherence also drops with processing offsets, so this
  gate may withhold whole studies; that is reported.)
- **Gate:** withhold the prediction if either threshold is crossed (the primary rule). Each
  part is also reported alone. No outcome label is used to set any threshold.
- Existing QC (depth ≥ 1M universe counts, complexity, outlier) stays upstream of the gate.

## 3. Degradation simulation
Held-out patients of each LODO fold (each training patient once, with its own fold's
definition, model, calibrator and gate). GSE341672 expected counts are rounded first.
- **Depth:** binomial thinning of each sample to 10M, 5M, 2M, 1M, 500k, 250k and 100k counts on
  the universe (a level is skipped for samples already below it).
- **Length bias (fragmentation):** per-gene retention min(1, (L_median / L_g)^λ), λ ∈ {0.25,
  0.5, 1}, by binomial thinning; longer genes lose more reads.
- **Random dropout:** a random 5%, 10%, 20% or 40% of universe genes set to 0 counts.
- **FFPE-like combination:** 2M counts + λ = 0.5 + 10% dropout.
- 3 random replicates per level; seed 2026.
- Per level: median and 90th percentile of |Δp| (Venn–Abers p vs the undegraded sample) and of
  |Δ logit|; AUROC within study × subtype; withheld fraction (each gate part and combined);
  |Δp| among withheld vs accepted samples.
- **Derived depth rule:** the lowest tested depth at which the 90th percentile of |Δp| ≤ 0.05
  in both rungs becomes the proposed online minimum depth (frozen at O12).

## 4. Real FFPE and external check
- GSE163882 (external FFPE, other pipeline; scored by the `all` fold) and the quarantined
  low-depth samples (scored by the LODO fold that held out their study).
- FFPE (GSE240671, GSE280902, GSE163882) vs fresh-frozen (GSE192341, GSE341672): withheld
  fraction, OOD distance, coherence, interval width, calibration. Preservation and study are
  confounded; descriptive only.
- DV200 is not available in any cohort. Online rule (documented, not evaluated): if a DV200 is
  supplied and is < 30%, the report states that the sample is outside the tested range.

## Evaluation
All on LODO held-out patients unless stated; calibration metrics exclude GSE280902.
- Calibration of raw vs Venn–Abers p: Brier, log-loss, calibration intercept and slope, per
  study and pooled; AUROC within study × subtype (isotonic ties can change it slightly).
  Bootstrap CIs (2,000; within study × subtype × class).
- Interval width p1 − p0 (median, 90th percentile) per study.
- Observed residual-disease rate per study vs mean [p0, p1] and mean site-adjusted interval.
- Withheld fraction per held-out study, GSE163882, quarantined samples, FFPE vs fresh-frozen.
- Risk–coverage: AUROC within study × subtype and Brier among accepted samples as coverage
  falls from 100% to 50%, ordering by OOD score, by coherence, by interval width, and the
  expectation under random withholding.

## Targets (pass / fail reported, no claim beyond them)
- **T1** Pooled Venn–Abers p: 95% CI of the calibration slope includes 1 and that of the
  intercept includes 0.
- **T2** The mean site-adjusted interval contains the observed residual-disease rate in at
  least 3 of the 4 evaluable sets (GSE192341, GSE240671, GSE341672 held out; GSE163882).
- **T3** The combined gate withholds ≤ 15% of included held-out patients, and a larger
  fraction of the quarantined samples than of included held-out patients.
- **T4** Under the FFPE-like combination, the gate withholds more often among the samples
  whose prediction moved most (|Δp| above its 90th percentile) than among the rest.

## Outputs
`docs/reports/O9_uncertainty.md`, `data/curation/o9_*.tsv`, and deployment artifacts for R1 and
R2 (`all` fold: Venn–Abers calibration set, τ, gate references and thresholds) in
`data/processed/models/o9/`. BrighTNess stays locked.
