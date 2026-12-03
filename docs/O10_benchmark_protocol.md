# O10 — benchmark protocol (pre-declared 2026-12-03, before any real-label metric is computed)

Scope of this protocol (O10a): the four training studies evaluated by leave-one-dataset-out
(LODO), plus the sensitivity analyses below. **Not in scope:** BrighTNess (locked until after the
freeze), R4 (needs O9), microarray external validation (O10b, its own protocol before it runs).

Inputs: O8 out-of-fold (OOF) predictions and fits, unchanged. y = 1 residual disease, 0 pCR.

## Primary analysis (the only confirmatory test)
- **Hypothesis:** R2 (R1 + module hub scores) discriminates residual disease better than R1
  (subtype + `prolif` + `immune`), elastic net, within study × subtype.
- **Metric:** AUROC_ws = patient-weighted mean of the AUROC within each study × subtype stratum
  that contains both classes (9 strata), on LODO OOF predictions. Its null value is 0.5
  (O8 leak check: 0.50). Within a stratum, subtype is constant and every prediction comes from
  the same fold model, so AUROC_ws measures only the non-subtype features.
- **Effect:** Δ = AUROC_ws(R2) − AUROC_ws(R1).
- **Tests (both required):**
  1. *Conditional permutation test.* The block of `hub_*` columns is permuted jointly across
     patients **within study × subtype** (same permutation applied in every fold), and the full
     nested R2 pipeline is refitted; Δ_perm = AUROC_ws(R2_perm) − AUROC_ws(R1). B = 500.
     One-sided p = (1 + #{Δ_perm ≥ Δ}) / (B + 1). Stated limitation: permutation also breaks the
     correlation of module scores with `prolif` / `immune`, so the null is "uninformative extra
     features", not "redundant extra features".
  2. *Paired bootstrap* of Δ (OOF predictions fixed), resampling patients within
     study × subtype × class, 2,000 replicates, 95% percentile CI.
- **Decision rule:** the hypothesis is **supported** if Δ > 0, permutation p < 0.05 **and** the
  bootstrap 95% CI excludes 0. Otherwise it is **not supported**. No other result is confirmatory.

## R0 — random gene sets (secondary)
For each fold, each module's hub set is replaced by a random gene set of the same size, the sets
drawn jointly without replacement from that fold's 5,000 network genes; singscores are computed
on the O4 representation and the R2 pipeline (elastic net) is refitted. 200 draws (seed 2026).
Reported: the distribution of AUROC_ws and the empirical percentile of the real R2. Purpose:
random signatures often predict breast-cancer outcome through proliferation/immune correlation.

## Secondary metrics (all rungs R1–R3 × {elastic net, XGBoost}; CIs only, no p-values)
- AUROC_ws (primary form); per-stratum AUROC table.
- Pooled within-subtype AUROC (the former primary metric), shown next to its O8 permutation
  null (≈ 0.39–0.40), and pooled AUROC (reference).
- AUPRC (pooled), Brier score, calibration intercept and slope (logistic recalibration of
  logit p). **Calibration and Brier exclude GSE280902** (balanced 29/29 case–control-like
  design), and are also shown per held-out study.
- Per held-out study: AUROC within subtype.
- Bootstrap: 2,000 replicates within study × subtype × class; 95% percentile CIs.

## Sensitivity analyses (exploratory; R1 vs R2, elastic net; AUROC_ws and Δ with bootstrap CI)
1. **Without GSE341672** (olaparib + durvalumab window study): (a) metrics recomputed without
   its strata; (b) models refitted without its patients in any training set (feature
   definitions unchanged — stated limitation: its samples still shaped the networks).
2. **TNBC only:** (a) metrics restricted to TNBC strata; (b) models refitted on TNBC patients only.
3. **+ GSE163882 (scaling ablation):** GSE163882 patients added to every fold's training set
   (as an extra inner study), evaluated on the same four held-out studies. Also: the deployment
   (`all`) models evaluated on GSE163882 as an extra external set (within-subtype AUROC).
   Interpret R3 with the O7 coherence offset in mind.
4. **Quarantined samples** (11, failed QC): predictions from the LODO model that held out their
   study; descriptive only (too few for AUROC): predicted probabilities and coherence vs the
   passing samples of the same study.

## Reporting
`docs/reports/O10_benchmark.md`; numbers in `data/curation/o10_*.tsv`. The primary result is
stated first, with the decision rule applied verbatim, whatever the outcome.
