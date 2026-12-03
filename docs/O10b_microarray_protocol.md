# O10b — microarray external validation (pre-declared 2026-12-03)

Declared after loading the data and inspecting only label-free properties (platforms, gene
coverage, subtype/arm/source composition, class counts) and **before any feature–outcome
association was computed**. Question: do the consensus-module hub scores add discrimination of
residual disease beyond subtype + proliferation + immune (R2 vs R1) in two large, independent,
microarray cohorts? (O10a on RNA-seq: not supported, but with limited power.)

## Cohorts
| cohort | platform / processing | analysed set |
|---|---|---|
| GSE25066 (Hatzis 2011) | Affymetrix U133A (GPL96), MAS5 as deposited | HER2− patients with pCR/RD and known subtype; taxane → anthracycline. Strata: source (MDACC, I-SPY1, LBJ/IN/GEI, USO) × subtype |
| GSE194040 (I-SPY2) | Agilent 44K (two platforms), gene level, ComBat-adjusted by the authors | **Primary set:** arms meeting the Model A treatment rule (taxane/anthracycline ± platinum ± anti-HER2): Paclitaxel, Paclitaxel + Trastuzumab, Paclitaxel + Pertuzumab + Trastuzumab, T-DM1 + Pertuzumab, and Paclitaxel + Neratinib for HER2+ patients only (n = 371). Strata: arm × subtype |

Exclusions: missing pCR/RD, unknown subtype, HER2+ in GSE25066 (n = 6). I-SPY2 patient 629606 was
profiled on both platforms: the GPL20078 profile is kept. "Paclitaxel + AMG-386" is the same arm
as "Paclitaxel + AMG 386". BrighTNess remains locked.

Stated limitations: I-SPY2 expression was batch-adjusted across the cohort (not single-sample);
GSE25066 includes I-SPY1 patients (a different trial from I-SPY2, no patient overlap).

## Features (single-sample, frozen definitions from the `all` fold — nothing refitted)
- Gene level: probes / rows mapped to the same Ensembl 116 gene (O3 mapper; GPL96 via Entrez
  Gene ID, multi-gene probes dropped; I-SPY2 via symbols) are averaged on the log2 scale within
  each sample.
- Representation: within-sample ranks over the genes present in that sample that belong to the
  fixed universe (no length normalisation: not applicable to hybridisation intensities).
  Missing values are excluded from that sample's ranking.
- `prolif`, `immune`, `hub_M1…M10`: singscore of the frozen gene sets restricted to the genes
  present. A set is scored only if ≥ 50% of its genes are present; otherwise the feature is
  dropped for that cohort (GSE25066: M5 has 8/19 hubs present → dropped).
- No coherence or hub-pair features (R3): their frozen references are on the RNA-seq rank scale
  and O7 showed platform/pipeline offsets invalidate coherence.

## Primary analysis
- Within each cohort, models are refitted by **repeated stratified 5-fold cross-validation**
  (5 repeats; folds stratified by stratum × outcome; seed 2026).
- Model: L2-penalised logistic regression (lbfgs) — the form chosen in every fold under E1;
  C ∈ 10^[−3, 2] (11 values) tuned by inner stratified 5-fold CV maximising AUROC within strata
  (the E1 criterion), ties → smaller C. Features standardised on the training folds.
- R1 = subtype dummies + stratum covariates (GSE25066: source dummies; I-SPY2: arm dummies) +
  `prolif` + `immune`. Subtype and stratum dummies are scaled ×10 (≈ unpenalised).
  R2 = R1 + the cohort's available `hub_M*` scores.
- Metric: AUROC within strata (patient-weighted mean over strata with both classes) of the
  out-of-fold predictions, averaged over repeats. Cohort Δ = AUROC_ws(R2) − AUROC_ws(R1).
- **Combined effect:** Δ_comb = patient-weighted mean of the two cohort Δs.
- **Tests (both required):** (1) conditional permutation — the `hub_*` block permuted jointly
  within strata in each cohort, full CV refit, B = 200, Δ_comb recomputed with the same
  permutation index in both cohorts; one-sided p = (1 + #{Δ_perm ≥ Δ_comb}) / (B + 1);
  (2) bootstrap 95% CI of Δ_comb from the repeat-averaged OOF predictions, resampling patients
  within cohort × stratum × outcome (2,000).
- **Decision rule:** the hypothesis is **supported in O10b** if Δ_comb > 0, permutation p < 0.05
  and the bootstrap CI excludes 0. Per-cohort results are reported but not tested separately.

## Secondary (estimates with bootstrap CIs; no tests)
1. I-SPY2 all arms (n ≈ 987; arm × subtype strata; arm dummies as covariates).
2. TNBC only (both cohorts) — the O10a exploratory lead.
3. Frozen transfer: the O8 deployment elastic-net models (R1, R2) applied to the microarray
   features after z-scoring each feature within the cohort (a cohort-level bridge between
   platforms; dropped features set to 0); AUROC within strata.
4. Per-stratum AUROC tables.

Outputs: `docs/reports/O10b_microarray.md`, `data/curation/o10b_*.tsv`.
