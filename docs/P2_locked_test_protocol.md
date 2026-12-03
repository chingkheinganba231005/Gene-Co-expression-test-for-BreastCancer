# P2.5 — one-time locked test of the frozen Model A v1 (pre-declared 2026-12-03)

Committed after the model was frozen (`frozen/model_A_v1/C1.json`, model card
`docs/model_card_A_v1.md`) and **before either locked cohort was opened for analysis**. Run once.
Nothing is refitted, recalibrated or re-tuned on these cohorts.

## Locked cohorts
| cohort | data | analysed set | strata |
|---|---|---|---|
| **GSE164458** (BrighTNess) | RNA-seq, log2 normalised abundance, gene symbols | 479 TNBC patients curated in O2 (`samples_A.tsv`, `role = external_test`, `include`) | planned arm: **C** = paclitaxel → AC (regimen-matched), **B** = + carboplatin, **A** = + carboplatin + veliparib |
| **GSE41998** (Horak 2013) | Affymetrix U133A 2.0 (GPL571), series matrix | pre-treatment samples with pCR/RD and known subtype | subtype × arm (AC → paclitaxel / AC → ixabepilone) |

Curation (step 1, label-free except counting classes): BrighTNess as in O2; arm from
`planned_arm_code`. GSE41998: label from its pCR field (pCR → 0, residual disease → 1); subtype
from its ER / PR / HER2 fields (HR+ = ER+ or PR+); arm from its treatment field; exclusions for
missing label or subtype; same-platform duplicate check against the U133A development cohorts
(rank correlation > 0.99). Field names are matched by name; the chosen fields and their value
sets are written to the report before step 2 runs.

## Scoring (frozen, single-sample)
- BrighTNess: `rnaseq_log2` input (2^x; each sample's minimum = unexpressed), symbols mapped to
  Ensembl (ambiguous dropped, duplicates averaged), platform centre "RNA-seq".
- GSE41998: `microarray_log2` input; probes → Ensembl via GPL571 Entrez IDs (multi-gene probes
  dropped, mean per gene); platform centre GPL96 (same probe design).
- Treatment covariates: `no_taxane` = 0 for all (ixabepilone treated as the taxane-class step);
  `her2_no_antiher2` = 1 for HER2+ patients without anti-HER2 therapy if recorded, else 0.

## Primary analysis
- **Discrimination of the frozen C1:** AUROC within strata, patient-weighted over strata with
  both classes, per cohort and **pooled over both cohorts**.
- **Success criterion:** the pooled AUROC's bootstrap 95% CI (2,000; patients resampled within
  cohort × stratum × class) lies entirely above 0.5. One-sided permutation p (labels permuted
  within strata, 2,000) reported alongside.
- Development expectation, stated in advance: ≈ 0.68 overall, ≈ 0.61 within TNBC (so ≈ 0.6 in
  BrighTNess).
- BrighTNess is reported **arm C first** (regimen-matched), then arms B and A (treatment shift).

## Secondary analyses (estimates with bootstrap CIs; no confirmatory claims)
1. **Module hypothesis, third independent test:** frozen C2 − frozen C1 (AUROC within strata),
   per cohort and pooled; within TNBC (BrighTNess + GSE41998 TNBC).
2. **Calibration** of the frozen probability: observed residual-disease rate vs mean predicted,
   calibration intercept and slope, per cohort and per BrighTNess arm; whether the observed rate
   lies inside the mean site interval (±1.96 τ, τ = 0.77).
3. Per-stratum AUROC tables; the percentile output's distribution by outcome.

## Reporting
Every number above is reported whatever its direction. Outputs: `docs/reports/P2_locked_test.md`,
`data/curation/p2_locked_*.tsv`. After this run the locked cohorts become development data for
any future model version, which would then need new untouched test data.

## Curation amendment (2026-12-03, after step 1, before step 2)
Step 1 showed GSE41998 field values the name-matching did not anticipate. Fixed on field semantics
only; no score or score–outcome relationship had been computed or looked at.
- **A1.** `pcr` takes Yes / No / "0" / missing. "0" (20 patients; also "0" in `pcrrcb1`) is not an
  outcome and is treated as missing (excluded), not as residual disease.
- **A2.** `treatment arm` = "none" (14; never randomised to the second phase) is outside the declared
  arms and excluded.
- **A3.** Anti-HER2 therapy is not recorded in GEO, so `her2_no_antiher2` = 0 as the protocol states
  (the first script version set 1 for HER2+). AUROC within strata is unaffected; only calibration is.
- BrighTNess: no change (479 patients; arms A 236, B 121, C 122). Label field `pcr` (not `pcrrcb1`).
