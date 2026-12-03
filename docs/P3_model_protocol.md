# P3.4 / P3.5 — model v2 and network v2 (pre-declared 2026-12-03)

Declared after curating the v2 development set (`docs/reports/P3_cohorts.md`: 4,305 patients,
24 cohorts, 9 platforms) and before any new feature or network was related to outcome. Many of
these cohorts were analysed before, so everything here is **development evidence**; the
confirmatory test is the v2 locked sets (`docs/P3_data_protocol.md`).

Target decision (P3.2): HER2+ patients treated with chemotherapy and anti-HER2 therapy, top fifth
of the score = "likely residual disease". TNBC is secondary.

## Shared model form (as P2.3)
L2-penalised logistic regression; features centred within cohort × subtype and scaled; one
intercept per cohort × subtype (dummy ×10); treatment covariates ×10, unknown → 0; C tuned by
inner leave-one-cohort-out (LOCO) on AUROC within cohort × subtype. Outer LOCO over the 24
cohorts. Metric: AUROC within cohort × subtype (patient-weighted, strata with both classes);
paired bootstrap of differences (2,000, within cohort × subtype × class).

## Features (single-sample, frozen universe; RNA-seq via the counts representation, arrays via ranks)
| name | genes |
|---|---|
| `prolif`, `immune` | the v1 sets (unchanged) |
| `her2amp` | ERBB2, GRB7, STARD3, PGAP3, MIEN1 (17q12 amplicon) |
| `er` | ESR1, PGR, GATA3, FOXA1, XBP1, TFF1, CA12, NAT1, SLC39A6, MAPT |
| `M*` (V3 only) | hub scores of the stable network-v2 modules (below) |
A score is missing if under half its genes are present; no cohort is expected to be.

## Treatment covariates
`no_taxane`, `her2_no_antiher2` (as v1), plus `platinum`, `immunotherapy`, `her2_dual`
(trastuzumab with pertuzumab or lapatinib), `her2_tdm1`. They are learned only from variation
inside a cohort × subtype, which in practice means the randomised arms (I-SPY2, BrighTNess,
GSE41998, GSE20271, NOAH, CHER-LOB) and mixed-regimen cohorts.

## Candidates (nested, in this order)
| | adds | accepted if (bootstrap 95% CI) |
|---|---|---|
| **V0** | prolif, immune, no_taxane, her2_no_antiher2 (v1 form refitted on v2 data) | reference |
| **V1** | treatment block (platinum, immunotherapy, her2_dual, her2_tdm1) | Δ overall > 0 |
| **V2** | `her2amp` and `er`, slopes in HER2+ only | Δ within HER2+ strata > 0, and overall Δ ≥ −0.005 |
| **V3** | stable network-v2 hub scores (shared slopes) | Δ overall > 0 |
The chosen model is the last accepted step. It is refitted on all 24 cohorts and frozen as
Model A v2.

## Reported (secondary)
- Per subtype and per cohort AUROC; v1 frozen model (unchanged) scored on all 24 cohorts.
- Target decision: residual-disease rate in the top fifth within HER2+ strata (anti-HER2-treated)
  for v2 and for clinical factors alone (cohorts recording cT / cN / grade), as in P3.1.
- TNBC: both ends, as in P3.1.
- Calibration: held-out cohorts with averaged intercepts and platform × subtype centres;
  τ (DerSimonian–Laird) over 24 cohorts.

## Network v2 (P3.5; no outcome used)
- Sets: included patients of every cohort with ≥ 80 of them (20 cohorts).
- Representation: within-sample ranks over the genes measured on all 9 platforms; then each
  gene centred by its cohort × subtype mean (O5 amendment 1) and ranked across the cohort's
  samples (Pearson on ranks = Spearman).
- Genes: top 5,000 by the median across cohorts of the within-cohort variance.
- WGCNA as O5 (signed, per-set β, calibrated TOM, dynamic tree cut, deepSplit 2, min size 30,
  merge 0.25), except **consensus = 25th percentile across sets** (`consensusQuantile = 0.25`;
  the minimum used with 4 sets becomes too strict with 20), and consensus kME = 25th percentile.
- **Stability is a filter now, not just a report:** 20 resamples, each drawing cohorts with
  replacement and patients within each drawn cohort with replacement; a module is **kept only if
  its median best-match Jaccard ≥ 0.5**. Unstable modules are dropped from the model and the app.
- Annotation as O6 (hallmark enrichment + top hubs), with a plain description per module.

Outputs: `docs/reports/P3_model.md`, `docs/reports/P3_network.md`, `data/curation/p3_*.tsv`,
`frozen/model_A_v2/`.
