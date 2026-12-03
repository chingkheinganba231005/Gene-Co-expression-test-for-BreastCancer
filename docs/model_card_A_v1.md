# Model card — Model A v1 (frozen)

> Research use only. Not a medical device; not for diagnosis or treatment decisions.

## Intended use

Estimate, from the gene expression of a **pre-treatment breast tumour biopsy**, the chance of **residual disease** (vs pathologic complete response) after neoadjuvant anthracycline- and/or taxane-based chemotherapy (± platinum, ± anti-HER2), for research.

## Inputs

- Gene-level expression of one sample: RNA-seq counts, RNA-seq log2 abundance, or microarray log2 intensities (Ensembl IDs).
- Clinical subtype (HR+/HER2−, HER2+, TNBC); platform; whether a taxane and (HER2+) anti-HER2 therapy are planned.

## Model

Logistic model on two single-sample signature scores — PAM50 proliferation (11 genes) and T-cell-inflamed immune (18 genes) — with subtype and treatment terms (form **C1**, L2 penalty C = 0.01). Scores are within-sample rank statistics, so each patient is scored alone. Co-expression module scores were tested as additional inputs and did not improve discrimination; they are used for quality control and explanation, not for the score.

| input            |   log-odds of residual disease per unit |
|:-----------------|----------------------------------------:|
| prolif           |                                  -3.118 |
| immune           |                                  -3.38  |
| no_taxane        |                                   1.028 |
| her2_no_antiher2 |                                   0.788 |

## Outputs

- Probability of residual disease, with a site interval (±1.96 τ on the logit scale, τ = 0.77: outcome rates vary between hospitals).
- Percentile among training patients of the same subtype (the most transportable output).

## Development data and performance

2117 patients, 14 public cohorts, platforms: Agilent, GPL570, GPL6884, GPL96, RNA-seq. Leave-one-cohort-out AUROC within cohort × subtype = 0.676.

| subtype   |   patients |   residual_disease |   AUROC within cohort |
|:----------|-----------:|-------------------:|----------------------:|
| HER2+     |        609 |                367 |                 0.677 |
| HR+/HER2- |        830 |                714 |                 0.725 |
| TNBC      |        678 |                445 |                 0.614 |

Expression vs routine clinical factors (T, N, grade, age; 8 cohorts): expression alone 0.673 vs clinical alone 0.610 (Δ +0.063 [+0.016, +0.111]).

## Locked independent test (run once, after freeze)

Protocol `docs/P2_locked_test_protocol.md`; report `docs/reports/P2_locked_test.md`.

| set | patients | AUROC within strata [95% CI] |
|---|---|---|
| Pooled, both cohorts (primary) | 732 | **0.639 [0.592, 0.685]**, permutation p = 0.0005 |
| BrighTNess (GSE164458, TNBC, RNA-seq) | 479 | 0.663 [0.612, 0.713] |
| GSE41998 (all subtypes, U133A 2.0) | 253 | 0.594 [0.495, 0.687] |
| TNBC, both cohorts | 604 | 0.637 [0.592, 0.683] |

Module scores added nothing here either (C2 − C1 −0.008 [−0.023, +0.006]). Absolute probabilities
overestimate residual disease when platinum is added (BrighTNess arms A/B); observed rates lie
inside the site interval. Percentiles are not comparable across input types.

## Limitations

- Modest discrimination (AUROC ≈ 0.68; ≈ 0.61 within TNBC). Not suitable for individual treatment decisions.
- Absolute probabilities depend on the site; calibration varies between cohorts (τ above).
- pCR definitions differ between cohorts (one uses breast-only response).
- Trained on public cohorts, mostly North American and European; few Asian patients (one Japanese cohort).

## Reproducibility

Frozen file `frozen/model_A_v1/C1.json`, code commit `5fd1e84b68`, gene universe SHA-256 `b8ce109d0873746e…`.

- RNA-seq counts path, 20 samples scored alone: max |feature difference| = 0.00e+00
- RNA-seq log2 path on the same kind of samples given as log2(count + 1): max |feature difference| = 0.002 (feature SD ≈ 0.120)
- Microarray path (GSE32646), 20 samples scored alone: max |feature difference| = 0.00e+00

