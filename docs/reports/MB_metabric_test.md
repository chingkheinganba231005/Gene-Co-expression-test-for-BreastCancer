# Model B — METABRIC test (Amendment 3, run once)

> **Read this first.** B1 did **not** pass its development rule (Amendment 2: pooled ΔC +0.013 [−0.004, +0.030]). This test was run by an explicit later decision of the project owner (Amendment 3, committed with the frozen models before METABRIC was downloaded). METABRIC is now spent: it will not be used again to choose or tune Model B.

## Data

cBioPortal `brca_metabric` (Illumina HT-12; 19,794 probes mapped to Ensembl). Gene-set coverage: prolif 11/11, immune 17/18, er 10/10, her2amp 5/5. Field mapping: RFS_STATUS / RFS_MONTHS → event / time (years); ER_STATUS, PR_STATUS, HER2_STATUS → subtype; TUMOR_SIZE (mm) → T; LYMPH_NODES_EXAMINED_POSITIVE → N; GRADE → grade; AGE_AT_DIAGNOSIS → age; CHEMOTHERAPY, HORMONE_THERAPY → chemo, endocrine; NPI → reference.

Patients: 2,509; included 1,965; median follow-up of event-free patients 10.0 years (censored at 10).

| subtype   |   patients |   events |
|:----------|-----------:|---------:|
| HER2+     |        245 |      118 |
| HR+/HER2- |       1401 |      425 |
| TNBC      |        319 |      121 |

Exclusions:

| reason                |   n |
|:----------------------|----:|
| no expression profile | 528 |
| stage 4               |  11 |
| no follow-up          |   4 |
| endpoint missing      |   1 |

## Primary hypothesis (A3.3 / B4)

Harrell's C within subtype, patient-weighted: B0 (clinical factors + treatment) **0.619**, B1 (+ prolif, immune, er, her2amp) **0.642**.

**ΔC = +0.0228, bootstrap 95% CI [+0.0140, +0.0314] → primary hypothesis met.**

## Secondary (descriptive)

| subtype   |   patients |   events |   C B0 |   C B1 |    dC |     lo |    hi |   C NPI |
|:----------|-----------:|---------:|-------:|-------:|------:|-------:|------:|--------:|
| HR+/HER2- |       1401 |      425 |  0.611 |  0.639 | 0.028 |  0.018 | 0.038 |   0.617 |
| HER2+     |        245 |      118 |  0.616 |  0.623 | 0.007 | -0.013 | 0.028 |   0.642 |
| TNBC      |        319 |      121 |  0.655 |  0.668 | 0.012 | -0.016 | 0.041 |   0.666 |

5-year AUC: B0 0.643, B1 0.671. Nottingham Prognostic Index alone: C 0.628 (NPI uses size, nodes and grade; reference only).

## Reading

- **The signatures added to clinical factors in an independent cohort with long follow-up** (ΔC +0.023). The gain sits mainly in HR+/HER2− (+0.028 [+0.018, +0.038]); in HER2+ and TNBC the intervals include 0. This matches the size reported for commercial prognostic signatures over clinical factors (about +0.02 to +0.03), mainly in ER+ disease.
- **It does not undo the development result.** B1 failed its pre-declared development rule; this is one positive independent test run by a later decision. Both facts are reported together.
- **B0 is a weak baseline here.** The frozen models are heavily penalised (λ at the edge of the grid), and treatment is given by indication. The Nottingham Prognostic Index alone (C 0.628) ranks better than B0 (0.619); B1 (0.642) ranks better than both, but the B1 − NPI difference is descriptive, not a tested hypothesis.
- **What this is not.** Not a clinical tool and not a comparison with PREDICT, Oncotype DX or MammaPrint (those need data this project does not have). It shows that the same single-sample scores used by Model A carry prognostic information beyond stage, nodes, grade and age.
