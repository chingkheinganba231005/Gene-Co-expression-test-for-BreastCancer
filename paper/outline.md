# Outline: Model A paper

## Target journal

**npj Breast Cancer** (Nature Portfolio, open access). It fits well: three of our development cohorts
were published there, and it takes translational prediction work, including negative results.

- **Format used:** Nature Portfolio Article.
  - Unstructured abstract of at most 150 words, with no references.
  - Introduction, Results (with subheadings), Discussion, Methods (at the end).
  - Data availability, Code availability, References, Acknowledgements, Author contributions, Competing
    interests.
  - Numbered superscript references in Nature style.
  - At most 8 display items (we use 5 figures and 3 tables). Supplementary information goes at the end.
- **Fee:** an article processing charge (about USD 3,400–3,900 according to third-party listings; the
  official page needs a login). A waiver policy exists. **Ask HKU Libraries** whether an
  open-access agreement covers it.
- **No-fee alternative:** *Breast Cancer Research and Treatment* (Springer), which allows publishing
  without a fee under its subscription model. Converting the manuscript needs a structured abstract
  (Purpose / Methods / Results / Conclusions) and the Methods moved before the Results; the content
  stays the same.
- **Before submission:** read the official guideline page in your own browser (I could not open it),
  fill in the TRIPOD+AI checklist, and post the preprint on medRxiv first.

## Title

*What single-sample transcriptomic scores can and cannot do: a pre-registered, cross-platform
evaluation of residual-disease prediction after neoadjuvant chemotherapy in breast cancer*

## Abstract (≤150 words)

- Problem.
- Design: 24 cohorts, 4,305 patients, 8 platforms; protocols fixed first; LOCO; a locked test run once.
- Results:
  - development AUROC;
  - locked HER2+ AUROC 0.667;
  - primary criterion not met;
  - panel 0.650;
  - τ = 0.67;
  - modules add nothing.
- Conclusion: ranks transfer, probabilities do not; a ≥400-patient HER2+ single-assay cohort is needed.

## Introduction (~600 words)

1. pCR matters; HER2+ residual disease triggers T-DM1; a pre-treatment predictor would matter only if it
   changes neoadjuvant therapy (Cortazar, KATHERINE).
2. Many expression predictors exist (Hatzis, Ignatiadis, HER2DX, BRIDGE, Sammut, Zhang), but:
   - overfitting is common (Venet);
   - external validation is often batch-corrected or pooled;
   - pre-specification is rare outside trials of commercial assays (Simon, McShane, TRIPOD+AI).
3. Two practical obstacles for a test: a single patient must be scored alone (no batch correction:
   Leek, Johnson, singscore, AIMS), and outputs must transfer between hospitals (Debray, Riley).
4. Aim: a disciplined evaluation of how far simple single-sample scores can go, with every decision
   fixed in advance and every result reported, including the ones that failed.

## Results (~2,000 words)

| § | Content | Evidence (repo) | Display |
|---|---|---|---|
| R1 | Cohorts and design | P3_cohorts.md, P3_data_protocol.md | Fig 1 (design), Table 1 (cohorts) |
| R2 | Development: nested candidates V0–V3, the rule, the V1/V2 reading | P3_model.md, model card | Table 2, Fig 2 (per-cohort AUROC) |
| R3 | Locked test: primary not met; v2 > v1; secondary | P3_locked_test.md | Table 3, Fig 3 (AUROC + fifths) |
| R4 | Panel: first attempt failed, second passed; TRYPHAENA 0.650 | P3_panel.md, P3_panel_rank.md | Fig 4 |
| R5 | Transportability: τ = 0.67, slope 0.96; app percentiles off-platform | model card, p3_calibration.tsv, P3_locked_test.md | Fig 5 |
| R6 | Network modules: 3/8 stable, +0.003 | P3_network.md | text + Supp Table |
| R7 | Sample size for confirmation | p3_power_top_fifth.tsv | Supp Table |

## Discussion (~1,100 words)

1. Principal findings in plain words.
2. Relation to HER2DX, BRIDGE and other models. Their AUCs are higher but measured differently;
   our contribution is the evaluation, not a better model.
3. What pre-registration exposed:
   - an ambiguous rule (the V1/V2 reading);
   - a failed panel attempt;
   - an underpowered criterion.
   All three would be invisible in a flexible analysis.
4. Implications for test developers:
   - report ranks or groups, not raw probabilities;
   - use one platform with its own reference;
   - define the intended use first (escalation vs de-escalation).
5. Limitations:
   - public retrospective data;
   - heterogeneous pCR definitions;
   - few Asian patients;
   - clinical factors in few cohorts;
   - development cohorts reused across phases;
   - single author with AI assistance;
   - git timestamps rather than an external registry.
6. Next step: a HER2+ cohort of at least 400 patients on one panel, preferably an Asian population.

## Methods (~2,000 words)

1. Study design and pre-registration.
2. Data sources and curation.
3. Outcome and subtypes.
4. Single-sample representation and scores.
5. Model and treatment covariates.
6. LOCO and candidate rules.
7. Metrics and inference.
8. Calibration and heterogeneity.
9. Network analysis.
10. Panel version.
11. Locked test.
12. Power simulation.
13. Software.
14. Use of AI tools.

## Supplementary

- S1 model coefficients.
- S2 network modules.
- S3 power table.
- S4 exclusions.
- S5 TRIPOD+AI checklist (to complete before journal submission).
