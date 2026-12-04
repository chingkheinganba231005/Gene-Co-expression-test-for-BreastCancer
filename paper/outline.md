# Outline: Model A paper

## Target journal

**Breast Cancer Research and Treatment** (Springer), original article, on the standard subscription route,
which has no publication fee. The preprint goes on medRxiv first. An earlier draft followed the npj
Breast Cancer format (in git history); that journal charges an article processing fee.

- **Format used:**
  - Structured abstract (Purpose, Methods, Results, Conclusions), 150–250 words, and keywords.
  - Introduction, Methods, Results and Discussion, with no more than three heading levels.
  - Declarations, numbered references in Springer style, and supplementary tables as Online Resource 1.
- **Fee:** none on the subscription route. Open access may be free for HKU corresponding authors under
  the JULAC agreement, which HKU Libraries lists as running to 31 December 2026; ask the library about
  2027 before choosing it.
- **Not confirmed** (the guideline page needs a login): word limit and exact reference style. Check
  them in your own browser.

## Title

*Single-sample gene-expression scores for predicting residual disease after neoadjuvant chemotherapy in
breast cancer: a pre-specified multi-cohort evaluation*

## Abstract (structured, 150–250 words)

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
