# Model card — Model A v2 (frozen 2026-12-03, before the v2 locked test)

> Research use only. Not a medical device; not for diagnosis or treatment decisions.

## Intended use

Estimate, from the gene expression of a **pre-treatment breast tumour biopsy**, the chance of
**residual disease** (vs pathologic complete response, pCR) after neoadjuvant chemotherapy
(anthracycline and/or taxane, ± platinum, ± immunotherapy, ± anti-HER2), for research.

**Target decision (declared, P3.2):** in HER2+ patients treated with anti-HER2 therapy, flag the
top fifth of the score as *likely residual disease*: candidates for escalation trials or for
not de-escalating. TNBC is a secondary use (both ends).

## Inputs

- Gene-level expression of one sample (Ensembl IDs): RNA-seq counts, RNA-seq log2 abundance,
  microarray log2 intensities, or — for the panel version — NanoString counts over the panel codeset.
- Clinical subtype (HR+/HER2−, HER2+, TNBC), platform, and the planned regimen: taxane yes/no,
  platinum, immune checkpoint inhibitor, anti-HER2 (none / trastuzumab / dual / T-DM1).

## Model (form V2, chosen by the pre-registered rule)

Penalised logistic model (L2, C = 0.032) on four single-sample scores (within-sample ranks; each
patient scored alone), with subtype intercepts and treatment terms. Per standard deviation of the
centred score; negative = more pCR.

| input | coefficient (log-odds of residual disease) | meaning |
|:--|--:|:--|
| prolif (PAM50 proliferation, 11 genes) | −3.20 | fast-dividing tumours respond more |
| immune (T-cell-inflamed, 18 genes) | −4.72 | immune-infiltrated tumours respond more |
| her2amp, HER2+ only (ERBB2, GRB7, STARD3, PGAP3, MIEN1) | −4.03 | strong HER2 amplification → anti-HER2 works better |
| er, HER2+ only (ESR1, PGR, GATA3, FOXA1, …, 10 genes) | +2.95 | ER-driven HER2+ tumours respond less |
| no_taxane | +0.48 | |
| her2_no_antiher2 | +0.73 | |
| platinum | −0.72 | |
| immunotherapy | −1.10 | |
| her2_dual (trastuzumab + pertuzumab or lapatinib) | −0.71 | |
| her2_tdm1 | −1.16 | |

Treatment terms are learned only from variation inside a cohort × subtype (randomised arms and
mixed-regimen cohorts). They describe these cohorts; they are not causal estimates.

**What was tried and not used.** Co-expression network v2 (20 cohorts, 5,000 genes; 8 modules,
3 survived the bootstrap stability filter: immune, cell cycle, interferon). Adding the stable
module scores (V3) gave +0.003 [−0.001, +0.009] AUROC — not accepted. Two of them are close copies
of the immune and proliferation scores already in the model. Modules are used to explain the
biology, not in the score.

## Outputs

- Probability of residual disease with a site interval: ±1.96 τ on the logit scale, **τ = 0.67**
  (outcome rates differ between hospitals beyond what the model explains).
- Percentile among training patients of the same subtype (the most transportable output) and the
  fifth it falls in.

## Development data and performance (leave-one-cohort-out)

4,305 patients, 24 public cohorts, 8 platforms (Agilent, GPL1352, GPL570, GPL571, GPL6884, GPL96,
RNA-seq counts, RNA-seq log2). AUROC within cohort × subtype, each cohort predicted by a model that
never saw it.

| subtype | patients | residual disease | AUROC v2 | AUROC V0 (v1 form, same data) |
|:--|--:|--:|--:|--:|
| HER2+ | 1,075 | 612 | **0.660** | 0.621 |
| HR+/HER2− | 1,475 | 1,257 | 0.736 | 0.748 |
| TNBC | 1,755 | 1,024 | 0.643 | 0.629 |
| **All** | 4,305 | 2,893 | **0.679** | 0.668 |

V2 − V0 overall +0.012 [+0.003, +0.020]; within HER2+ +0.039 [+0.012, +0.065]; within
HR+/HER2− −0.012 [−0.022, −0.001] (a small loss).

**Target decision (HER2+, anti-HER2-treated, 737 patients):** residual-disease rate in the top
fifth **77% [70, 83]** vs 54% on average (V0: 66%; V2 − V0 +11 points [+6, +18]). On the 103 such
patients whose cohorts record clinical factors: v2 top fifth 71% vs clinical factors alone (cT, cN,
grade, age + treatment) 43%, difference +29 points [+3, +54].

**Panel version** (`A_v2_panel`, same form, ranks over the 758 endogenous genes of the NanoString codeset):
median per-cohort correlation with the transcriptome score 0.96; AUROC −0.007 [−0.014, −0.001]
overall, −0.003 [−0.018, +0.013] in HER2+.

## Calibration

Held-out cohorts, using averaged intercepts and platform × subtype centres: median calibration
slope 0.96; intercepts vary (τ = 0.67), e.g. GSE34138 −1.74 (over-predicts residual disease),
GSE16446 +1.68 and GSE66305 +1.43 (under-predict). GSE16446 (ER-negative, epirubicin or
docetaxel without anti-HER2) is the one cohort where v2 ranks worse than v1 (0.45 vs 0.54).

## How the form was chosen (read this)

Candidates were nested and pre-registered (`docs/P3_model_protocol.md`). V1 (treatment block)
gave +0.005 [−0.001, +0.011] and was **not** accepted on its own; V2 (V1 + HER2+ terms) passed its
own rule against V1. The rule "last accepted step" was read as "last candidate whose own rule
passed", so V2 was frozen. A strict sequential reading would freeze V0; V2 also beats V0 directly
(+0.012 [+0.003, +0.020]). The locked test scores **both** v2 and v1, so the choice is checked on
new data. See `docs/reports/P3_model.md`.

## Locked independent test (run once, after freeze)

Protocol `docs/P3_locked_test_protocol.md`; report `docs/reports/P3_locked_test.md`.

| set | patients | result |
|---|---|---|
| **Primary:** HER2+ anti-HER2-treated, GSE230881 + GSE130786 | 141 | AUROC **0.667** [0.574, 0.758], p = 0.0015 (met); top fifth 64% vs 52% residual disease, +13 points [−4, +30] (**not met**) → **primary criterion not met** |
| v2 − v1, same patients | 141 | +0.089 [+0.013, +0.160] |
| GSE230881 all subtypes (Japan, GPL570) | 146 | v2 0.799, v1 0.775, clinical factors 0.697 |
| TRYPHAENA, panel model (NanoString) | 173 | AUROC 0.650 [0.563, 0.732]; top fifth 63% vs 41%, +22 points [+8, +36] |

Ranking replicated; the top-fifth enrichment was not confirmed in 141 patients (28 in the top fifth).
Percentiles did not transfer to a platform without a development reference (Agilent two-colour).

## Limitations

- Modest discrimination (AUROC ≈ 0.68; HER2+ ≈ 0.66). It sorts patients into groups with
  different response rates; it is not accurate enough for an individual treatment decision.
- Absolute probabilities depend on the site (τ above); use the percentile or fifth.
- pCR definitions differ between cohorts (some breast-only).
- Clinical factors are recorded in few cohorts, so the comparison with clinical factors is small (103 HER2+ patients).
- Public cohorts, mostly North American and European, few Asian; few cohorts with modern regimens
  (pertuzumab, T-DM1, pembrolizumab) — those treatment terms rest on few randomised arms.

## Reproducibility

Frozen files `frozen/model_A_v2/A_v2.json`, `A_v2_panel.json`, `K2.json` (clinical comparator,
never deployed). Each file records the code commit and the SHA-256 of the gene universe. 30 samples
from 3 cohorts (RNA-seq counts and two microarray platforms) scored alone by the frozen scorer
(`coexpr.phase3.scorer.FrozenModelV2`): max |feature difference| = 0.
